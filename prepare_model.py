"""Turn a model file (.glb, .gltf or .stl) into an STL that is ready for supportgen.py.

Steps: scale to the wanted height, make it one watertight solid (re-meshed on a voxel grid),
turn it about the vertical axis, lean it back, lift it above the build plate.

usage: python prepare_model.py figure.glb figure.stl --height 150 --lean 30 --lift 4

The script assumes the model stands upright and faces -y after loading (glTF files, which are
Y-up and face +Z, are converted to that). Use --yaw if your model faces another way.
It prints the model's "up" direction in print coordinates; pass it to supportgen.py as --up.
"""
import argparse
import json
import math
import os
import struct
import sys

import numpy as np
import openvdb as vdb

import supportgen as sg

COMP = {5120: ('b', 1), 5121: ('B', 1), 5122: ('h', 2), 5123: ('H', 2), 5125: ('I', 4), 5126: ('f', 4)}
NCOMP = {'SCALAR': 1, 'VEC2': 2, 'VEC3': 3, 'VEC4': 4, 'MAT4': 16}


def _node_matrix(n):
    if 'matrix' in n:
        return np.array(n['matrix'], float).reshape(4, 4).T
    M = np.eye(4)
    if 'scale' in n:
        M = np.diag(list(n['scale']) + [1.0]) @ M
    if 'rotation' in n:
        x, y, z, w = n['rotation']
        T = np.eye(4)
        T[:3, :3] = [[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                     [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]]
        M = T @ M
    if 'translation' in n:
        T = np.eye(4)
        T[:3, 3] = n['translation']
        M = T @ M
    return M


def read_gltf(path):
    """All triangles of a .gltf (external buffers) or .glb, node transforms applied. Y-up, as stored."""
    folder = os.path.dirname(os.path.abspath(path))
    if path.lower().endswith('.glb'):
        raw = open(path, 'rb').read()
        magic, _, _ = struct.unpack_from('<4sII', raw, 0)
        if magic != b'glTF':
            raise ValueError('not a GLB file: %s' % path)
        off, js, binchunk = 12, None, b''
        while off < len(raw):
            n, kind = struct.unpack_from('<I4s', raw, off)
            body = raw[off + 8:off + 8 + n]
            if kind == b'JSON':
                js = json.loads(body)
            elif kind.startswith(b'BIN'):
                binchunk = body
            off += 8 + n
    else:
        js, binchunk = json.load(open(path)), b''
    bufs = []
    for b in js.get('buffers', []):
        if 'uri' not in b:
            bufs.append(binchunk)
        elif b['uri'].startswith('data:'):
            import base64
            bufs.append(base64.b64decode(b['uri'].split(',', 1)[1]))
        else:
            bufs.append(open(os.path.join(folder, b['uri']), 'rb').read())

    def acc(i):
        a = js['accessors'][i]
        bv = js['bufferViews'][a['bufferView']]
        fmt, size = COMP[a['componentType']]
        n = NCOMP[a['type']]
        off = bv.get('byteOffset', 0) + a.get('byteOffset', 0)
        stride = bv.get('byteStride') or size * n
        raw = bufs[bv['buffer']]
        if stride == size * n:
            arr = np.frombuffer(raw, dtype='<' + fmt, count=a['count'] * n, offset=off).reshape(a['count'], n)
        else:
            rows = np.frombuffer(raw, dtype=np.uint8, count=(a['count'] - 1) * stride + size * n, offset=off)
            idx = (np.arange(a['count'])[:, None] * stride + np.arange(size * n)[None]).ravel()
            arr = rows[idx].view('<' + fmt).reshape(a['count'], n)
        return arr

    Vs, Fs, count = [], [], 0

    def walk(i, M):
        nonlocal count
        n = js['nodes'][i]
        M = M @ _node_matrix(n)
        if 'mesh' in n:
            for p in js['meshes'][n['mesh']]['primitives']:
                if p.get('mode', 4) != 4 or 'POSITION' not in p['attributes']:
                    continue
                v = acc(p['attributes']['POSITION']).astype(float)
                v = v @ M[:3, :3].T + M[:3, 3]
                f = acc(p['indices']).reshape(-1, 3).astype(np.int64) if 'indices' in p else np.arange(len(v)).reshape(-1, 3)
                Vs.append(v)
                Fs.append(f + count)
                count += len(v)
        for c in n.get('children', []):
            walk(c, M)

    scene = js['scenes'][js.get('scene', 0)] if js.get('scenes') else {'nodes': list(range(len(js['nodes'])))}
    for r in scene['nodes']:
        walk(r, np.eye(4))
    if not Vs:
        raise ValueError('no triangles found in %s' % path)
    return np.concatenate(Vs), np.concatenate(Fs)


def read_mesh(path):
    """-> V (z up, front -y), F."""
    if path.lower().endswith('.stl'):
        return sg.load_stl(path)
    V, F = read_gltf(path)
    return np.c_[V[:, 0], -V[:, 2], V[:, 1]], F           # glTF: y up, front +z


def solidify(V, F, voxel):
    """One watertight solid: signed distance on a grid, mesh of its zero surface, biggest piece only."""
    g = vdb.FloatGrid.createLevelSetFromPolygons(np.asarray(V, float), triangles=np.asarray(F, np.uint32),
                                                 transform=vdb.createLinearTransform(voxelSize=voxel), halfWidth=3.0)
    pts, tris, quads = g.convertToPolygons(isovalue=0.0, adaptivity=0.01)
    F2 = np.concatenate([tris.reshape(-1, 3), quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]])[:, ::-1]
    V2, F2, _, _ = sg.largest_shell(np.asarray(pts, float), np.ascontiguousarray(F2).astype(np.int32))
    return V2, sg.outward(V2, F2)


def orient(V, yaw=0.0, lean=0.0, lift=0.0):
    """Turn about z by `yaw`, lean back by `lean` (top moves to +y), centre in x/y, lowest point at z = lift.
    Returns the new vertices and the standing "up" direction in the new coordinates."""
    c, s = math.cos(math.radians(yaw)), math.sin(math.radians(yaw))
    Rz = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    a = math.radians(-lean)
    Rx = np.array([[1, 0, 0], [0, math.cos(a), -math.sin(a)], [0, math.sin(a), math.cos(a)]])
    R = Rx @ Rz
    W = V @ R.T
    W = W - [(W[:, 0].min() + W[:, 0].max()) / 2, (W[:, 1].min() + W[:, 1].max()) / 2, W[:, 2].min() - lift]
    return W, R @ np.array([0, 0, 1.0])


def prepare(src, height=None, scale=1.0, voxel=0.15, solid=True, yaw=0.0, lean=0.0, lift=4.0, log=print):
    V, F = read_mesh(src)
    k = height / (V[:, 2].max() - V[:, 2].min()) if height else scale
    V = V * k
    n0 = len(F)
    if solid:
        V, F = solidify(V, F, voxel)
    V, up = orient(V, yaw, lean, lift)
    ext = V.max(0) - V.min(0)
    log('source %d triangles -> %d triangles, %.1f cm3, %.0f x %.0f x %.0f mm (x, y, z incl. lift)'
        % (n0, len(F), sg.mesh_volume(V, F), ext[0], ext[1], V[:, 2].max()))
    return V, F, up


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('src', help='.glb, .gltf or .stl')
    ap.add_argument('out', help='output STL')
    ap.add_argument('--height', type=float, help='scale the standing model to this height in mm')
    ap.add_argument('--scale', type=float, default=1.0, help='scale factor, used when --height is not given')
    ap.add_argument('--voxel', type=float, default=0.15, help='re-meshing resolution in mm (default 0.15)')
    ap.add_argument('--keep-mesh', action='store_true', help='do not re-mesh (the input must already be one closed solid)')
    ap.add_argument('--yaw', type=float, default=0.0, help='turn about the vertical axis first, degrees')
    ap.add_argument('--lean', type=float, default=0.0, help='lean back by this many degrees (the front turns up)')
    ap.add_argument('--lift', type=float, default=4.0, help='mm between the plate and the lowest point (default 4)')
    a = ap.parse_args(argv)
    V, F, up = prepare(a.src, a.height, a.scale, a.voxel, not a.keep_mesh, a.yaw, a.lean, a.lift)
    sg.write_stl(a.out, V, F)
    print('written', a.out)
    print('standing "up" in print coordinates (for --up): %.4f,%.4f,%.4f' % tuple(up))
    return 0


if __name__ == '__main__':
    sys.exit(main())
