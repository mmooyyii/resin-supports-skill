"""supportgen - supports for resin (MSLA) printing: fewer contact points, a structure that is easy to cut away.

Input : a closed triangle mesh in mm, already in print orientation (the build
        plate is z = 0; the model either stands on it or is lifted above it).
Output: contact points, a support structure (as a mesh) and statistics.

Two steps:
  1. contact points - the model is analysed layer by layer on a voxel grid.
     * an island (a region with nothing below it) always gets a point;
     * a single layer may stick out past the layer below by `cantilever`;
     * on a slope, the part of every layer's overhang that exceeds what a
       `self_angle` slope would give adds up, and a point is placed when the
       sum reaches `radius`; a point holds the surface within `radius`;
     * every layer needs one point per `area_per_point` of its area at or
       below it, so the part cannot be pulled off its supports.
  2. structure - every contact gets a thin tip. Tips are joined by branches to
     tapered vertical trunks that stand on the plate; low tips get their own
     pillar. A tip that cannot reach the plate is routed around the model, and
     as a last resort stands on a well hidden spot of the model. Points in
     gaps too narrow to cut a support out again, or whose only landing spots
     are in plain sight, are left out and reported (islands are always held).

Experimental: the default parameters have not been validated by printing.

Needs numpy and pyopenvdb (both ship with Blender's bundled Python).
"""
import json
import math
import struct
import sys
import time

import numpy as np
import openvdb as vdb

BIG = np.float32(1e6)
SQ2 = 1.41421356


class Params:
    voxel = 0.25            # mm, analysis voxel (also the analysis layer height)
    plate_tol = 0.3         # mm, model layers this close to z = 0 are held by the build plate
    self_angle = 55.0       # deg from horizontal; steeper surfaces need no points of their own
                            #     (PrusaSlicer treats 55 deg and steeper as safe; not measured on this printer)
    area_per_point = 11.1   # mm2 of layer area one contact point can hold against the peel force
                            #     (value used by PrusaSlicer for 0.4 mm tips; not measured on this printer)
    min_spacing = 1.0       # mm, points added for the peel force keep at least this distance
    radius = 2.8            # mm, a contact point holds the surface within this distance; also the limit for
                            #     unsupported distance that builds up over several layers on a slope
    cantilever = 1.2        # mm, how far a single layer may stick out past the layer below without a point
                            #     (the first print with this tool used these two values: what went wrong on it was
                            #     the load on a piece held by few tips and the thin structure, not the spacing.
                            #     For a day they were 2.4 and 1.0, which put a third more points on the same figure)
    tip_d = 0.4             # mm, diameter where the tip touches the model
    island_tip_d = 0.6      # mm, the same for the point that holds an island: a whole piece of the model starts on
                            #     it, and if it lets go that piece is lost (not measured)
    tip_len = 2.5           # mm, tip length
    tip_base_d = 1.0        # mm, tip diameter at the branch end
    tip_sink = 0.15         # mm, how far the tip goes into the model
    branch_d = 1.0          # mm, branch diameter at the tip end
    branch_slender = 10.0   # where a branch leaves the trunk it is at least its length / branch_slender thick (it is a
                            #     beam held at one end: it bends most at the trunk, and a branch twice as long and
                            #     just as thin gives way eight times as much). On the first print with this tool all
                            #     branches were 1 mm thick, half of them over 14 mm long, and a piece was lost
    branch_d_max = 2.0      # mm, limit for that
    branch_angle = 45.0     # deg from horizontal, minimum steepness of a branch
    branch_reach = 20.0     # mm, max horizontal distance trunk -> tip
    trunk_d = 3.0           # mm, trunk diameter at the bottom (minimum)
    trunk_top_d = 2.0       # mm, trunk diameter at the top: trunks taper, the load is smaller higher up
    trunk_d_max = 5.0       # mm
    slender = 30.0          # trunks and tall pillars are at least height / slender thick
    relax = ((30.0, 45.0), (40.0, 45.0))   # (reach mm, angle deg) for tips the first pass could not reach: they may also
                            #     drop straight down first. No strut is flatter than 45 deg (these were 35 and 30 deg
                            #     with up to 55 mm reach at first: long, flat and springy), and the longer reach only
                            #     leads to trunks that stand anyway: a new trunk is never further than branch_reach
                            #     from the tips it is put up for
    relax_branch_d = 1.5    # mm, branches of the relaxed passes are longer and flatter, so thicker
    foot_d = 6.0            # mm, trunk foot diameter
    foot_h = 4.0            # mm, trunk foot height
    pad_h = 0.8             # mm, thickness of the pads and of the bars between them
    pad_lip = 0.4           # mm, pads and bars are this much narrower at the plate: a lip for the scraper
    pillar_d = 1.2          # mm, single vertical pillar for low or lonely tips
    low_z = 8.0             # mm, tips lower than this get their own pillar
    clearance = 0.6         # mm, distance kept between structure and model
    brace_d = 1.5           # mm, diagonal braces between neighbouring trunks
    brace_angle = 45.0      # deg from horizontal
    brace_min_h = 15.0      # mm, only trunks at least this tall are braced (40 until the first print: a trunk is a
                            #     pole that stands on one foot, the branches pull at it from the side, and only
                            #     triangles keep it from swaying)
    brace_span = 30.0       # mm, max distance between braced trunks
    brace_first = 8.0       # mm, height of the first brace
    brace_step = 20.0       # mm, vertical spacing of braces
    leg_angle = 60.0        # deg from horizontal: a trunk with no neighbour to lean on gets two legs at this angle;
                            #     a branch too long to be made thick enough (over branch_slender x branch_d_max) gets
                            #     a prop at this angle from lower down on its trunk
    leg_min_h = 25.0        # mm, from this trunk height on
    raft_w = 4.0            # mm, width of the flat bars that tie the feet together
    raft_links = 2          # besides the spanning tree, every foot is tied to this many nearest feet
    land_reach = 40.0       # mm, a strut that lands on the model is at most this long
    land_angle = 30.0       # deg from horizontal, minimum steepness of such a strut
    land_d = 1.0            # mm, strut diameter
    land_tip_d = 0.5        # mm, diameter where the strut stands on the model
    land_exposure_max = 0.25  # a strut may only stand where at most this share of the outward directions is open
    enclosed_max = 0.03     # a tip from which at most this share of all directions is open counts as inside a cavity
    land_open_min = 0.10    # a strut may only stand on the model where at least this share of all directions around its
    land_open_reach = 8.0   # head is free for this many mm, so that a cutter can reach it (an island is held regardless)
    gap_min = 4.0           # mm, in a gap narrower than this a support could not be cut out again:
                            #     only islands get a pin there, other points are left out and reported
    peel_factor = 1.0       # peel force per mm2 of layer area, relative to the force behind area_per_point
                            #     (a tilting vat peels more gently; lower this once it is measured)
    load_voxel = 0.5        # mm, voxel of the load check
    load_fix = 1            # 1 = add points where the load check finds a tip pulled with more than load_limit; 0 = only report
    load_limit = 1.5        # accepted pull on the worst tip of a part that hangs on few tips (up to load_few), in
                            #     units of area_per_point of layer area. On the first print with this tool (limit 3.0
                            #     everywhere) a strand of a cloak that hung on 2..4 tips at 2.0..2.5 was lost, strands
                            #     on 1..4 tips at up to 1.4 came out well
    load_limit_many = 2.5   # the same for a part that hangs on many tips (load_many or more; in between the limit
                            #     rises evenly). If one of many tips lets go its neighbours take over, and the part is
                            #     not as rigid as the check takes it to be. On that first print the base and the body
                            #     hung on dozens of tips at up to 2.9 and came out well. ELEGOO SatelLite's default
                            #     supports reach 0.8 / 3.5 / 11.1 in the same check on three test models
    load_few = 6
    load_many = 20
    load_spacing = 1.5      # mm: where a point for the load check finds no room at `radius` from the tips that hold
                            #     the part (a small piece), it may sit this close to them
    load_rounds = 6         # rounds of adding points where a tip would carry more than it can hold
    load_facing = 0.4       # a point added for the load check sits where the surface normal points down at least this much
    slender_reach = 6.0     # a piece that hangs on its own tips (a blade, a strand printed from its point) may reach
                            #     sideways past its nearest tip by at most this many times its thickness there, or it
                            #     gets another point. Not measured: bending grows with (reach / thickness)^3, and with
                            #     guessed values for the peel pressure and the stiffness of fresh resin 5..8 keeps the
                            #     sag at a few percent of the thickness
    limb_reach = 6.0        # the same for a piece that grows out of the rest of the part (a finger, a strand of hair, a
                            #     sword held in a hand): the peel force on its newest layer bends every section below it,
                            #     down to the last tip. Compared with slender_reach on a rod it comes out the same
    limb_facing = 0.2       # a point for that may sit on a steeper surface than load_facing allows
    limb_min_area = 0.75    # mm2, layers of a piece smaller than this are not judged (3 voxels of the load check)
    suction_min = 50.0      # mm2: a hollow that is shut off from the outside while it is printed and at least this big in
                            #     one layer is reported: it sticks to the film like a suction cup. Not measured
    suction_min_h = 1.0     # mm, and over at least this height
    cavity_min = 5.0        # mm3: closed cavities from this size on are reported
    load_blind_h = 1.5      # mm: a part that grows this high while the load check finds no tip holding it is reported
    ribs = 0                # 1 = where many points sit close together on a downward face, use thin walls with a row of
                            #     teeth instead of single tips (generate() can limit this to some spots with rib_mask)
    rib_spacing = 4.0       # mm between neighbouring walls
    tooth_step = 1.6        # mm between teeth along a wall
    tooth_len = 1.0         # mm, height of a tooth
    tooth_d = 0.4           # mm, where a tooth touches the model
    rib_t = 0.8             # mm, wall thickness
    rib_h = 2.5             # mm, wall height below the teeth
    rib_leg_step = 8.0      # mm between the legs that carry a wall
    rib_leg_d = 1.0         # mm, where a leg leaves the wall
    rib_min_points = 8      # a group needs at least this many points close together to get walls
    rib_min_len = 5.0       # mm, shorter walls are not built
    rib_face = 0.45         # walls only under surfaces whose normal points down at least this much
    under_weight = 0.5      # how visible a surface facing straight down counts (underside of a skirt, an arm)
    bottom_band = 3.0       # mm: downward faces this close to the lowest point of the standing model are its bottom
    plate_x = 211.68        # mm, build volume (ELEGOO Saturn 4 Ultra 16K as I remember it; check your printer)
    plate_y = 118.37
    plate_z = 220.0
    back_weight = 0.15      # how visible a surface facing straight back counts, compared with one facing the front
    hidden_max = 0.05       # visibility (see visibility()) up to which a surface counts as hidden: walls may go there
    layer_cap = 2.0         # orientation search: skip directions whose largest layer is over this x the smallest possible
    visible_min = 0.25      # visibility above which a point added for the peel force or the lever is moved elsewhere
    check_voxel = 0.1       # mm, voxel of the independent check of the result (model + supports cut into layers)
    island_min = 0.1        # mm3 and
    island_min_h = 0.3      # mm: an island left in the result gets a support if it is at least this big and stays
                            # unsupported over at least this height (a flat patch that joins the layer above does not count)
    coarse = 0.5            # mm, voxel of the collision grid
    fine = 0.2              # mm, voxel of the grid that keeps tips from going through thin strands
    grid_step = 2.5         # mm, spacing of candidate trunk positions


# ----------------------------------------------------------------- mesh io
def load_stl(path):
    """Binary STL -> welded vertices (n,3) float64, faces (m,3) int32."""
    d = np.memmap(path, dtype=np.uint8, mode='r')
    n = struct.unpack('<I', bytes(d[80:84]))[0]
    if len(d) != 84 + 50 * n:
        raise ValueError('not a binary STL: %s' % path)
    rec = np.dtype([('n', '<f4', 3), ('v', '<f4', (3, 3)), ('a', '<u2')])
    a = np.frombuffer(d, dtype=rec, count=n, offset=84)
    p = np.ascontiguousarray(a['v'].reshape(-1, 3))
    uq, inv = np.unique(p.view(np.dtype((np.void, 12))).ravel(), return_inverse=True)
    return uq.view(np.float32).reshape(-1, 3).astype(np.float64), inv.reshape(-1, 3).astype(np.int32)


def write_stl(path, V, F, name=b'supportgen'):
    T = np.asarray(V)[np.asarray(F)].astype(np.float32)
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    ln = np.linalg.norm(n, axis=1, keepdims=True)
    n = np.where(ln > 0, n / np.maximum(ln, 1e-30), 0).astype(np.float32)
    rec = np.zeros(len(T), dtype=np.dtype([('n', '<f4', 3), ('v', '<f4', (3, 3)), ('a', '<u2')]))
    rec['n'] = n
    rec['v'] = T
    with open(path, 'wb') as f:
        f.write(name.ljust(80, b' '))
        f.write(struct.pack('<I', len(T)))
        f.write(rec.tobytes())


def write_glb(path, meshes):
    """meshes: list of (name, V in mm, F). Written in metres with Y up, positions and indices only."""
    bins, views, accs, mesh_js, nodes = [], [], [], [], []
    off = 0
    for name, V, F in meshes:
        P = (np.c_[V[:, 0], V[:, 2], -V[:, 1]] * 0.001).astype('<f4')
        I = np.asarray(F, '<u4').ravel()
        for data, target in ((P.tobytes(), 34962), (I.tobytes(), 34963)):
            pad = (-len(data)) % 4
            views.append(dict(buffer=0, byteOffset=off, byteLength=len(data), target=target))
            bins.append(data + b'\x00' * pad)
            off += len(data) + pad
        accs.append(dict(bufferView=len(views) - 2, componentType=5126, count=len(P), type='VEC3',
                         min=P.min(0).tolist(), max=P.max(0).tolist()))
        accs.append(dict(bufferView=len(views) - 1, componentType=5125, count=len(I), type='SCALAR'))
        mesh_js.append(dict(name=name, primitives=[dict(attributes=dict(POSITION=len(accs) - 2), indices=len(accs) - 1)]))
        nodes.append(dict(name=name, mesh=len(mesh_js) - 1))
    js = dict(asset=dict(version='2.0'), scene=0, scenes=[dict(nodes=list(range(len(nodes))))], nodes=nodes,
              meshes=mesh_js, accessors=accs, bufferViews=views, buffers=[dict(byteLength=off)])
    jb = json.dumps(js, separators=(',', ':')).encode()
    jb += b' ' * ((-len(jb)) % 4)
    body = b''.join(bins)
    with open(path, 'wb') as f:
        f.write(struct.pack('<4sII', b'glTF', 2, 12 + 8 + len(jb) + 8 + len(body)))
        f.write(struct.pack('<I4s', len(jb), b'JSON') + jb)
        f.write(struct.pack('<I4s', len(body), b'BIN\x00') + body)


def largest_shell(V, F):
    """Split a mesh into its biggest connected shell and the rest: (V, F, V_rest, F_rest, shell_ids, counts)."""
    sh = shell_labels(F, len(V))
    ids, cnt = np.unique(sh, return_counts=True)
    main = sh == ids[np.argmax(cnt)]

    def sub(mask):
        vi, inv = np.unique(F[mask], return_inverse=True)
        return V[vi], inv.reshape(-1, 3).astype(np.int32)

    Vm, Fm = sub(main)
    Vr, Fr = sub(~main) if (~main).any() else (np.zeros((0, 3)), np.zeros((0, 3), np.int32))
    return Vm, Fm, Vr, Fr


def shell_labels(F, nv):
    """Connected-shell id per face (vectorised label propagation)."""
    F = np.asarray(F, np.int64)
    lab = np.arange(nv)
    while True:
        m = np.minimum(np.minimum(lab[F[:, 0]], lab[F[:, 1]]), lab[F[:, 2]])
        new = lab.copy()
        for k in range(3):
            np.minimum.at(new, F[:, k], m)
        for _ in range(4):
            new = new[new]
        if np.array_equal(new, lab):
            break
        lab = new
    return lab[F[:, 0]]


def solid_union(V, F, voxel=0.06, simplify=0.004):
    """Model and supports as ONE closed shell, for the slicer.

    The supports are separate sticks that run through each other and into the model. A slicer that repairs such a
    file can cut the sticks where they cross (seen with ELEGOO SatelLite: 104 'intersections' repaired, after
    which supports were reported as islands). Here everything is turned into a signed distance on a grid of
    `voxel` mm and meshed again: one surface, nothing crossing. Details smaller than `voxel` are rounded off.

    The grid is meshed at full resolution and then reduced with manifold3d, moving the surface by at most about
    `simplify` mm. The adaptive meshing of OpenVDB is only the fallback without manifold3d: it leaves jagged
    slivers along grooves and triangles that cross each other, which slicers report as a damaged model.

    The result is welded at the precision of an STL file (float32) and cleaned until every edge has exactly two
    faces. Returns (V, F, problems) with problems = number of edges that still do not."""
    g = vdb.FloatGrid.createLevelSetFromPolygons(np.asarray(V, float), triangles=np.asarray(F, np.uint32),
                                                 transform=vdb.createLinearTransform(voxelSize=voxel), halfWidth=3.0)
    try:
        import manifold3d
    except ImportError:
        manifold3d = None
    pts, tris, quads = g.convertToPolygons(isovalue=0.0, adaptivity=0.0 if manifold3d else 0.05)
    F2 = np.concatenate([tris.reshape(-1, 3), quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]])[:, ::-1]
    V2, F2, _, _ = largest_shell(np.asarray(pts, float), np.ascontiguousarray(F2).astype(np.int32))
    V2, inv = np.unique(V2.astype(np.float32), axis=0, return_inverse=True)
    F2 = inv.reshape(-1)[F2].astype(np.int64)
    if manifold3d:
        M = manifold3d.Manifold(manifold3d.Mesh(V2, F2.astype(np.uint32)))
        if M.status() == manifold3d.Error.NoError and M.num_tri():
            q = M.simplify(simplify).to_mesh()
            V2, F2 = np.array(q.vert_properties)[:, :3].astype(np.float32), np.array(q.tri_verts).astype(np.int64)
    bad = 0
    for _ in range(6):
        F2 = F2[(F2[:, 0] != F2[:, 1]) & (F2[:, 1] != F2[:, 2]) & (F2[:, 0] != F2[:, 2])]
        _, idx, cnt = np.unique(np.sort(F2, axis=1), axis=0, return_inverse=True, return_counts=True)
        F2 = F2[cnt[idx.reshape(-1)] == 1]          # two faces on the same three points: a flattened sliver, drop both
        E = np.concatenate([F2[:, [0, 1]], F2[:, [1, 2]], F2[:, [2, 0]]])
        _, cnt = np.unique(np.sort(E, axis=1), axis=0, return_counts=True)
        bad = int((cnt != 2).sum())
        short = E[np.linalg.norm(V2[E[:, 0]].astype(float) - V2[E[:, 1]], axis=1) < 2e-4]
        if not len(short):
            break
        mp = np.arange(len(V2))
        for a, b in short:                          # merge the two ends of every edge too short for float32
            a, b = int(a), int(b)
            while mp[a] != a:
                a = mp[a]
            while mp[b] != b:
                b = mp[b]
            if a != b:
                mp[max(a, b)] = min(a, b)
        while True:
            nxt = mp[mp]
            if np.array_equal(nxt, mp):
                break
            mp = nxt
        F2 = mp[F2]
    used, inv = np.unique(F2, return_inverse=True)
    V2, F2 = V2[used].astype(np.float64), inv.reshape(-1, 3).astype(np.int32)
    return V2, outward(V2, F2), bad


# ------------------------------------------------------------------- voxels
_CACHE = {}


def _cached(kind, make, keep, V, F, *args):
    """The same mesh is voxelized many times while supports are placed (every round, every check): keep the last few.
    Cached objects are only read, never changed."""
    V = np.ascontiguousarray(V, np.float64)
    F = np.ascontiguousarray(F)
    w = np.sin(np.arange(len(V)) * 0.618)           # a fingerprint of the arrays; hashing all bytes took longer than the voxels
    key = (kind, V.shape, F.shape, tuple(w @ V), tuple(V[::97].ravel()[:300]), int(F.sum()), tuple(F[::89].ravel()[:300]), args)
    if key in _CACHE:
        _CACHE[key] = _CACHE.pop(key)                # most recently used last
        return _CACHE[key]
    obj = make(V, F, *args)
    _CACHE[key] = obj
    same = [k for k in _CACHE if k[0] == kind]
    for k in same[:-keep]:
        del _CACHE[k]
    return obj


def voxelize(V, F, h, half=3.0, pad=3, shift=(0.0, 0.0, 0.0)):
    return _cached('vox', Vox, 6, V, F, h, half, pad, tuple(shift))


def collision(V, F, hc, band_mm=4.0):
    return _cached('col', Collision, 3, V, F, hc, band_mm)


class Vox:
    def __init__(self, V, F, h, half=3.0, pad=3, shift=(0.0, 0.0, 0.0)):
        self.h = h
        self.shift = np.asarray(shift, float) * h    # sample points sit at (index * h - shift)
        V = np.asarray(V, np.float64) + self.shift
        self.g = vdb.FloatGrid.createLevelSetFromPolygons(
            V, triangles=np.asarray(F, np.uint32),
            transform=vdb.createLinearTransform(voxelSize=h), halfWidth=half)
        self.lo = np.floor(V.min(0) / h).astype(int) - pad
        self.hi = np.ceil(V.max(0) / h).astype(int) + pad
        self.lo[2] = min(self.lo[2], 0)
        self.shape = tuple((self.hi - self.lo + 1).tolist())

    def slab(self, z0, z1):
        nx, ny, _ = self.shape
        a = np.empty((nx, ny, z1 - z0), np.float32)
        self.g.copyToArray(a, ijk=(int(self.lo[0]), int(self.lo[1]), int(self.lo[2] + z0)))
        return a

    def block(self, i, j, k):
        a = np.empty((3, 3, 3), np.float32)
        self.g.copyToArray(a, ijk=(int(self.lo[0] + i - 1), int(self.lo[1] + j - 1), int(self.lo[2] + k - 1)))
        return a

    def world(self, ijk):
        return (np.asarray(ijk, float) + self.lo) * self.h - self.shift


try:                                                # optional Rust versions of the hot loops (native/build.sh)
    import sgnative
except ImportError:
    sgnative = None


def _relax(u, L, h, iters):
    """Geodesic min-plus relaxation of u inside mask L (8-neighbour)."""
    d = np.float32(h * SQ2)
    h = np.float32(h)
    if sgnative is not None:
        u = np.ascontiguousarray(u, np.float32)
        out = sgnative.relax(u.tobytes(), np.ascontiguousarray(L, np.uint8).tobytes(), u.shape[0], u.shape[1],
                             float(h), float(d), float(BIG), int(iters))
        return np.frombuffer(out, np.float32).reshape(u.shape).copy()
    for _ in range(iters):
        m = u.copy()
        np.minimum(m[1:, :], u[:-1, :] + h, out=m[1:, :])
        np.minimum(m[:-1, :], u[1:, :] + h, out=m[:-1, :])
        np.minimum(m[:, 1:], u[:, :-1] + h, out=m[:, 1:])
        np.minimum(m[:, :-1], u[:, 1:] + h, out=m[:, :-1])
        np.minimum(m[1:, 1:], u[:-1, :-1] + d, out=m[1:, 1:])
        np.minimum(m[:-1, :-1], u[1:, 1:] + d, out=m[:-1, :-1])
        np.minimum(m[1:, :-1], u[:-1, 1:] + d, out=m[1:, :-1])
        np.minimum(m[:-1, 1:], u[1:, :-1] + d, out=m[:-1, 1:])
        m[~L] = BIG
        if not (m < u).any():
            break
        u = m
    return u


def _flood(seed, mask):
    """The part of mask 4-connected to seed & mask (repeated _dilate & mask until nothing changes)."""
    if sgnative is not None:
        out = sgnative.flood4(np.ascontiguousarray(seed, np.uint8).tobytes(), np.ascontiguousarray(mask, np.uint8).tobytes(),
                              mask.shape[0], mask.shape[1])
        return np.frombuffer(out, np.uint8).reshape(mask.shape).astype(bool)
    S = seed & mask
    n = int(S.sum())
    while True:
        S = _dilate(S) & mask
        m = int(S.sum())
        if m == n:
            return S
        n = m


def _dilate(a):
    b = a.copy()
    b[1:] |= a[:-1]
    b[:-1] |= a[1:]
    b[:, 1:] |= a[:, :-1]
    b[:, :-1] |= a[:, 1:]
    return b


# ----------------------------------------------------------- contact points
def find_contacts(V, F, P=Params, log=print, avoid=None):
    """Layer analysis. Returns (contacts, info).

    contacts: list of dict(pos, normal, kind) with pos on the model surface.
    avoid: (m,3) positions; points for the peel force keep `radius` away from them (spots where an earlier
           run found that no support can be built).
    """
    avoid = np.zeros((0, 3)) if avoid is None else np.asarray(avoid, float).reshape(-1, 3)
    t0 = time.time()
    h = P.voxel
    # flat faces at round heights (a base lifted by exactly 5 mm ...) must not coincide with a sample plane
    vox = voxelize(V, F, h, shift=(0.37, 0.41, 0.5))
    nx, ny, nz = vox.shape
    D = h / math.tan(math.radians(P.self_angle))    # allowance per layer
    Ru = np.float32(P.radius)                       # limit for u: unsupported distance built up over layers
    Rw = np.float32(P.cantilever + D)               # limit for w: how far one layer sticks out past the layer below
    credit = np.float32(P.cantilever + D - P.radius)  # w at a contact point: it holds `radius` around it
    cap = float(P.radius) + D + 4 * h
    iters = int(math.ceil(cap / h)) + 2
    pts = []
    areas = np.zeros(nz)
    uprev = np.full((nx, ny), BIG, np.float32)
    prevL = np.zeros((nx, ny), bool)
    n_islands = 0
    held_by_plate = False
    SL = 32
    sd_below = gh_below = None
    for z0 in range(0, nz, SL):
        sd = vox.slab(z0, min(nz, z0 + SL))
        sol = sd < 0
        gx, gy = np.gradient(sd, h, axis=(0, 1))
        gh = np.sqrt(gx * gx + gy * gy)              # horizontal part of the surface normal
        del gx, gy
        for k in range(sol.shape[2]):
            if k:
                sd_below, gh_below = sd[:, :, k - 1], gh[:, :, k - 1]
            L = sol[:, :, k]
            zz = z0 + k
            if not L.any():
                prevL = L
                uprev = np.full((nx, ny), BIG, np.float32)
                continue
            areas[zz] = L.sum() * h * h
            xs = np.flatnonzero(L.any(1))
            ys = np.flatnonzero(L.any(0))
            x0, x1 = max(xs[0] - 1, 0), min(xs[-1] + 2, nx)
            y0, y1 = max(ys[0] - 1, 0), min(ys[-1] + 2, ny)
            Lc = L[x0:x1, y0:y1]
            on_plate = (vox.lo[2] + zz) * h - vox.shift[2] <= P.plate_tol   # this layer lies on the build plate
            seed = Lc.copy() if on_plate else Lc & prevL[x0:x1, y0:y1]
            u = np.full(Lc.shape, BIG, np.float32)
            u[seed] = 0 if on_plate else uprev[x0:x1, y0:y1][seed]
            w = np.full(Lc.shape, BIG, np.float32)
            w[seed] = 0
            u = _relax(u, Lc, h, iters)
            w = _relax(w, Lc, h, iters)
            new = Lc & ~seed & (u < BIG)
            # how far a new voxel sticks out past the layer below: the grid distance w is too coarse on slopes
            # (a diagonal step counts 1.41 voxels), so use the distance field of the layer below where it is smooth
            ext = w[new]
            if sd_below is not None:
                sb = sd_below[x0:x1, y0:y1][new]
                gb = gh_below[x0:x1, y0:y1][new]
                ext = np.minimum(ext, np.maximum(sb, 0) / np.maximum(gb, 0.02))
            u[new] = np.maximum(u[new] - w[new] + ext - np.float32(D), 0)
            while True:
                needy = Lc & ((u > Ru) | (w > Rw))
                if not needy.any():
                    break
                isl = Lc & (u >= BIG)
                if isl.any():
                    # one island blob: flood from its first voxel, take the voxel nearest its centroid
                    p0 = np.argwhere(isl)[0]
                    blob = np.zeros_like(isl)
                    blob[p0[0], p0[1]] = True
                    blob = _flood(blob, isl)
                    q = np.argwhere(blob)
                    c = q[np.argmin(((q - q.mean(0)) ** 2).sum(1))]
                    kind = 'island'
                    n_islands += 1
                else:
                    cand = np.where(needy, np.minimum(u, w), BIG)     # the needy voxel nearest to what is already held
                    c = np.array(np.unravel_index(np.argmin(cand), cand.shape))
                    kind = 'overhang'
                u[c[0], c[1]] = 0
                w[c[0], c[1]] = credit
                u = _relax(u, Lc, h, iters)
                w = _relax(w, Lc, h, iters)
                pts.append((x0 + int(c[0]), y0 + int(c[1]), zz, kind))
            # peel force: every layer needs enough points at or below it; add the missing ones on the part
            # of this layer that sticks out past the layer below, as far as possible from existing points
            if on_plate:
                held_by_plate = True
            need = 0 if held_by_plate else int(math.ceil(areas[zz] / P.area_per_point)) - len(pts)
            fresh = Lc & ~seed
            if need > 0 and len(avoid):
                zw = (vox.lo[2] + zz) * h - vox.shift[2]
                X = (np.arange(x0, x1) + vox.lo[0]) * h - vox.shift[0]
                Y = (np.arange(y0, y1) + vox.lo[1]) * h - vox.shift[1]
                for q in avoid[np.abs(avoid[:, 2] - zw) < P.radius]:
                    fresh = fresh & ((X[:, None] - q[0]) ** 2 + (Y[None, :] - q[1]) ** 2 > P.radius ** 2 - (q[2] - zw) ** 2)
            if need > 0 and fresh.any():                    # keep min_spacing to the points of the layers just below too
                ms = P.min_spacing / h
                II, JJ = np.arange(x0, x1)[:, None], np.arange(y0, y1)[None, :]
                for (pi, pj, pk, _) in reversed(pts):
                    if zz - pk >= ms:
                        break
                    fresh = fresh & ((II - pi) ** 2 + (JJ - pj) ** 2 > ms * ms - (zz - pk) ** 2)
            while need > 0 and fresh.any():
                cand = np.where(fresh, w, -BIG)
                c = np.array(np.unravel_index(np.argmax(cand), cand.shape))
                if cand[c[0], c[1]] <= credit + np.float32(P.min_spacing):
                    break                                   # every free spot is already next to a point
                u[c[0], c[1]] = 0
                w[c[0], c[1]] = credit
                u = _relax(u, Lc, h, iters)
                w = _relax(w, Lc, h, iters)
                pts.append((x0 + int(c[0]), y0 + int(c[1]), zz, 'force'))
                need -= 1
            uprev = np.full((nx, ny), BIG, np.float32)
            uprev[x0:x1, y0:y1] = u
            prevL = L
        sd_below, gh_below = sd[:, :, -1].copy(), gh[:, :, -1].copy()
    log('  layers done: %d points (%d islands) in %.1fs' % (len(pts), n_islands, time.time() - t0))
    contacts = []
    for (i, j, k, kind) in pts:
        b = vox.block(i, j, k)
        g = np.array([b[2, 1, 1] - b[0, 1, 1], b[1, 2, 1] - b[1, 0, 1], b[1, 1, 2] - b[1, 1, 0]], float)
        ln = np.linalg.norm(g)
        n = g / ln if ln > 1e-9 else np.array([0, 0, -1.0])
        c = vox.world((i, j, k))
        pos = c - float(b[1, 1, 1]) * n          # voxel centre is inside (sdf < 0): step out to the surface
        contacts.append(dict(pos=pos, normal=n, kind=kind))
    info = dict(max_layer_area=float(areas.max()), n_islands=n_islands, n_force=sum(1 for p in pts if p[3] == 'force'),
                layer_areas=areas, z0=float(vox.lo[2] * h - vox.shift[2]), h=h)
    return contacts, info


# ---------------------------------------------------------------- structure
class Collision:
    def __init__(self, V, F, hc, band_mm=4.0):
        self.h = hc
        v = Vox(V, F, hc, half=band_mm / hc, pad=int(24 / hc))
        self.lo = v.lo
        self.S = v.slab(0, v.shape[2])
        self.shape = np.array(self.S.shape)
        self._nat = None

    def native(self):
        """The grid on the Rust side (copied once), or None without sgnative."""
        if self._nat is None and sgnative is not None:
            self._nat = sgnative.Grid(np.ascontiguousarray(self.S, np.float32).tobytes(), *map(int, self.S.shape),
                                      [int(x) for x in self.lo], float(self.h))
        return self._nat

    def sdf(self, p):
        idx = np.rint(np.asarray(p) / self.h).astype(int) - self.lo
        ok = ((idx >= 0) & (idx < self.shape)).all(-1)
        idx = np.clip(idx, 0, self.shape - 1)
        val = self.S[idx[..., 0], idx[..., 1], idx[..., 2]]
        return np.where(ok, val, 4.0)

    def free_height(self, radius):
        """Height of the lowest model voxel above each column, min-filtered by `radius`."""
        solid = self.S < 0
        nz = solid.shape[2]
        first = np.where(solid.any(2), solid.argmax(2), nz + 10000)
        hgt = (first + self.lo[2]) * self.h
        r = int(math.ceil(radius / self.h))
        out = hgt.copy()
        for _ in range(r):
            m = out.copy()
            np.minimum(m[1:], out[:-1], out=m[1:])
            np.minimum(m[:-1], out[1:], out=m[:-1])
            np.minimum(m[:, 1:], out[:, :-1], out=m[:, 1:])
            np.minimum(m[:, :-1], out[:, 1:], out=m[:, :-1])
            out = m
        return out

    def col(self, fh, xy):
        idx = np.rint(np.asarray(xy) / self.h).astype(int) - self.lo[:2]
        ok = ((idx >= 0) & (idx < self.shape[:2])).all(-1)
        idx = np.clip(idx, 0, self.shape[:2] - 1)
        return np.where(ok, fh[idx[..., 0], idx[..., 1]], 1e9)


def _seg_clear(col, a, b, clr, skip_end=1.2, n=40):
    """Is every segment a[i]->b[i] at least `clr` away from the model (ignoring the last `skip_end` mm)?"""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    ln = np.linalg.norm(b - a, axis=-1)
    tmax = np.clip(1 - skip_end / np.maximum(ln, 1e-9), 0, 1)
    t = np.linspace(0, 1, n)[None, :] * tmax[:, None]
    p = a[:, None, :] + (b - a)[:, None, :] * t[:, :, None]
    return (col.sdf(p) >= clr).all(1)


def _root_d(L, d, P=Params):
    """Diameter of a branch of length L (array or number) where it leaves the trunk; d = its diameter at the tip end."""
    return np.minimum(np.maximum(d, np.asarray(L, float) / P.branch_slender), max(d, P.branch_d_max))


def _taper_clear(col, a, b, ra, rb, clr, skip_end=1.2, n=24):
    """Is the cone from a (radius ra) to b (radius rb) at least `clr` away from the model (ignoring the last skip_end mm)?"""
    ln = float(np.linalg.norm(b - a))
    t = np.linspace(0, 1, n) * float(np.clip(1 - skip_end / max(ln, 1e-9), 0, 1))
    p = a[None, :] + (b - a)[None, :] * t[:, None]
    return bool((col.sdf(p) >= clr + ra + (rb - ra) * t).all())


def _feasible(col, C, Cfree, pts, ids, reach, tan, clr):
    """Per candidate trunk: which points (rows of pts, global ids `ids`) a straight branch can reach."""
    out = []
    for ci in range(len(C)):
        d = np.linalg.norm(pts[:, :2] - C[ci], axis=1)
        za = pts[:, 2] - d * tan
        m = (d <= reach) & (za >= 2.0) & (za <= Cfree[ci] - 1.0)
        w = np.flatnonzero(m)
        if len(w):
            a = np.c_[np.repeat(C[ci][None], len(w), 0), za[w]]
            w = w[_seg_clear(col, a, pts[w], clr)]
        out.append((ids[w], za[w]))
    return out


def _free_drop(col, heads, clr, step=0.5, limit=60.0):
    """How far each head can go straight down before coming within `clr` of the model or the plate."""
    n = len(heads)
    drop = np.zeros(n)
    alive = np.ones(n, bool)
    k = 1
    while alive.any() and k * step <= limit:
        p = heads - np.array([0, 0, k * step])
        ok = alive & (col.sdf(p) >= clr) & (p[:, 2] > 1.0)
        drop[ok] = k * step
        alive = ok
        k += 1
    return drop


def _sphere_dirs(n):
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n
    r = np.sqrt(1 - z * z)
    ph = i * math.pi * (3 - math.sqrt(5))
    return np.c_[r * np.cos(ph), r * np.sin(ph), z]


def surface_normal(col, p):
    e = col.h
    g = np.array([float(col.sdf(p + [e, 0, 0]) - col.sdf(p - [e, 0, 0])),
                  float(col.sdf(p + [0, e, 0]) - col.sdf(p - [0, e, 0])),
                  float(col.sdf(p + [0, 0, e]) - col.sdf(p - [0, 0, e]))])
    ln = np.linalg.norm(g)
    return g / ln if ln > 1e-9 else np.array([0, 0, 1.0])


_DIRS = {}


def _dirs(n):
    if n not in _DIRS:
        _DIRS[n] = _sphere_dirs(n)
    return _DIRS[n]


def _b(a):
    return np.ascontiguousarray(a, np.float64).tobytes()


def exposure_many(col, P, N, reach=80.0):
    """exposure() for many points at once (rows of P, N)."""
    P, N = np.asarray(P, float).reshape(-1, 3), np.asarray(N, float).reshape(-1, 3)
    g = col.native()
    if g is None or not len(P):
        return np.array([exposure(col, p, n, reach) for p, n in zip(P, N)])
    return np.frombuffer(g.exposure(_b(P), _b(N), _b(_dirs(300)), _b(np.arange(1.5, reach, 1.0)), 0.6, 0.15), np.float64).copy()


def exposure(col, p, n, reach=80.0):
    """Share of the outward directions at surface point p that do not run into the model."""
    g = col.native()
    if g is not None:
        return float(exposure_many(col, [p], [n], reach)[0])
    d = _sphere_dirs(300)
    d = d[d @ n > 0.15]
    t = np.arange(1.5, reach, 1.0)
    pts = (p + n * 0.6) + d[:, None, :] * t[None, :, None]
    return float(1 - (col.sdf(pts) <= 0).any(1).mean())


def openness(col, p, reach=80.0):
    """Share of all directions from point p (in the air) that get away without meeting the model."""
    g = col.native()
    if g is not None:
        return float(np.frombuffer(g.openness(_b(np.asarray(p, float).reshape(1, 3)), _b(_dirs(200)),
                                              _b(np.arange(1.0, reach, 1.0))), np.float64)[0])
    d = _sphere_dirs(200)
    t = np.arange(1.0, reach, 1.0)
    return float(1 - (col.sdf(p + d[:, None, :] * t[None, :, None]) <= 0).any(1).mean())


def _land(col, head, P):
    """Shortest clear strut from `head` down onto the model (or the plate). Returns (end, dir, exposure, on_plate)."""
    d = _sphere_dirs(1200)
    d = d[d[:, 2] <= -math.sin(math.radians(P.land_angle))]
    t = np.arange(0.25, P.land_reach + 1e-6, 0.25)
    pts = head + d[:, None, :] * t[None, :, None]
    sd = col.sdf(pts)
    hit = sd <= 0.05
    plate = pts[:, :, 2] <= P.pad_h
    stop = hit | plate
    has = stop.any(1)
    first = np.where(has, stop.argmax(1), 0)
    best = []
    r = P.land_d / 2
    for k in np.flatnonzero(has):
        f = first[k]
        L = t[f]
        if L < 0.75:
            continue
        mid = (t >= 1.0) & (t <= L - 1.0)
        if mid.any() and sd[k][mid].min() < r + 0.05:
            continue
        best.append((L, k, f))
    best.sort()
    out = None
    for L, k, f in best[:8]:
        end = pts[k, f]
        on_plate = bool(plate[k, f] and not hit[k, f])
        ex = 0.0 if on_plate else exposure(col, end, surface_normal(col, end))
        score = L + 40.0 * ex
        if out is None or score < out[0]:
            out = (score, end.copy(), d[k].copy(), ex, on_plate)
    return None if out is None else out[1:]


def build_structure(V, F, contacts, P=Params, log=print):
    t0 = time.time()
    col = collision(V, F, P.coarse)
    pos = np.array([c['pos'] for c in contacts]).reshape(-1, 3)
    nor = np.array([c['normal'] for c in contacts]).reshape(-1, 3)
    n = len(pos)
    if n == 0:
        zero = dict(n_contacts=0, n_trunks=0, n_pillars=0, n_unrouted=0, n_left_out=0, n_left_out_visible=0,
                    n_left_out_narrow=0, n_left_out_hole=0, n_landed=0, n_pins=0, n_enclosed=0, n_bent=0, n_path=0, n_braces=0, n_legs=0, n_props=0, n_tip_fallback=0, n_tip_touch=0,
                    volume_mm3={}, volume_total_cm3=0.0, trunk_heights=[], trunk_d=[], tips_per_trunk=[], path_d=[])
        return dict(prims=[], kinds=[], heads=pos, assign=np.zeros(0, int), trunks=[], stats=zero, landed={})
    down = np.array([0, 0, -1.0])
    # --- tips: pick a direction that leaves the surface and has clearance at its end
    heads = np.zeros((n, 3))
    tipdir = np.zeros((n, 3))
    tip_ok = np.zeros(n, bool)
    fine = collision(V, F, P.fine)                  # strands thinner than a cell of the coarse grid must not be missed

    def tip_free(t, L, c=None):
        # the whole tip, not only its end: beyond the first mm it must not touch the model a second time
        ts = np.arange(1.0, L + 1e-6, 0.25)
        r = (P.tip_d + (P.tip_base_d - P.tip_d) * ts / L) / 2
        q = pos[:, None, :] + t[:, None, :] * ts[None, :, None]
        return (col.sdf(q) >= r + 0.1).all(1) & (fine.sdf(q) >= r + 0.05).all(1)

    def not_through(t, L):
        # second choice: the side of the tip may graze the model, but its core must stay outside
        ts = np.arange(1.0, L + 1e-6, 0.1)
        return (fine.sdf(pos[:, None, :] + t[:, None, :] * ts[None, :, None]) >= 0.15).all(1)

    ways = ((0.8, P.tip_len), (0.3, P.tip_len), (2.0, P.tip_len), (0.8, P.tip_len * 1.8), (0.0, P.tip_len * 1.8))
    for w, L in ways:
        t = nor + w * down
        t /= np.maximum(np.linalg.norm(t, axis=1, keepdims=True), 1e-9)
        hd = pos + t * L
        take = (col.sdf(hd) >= P.clearance) & (hd[:, 2] > 0.5) & tip_free(t, L) & ~tip_ok
        heads[take] = hd[take]
        tipdir[take] = t[take]
        tip_ok |= take
    for a in np.arange(8) * (math.pi / 4) if not tip_ok.all() else ():      # turned aside, away from what is in the way
        t = nor + 0.8 * down + 0.7 * np.array([math.cos(a), math.sin(a), 0])
        t /= np.maximum(np.linalg.norm(t, axis=1, keepdims=True), 1e-9)
        hd = pos + t * P.tip_len
        take = (col.sdf(hd) >= P.clearance) & (hd[:, 2] > 0.5) & tip_free(t, P.tip_len) & ((t * nor).sum(1) >= 0.5) & (t[:, 2] < -0.5) & ~tip_ok
        heads[take] = hd[take]
        tipdir[take] = t[take]
        tip_ok |= take
    n_tip_touch = int((~tip_ok).sum())
    for w, L in ((0.8, P.tip_len), (0.3, P.tip_len), (2.0, P.tip_len), (0.8, P.tip_len * 1.8), (0.0, P.tip_len * 1.8)):
        t = nor + w * down
        t /= np.maximum(np.linalg.norm(t, axis=1, keepdims=True), 1e-9)
        hd = pos + t * L
        ok = (col.sdf(hd) >= P.clearance) & (hd[:, 2] > 0.5)
        take = ok & ~tip_ok & not_through(t, L)
        heads[take] = hd[take]
        tipdir[take] = t[take]
        tip_ok |= take
    bad = ~tip_ok                                   # no clear direction: straight along the normal
    heads[bad] = pos[bad] + nor[bad] * P.tip_len
    tipdir[bad] = nor[bad]
    # Something is in the way of every tip (a strand of hair close below another one): a straight support would go
    # right through it. Such a point only gets a path around, a short strut inside the gap, or nothing.
    blocked = bad & ~not_through(tipdir, P.tip_len)
    room = np.full(n, 99.0)
    for j in np.flatnonzero(blocked):
        tg = np.arange(0.3, 12.0, 0.05)
        best = None
        for w in (0.0, 0.3, 0.8, 2.0):
            t = nor[j] + w * down
            t /= max(np.linalg.norm(t), 1e-9)
            hit = fine.sdf(pos[j] + t * tg[:, None]) <= 0.0
            g = float(tg[hit.argmax()]) if hit.any() else 99.0
            if best is None or g > best[0] + 0.05:
                best = (g, t)
        room[j], tipdir[j] = best
        heads[j] = pos[j] + tipdir[j] * min(P.tip_len, room[j] / 2)
    # --- free columns below the heads
    fh_p = col.free_height(P.pillar_d / 2 + P.clearance)
    fh_t = col.free_height(P.trunk_d_max / 2 + P.clearance)
    thick = np.minimum(np.maximum(P.pillar_d, heads[:, 2] / P.slender), P.trunk_d_max)     # pillar diameter by height
    col_free = np.where(thick > P.pillar_d, col.col(fh_t, heads[:, :2]), col.col(fh_p, heads[:, :2])) >= heads[:, 2] - 0.3
    assign = -np.ones(n, int)                       # trunk index, -2 = own pillar, -3 = unrouted
    assign[(heads[:, 2] <= P.low_z) & col_free] = -2
    # inside a closed cavity (only a drain hole leads out) a support has to stay inside: it stands on the cavity floor
    enclosed = np.array([openness(col, hd) < P.enclosed_max for hd in heads])
    assign[enclosed | blocked] = -3
    # --- candidate trunks on a grid
    reach_max = max([P.branch_reach] + [r for r, _ in P.relax])
    mn = pos[:, :2].min(0) - reach_max
    mx = pos[:, :2].max(0) + reach_max
    gx = np.arange(mn[0], mx[0] + 1e-6, P.grid_step)
    gy = np.arange(mn[1], mx[1] + 1e-6, P.grid_step)
    C = np.array([(x, y) for x in gx for y in gy])
    Cfree = col.col(fh_t, C)
    foot_r = (P.trunk_d_max + P.foot_d - P.trunk_d) / 2
    Cfoot = col.col(col.free_height(foot_r + P.clearance), C)      # room for the widest foot
    keep = (Cfree > 6.0) & (Cfoot > P.pad_h + P.foot_h + 1.0)
    C = C[keep]
    Cfree = Cfree[keep]
    At = math.pi * (P.trunk_d / 2) ** 2
    foot = math.pi * P.foot_h / 3 * ((P.foot_d / 2) ** 2 + (P.foot_d / 2) * (P.trunk_d / 2) + (P.trunk_d / 2) ** 2) - At * P.foot_h
    chosen = []                                     # candidate index per trunk
    link = {}                                       # (candidate, tip) -> (attach height, branch diameter, drop)
    drop_free = _free_drop(col, heads, P.clearance + P.relax_branch_d / 2)
    passes = [(P.branch_reach, P.branch_angle, 2, P.branch_d, (0.0,))]
    passes += [(r, a, 1, P.relax_branch_d, (0.0, 6.0, 12.0, 20.0, 30.0, 45.0)) for r, a in P.relax]
    for reach, angle, min_group, bd, drops in passes:
        tan = math.tan(math.radians(angle))
        Ab = math.pi * (bd / 2) ** 2
        for dv in drops:
            todo = np.flatnonzero((assign == -1) & (drop_free >= dv))
            if not len(todo):
                continue
            pts = heads[todo] - np.array([0, 0, dv])
            feas = _feasible(col, C, Cfree, pts, todo, reach, tan, P.clearance + bd / 2)
            log('  pass reach %.0f angle %.0f drop %.0f: %d tips, %d feasible pairs (%.1fs)'
                % (reach, angle, dv, len(todo), sum(len(f[0]) for f in feas), time.time() - t0))
            for ci in chosen:                       # trunks that already exist are free to reuse
                for j, z in zip(*feas[ci]):
                    link.setdefault((ci, j), (z, bd, dv))
            while True:
                best = None
                for ci, (idx, zz) in enumerate(feas):
                    m = assign[idx] == -1
                    if ci not in chosen:                # a new trunk only for tips close to it
                        m &= np.linalg.norm(heads[idx, :2] - C[ci], axis=1) <= P.branch_reach
                    k = int(m.sum())
                    if k < min_group and not (k and ci in chosen):
                        continue
                    q = heads[idx[m]] - np.array([0, 0, dv])
                    bl = np.linalg.norm(q - np.c_[np.repeat(C[ci][None], k, 0), zz[m]], axis=1) + dv
                    dr = _root_d(bl - dv, bd, P)        # branches are thicker at the trunk the longer they are
                    cost = (math.pi / 12 * (bl - dv) * (dr * dr + dr * bd + bd * bd)).sum() + Ab * dv * k \
                        + (0 if ci in chosen else At * zz[m].max() + foot)
                    if best is None or k / cost > best[0]:
                        best = (k / cost, ci)
                if best is None:
                    break
                ci = best[1]
                idx, zz = feas[ci]
                if ci not in chosen:
                    chosen.append(ci)
                for j, z in zip(idx, zz):
                    link.setdefault((ci, j), (z, bd, dv))
                assign[idx[assign[idx] == -1]] = chosen.index(ci)
    # --- reassign every routed tip to the chosen trunk with the shortest branch
    for j in np.flatnonzero(assign >= 0):
        bestd, bestt = None, assign[j]
        for ti, ci in enumerate(chosen):
            if (ci, j) in link:
                dd = np.linalg.norm(heads[j, :2] - C[ci]) + link[(ci, j)][2]
                if bestd is None or dd < bestd:
                    bestd, bestt = dd, ti
        assign[j] = bestt
    # --- leftovers: own pillar if the column below is free, else one bend (tip -> waypoint -> trunk)
    rest = assign == -1
    assign[rest & col_free] = -2
    assign[enclosed | blocked] = -3
    bend = {}                                       # tip -> (waypoint, candidate, attach height)
    rng = np.random.default_rng(0)
    r_reach, r_angle = P.relax[-1]
    r_tan = math.tan(math.radians(r_angle))
    clr_b = P.clearance + P.relax_branch_d / 2
    for j in np.flatnonzero(rest & ~col_free):
        dirs = rng.normal(size=(1500, 3))
        dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
        dirs = dirs[dirs[:, 2] <= -math.sin(math.radians(r_angle))]
        wp = heads[j] + dirs * rng.uniform(3.0, 30.0, size=(len(dirs), 1))
        wp = wp[(wp[:, 2] > 3.0) & (col.sdf(wp) >= clr_b)]
        if len(wp):
            wp = wp[_seg_clear(col, wp, np.repeat(heads[j][None], len(wp), 0), clr_b)]
        best = None
        for order in (chosen, range(len(C))):       # existing trunks first, then any free column
            for ci in order:
                if not len(wp):
                    break
                d = np.linalg.norm(wp[:, :2] - C[ci], axis=1)
                za = wp[:, 2] - d * r_tan
                w = np.flatnonzero((d <= r_reach) & (za >= 2.0) & (za <= Cfree[ci] - 1.0))
                if not len(w):
                    continue
                a = np.c_[np.repeat(C[ci][None], len(w), 0), za[w]]
                w = w[_seg_clear(col, a, wp[w], clr_b, skip_end=0.0)]
                if not len(w):
                    continue
                foot_pts = np.c_[np.repeat(C[ci][None], len(w), 0), za[w]]
                length = np.linalg.norm(wp[w] - heads[j], axis=1) + np.linalg.norm(wp[w] - foot_pts, axis=1)
                k = int(np.argmin(length))
                if best is None or length[k] < best[0]:
                    best = (float(length[k]), wp[w[k]].copy(), ci, float(za[w[k]]))
            if best is not None:
                break
        if best is None:
            assign[j] = -3
        else:
            _, wpt, ci, z = best
            if ci not in chosen:
                chosen.append(ci)
            assign[j] = chosen.index(ci)
            link[(ci, j)] = (z, P.relax_branch_d, 0.0)
            bend[j] = wpt
    # --- trunk sizes
    tinfo = {}
    for ti, ci in enumerate(chosen):
        js = np.flatnonzero(assign == ti)
        if len(js):
            H = max(link[(ci, j)][0] for j in js)
            tinfo[ti] = dict(ci=ci, js=js, H=float(H), d=min(max(P.trunk_d, H / P.slender), P.trunk_d_max))
    # --- still unrouted: search a path on the collision grid that only ever goes down (45 deg or steeper,
    #     35 deg on diagonals) until it meets a trunk, an earlier path or the plate
    routes = {}
    left = np.flatnonzero((assign == -3) & ~enclosed)
    if len(left):
        g = _PathGrid(col)
        for t in tinfo.values():
            g.mark_column(C[t['ci']], P.pad_h, t['H'])
        for j in left[np.argsort(heads[left, 2])]:
            # the tip as it is, then longer tips that reach out of a pocket
            cands = [] if blocked[j] else [(heads[j].copy(), tipdir[j].copy())]
            for wgt in (0.0, 0.5, 1.5):
                t = nor[j] + wgt * down
                t /= max(np.linalg.norm(t), 1e-9)
                for L in (5.0, 8.0, 12.0, 16.0):
                    hd = pos[j] + t * L
                    if hd[2] > 1.0 and col.sdf(hd) >= P.clearance + P.tip_base_d / 2 \
                            and _seg_clear(col, hd[None], pos[j][None], P.clearance, skip_end=1.5)[0] \
                            and _seg_clear(fine, hd[None], pos[j][None], P.tip_base_d / 2, skip_end=1.0, n=80)[0]:
                        cands.append((hd, t))
            for hd, t in cands:
                for d in (max(P.relax_branch_d, hd[2] / P.slender), 2.0, P.relax_branch_d):
                    path = g.route(hd, P.clearance + d / 2)
                    if path is not None:
                        heads[j], tipdir[j] = hd, t
                        routes[j] = (path, float(d))
                        g.mark_path(path)
                        assign[j] = -4
                        break
                if assign[j] == -4:
                    break
    # --- last resort: a short strut that stands on the model below, but only on a spot that is well hidden
    must = [c['kind'] == 'island' or bool(c.get('must')) for c in contacts]
    landed = {}
    pins = {}
    tg = np.arange(0.3, 12.0, 0.1)
    for j in np.flatnonzero(assign == -3):
        # how much room is there in front of the contact?
        ray = col.sdf(pos[j] + tipdir[j][None] * tg[:, None]) <= 0.05
        gap = room[j] if blocked[j] else float(tg[ray.argmax()]) if ray.any() else 99.0
        if gap < P.gap_min:
            if must[j]:                             # an island must be held: a pin straight across the gap
                pins[j] = pos[j] + tipdir[j] * gap
                assign[j] = -5
            else:
                assign[j] = -7                      # too narrow to ever cut a support out again
            continue
        res = _land(col, heads[j], P)
        if res is None:
            continue
        end, dirv, ex, on_plate = res
        if not on_plate and not must[j] and openness(col, heads[j], reach=P.land_open_reach) < P.land_open_min:
            assign[j] = -8                          # deep in a hole: the strut could not be cut out again
            landed[j] = (end, dirv, ex, on_plate, False)
        elif ex > P.land_exposure_max and not must[j]:
            assign[j] = -6                          # the only landing spots are in plain sight: leave it out
            landed[j] = (end, dirv, ex, on_plate, False)
        else:
            assign[j] = -5
            landed[j] = (end, dirv, ex, on_plate, True)
    # --- assemble primitives
    prims = []          # (p0, p1, r0, r1); for kind 'raft': r0 = half width, r1 = height
    kinds = []
    vol = dict(tips=0.0, branches=0.0, trunks=0.0, pillars=0.0, routes=0.0, landed=0.0, braces=0.0, pads=0.0, raft=0.0)
    feet = []

    def add(p0, p1, r0, r1, key):
        prims.append((np.array(p0, float), np.array(p1, float), r0, r1))
        kinds.append(key)
        L = np.linalg.norm(np.array(p1, float) - np.array(p0, float))
        vol[key] += (L * 2 * r0 * r1) if key == 'raft' else math.pi * L / 3 * (r0 * r0 + r0 * r1 + r1 * r1)

    for j in range(n):
        if assign[j] in (-3, -6, -7, -8):
            continue                                # no structure reaches this point: do not leave a loose tip
        if j in pins:
            mid = (pos[j] + pins[j]) / 2
            add(pos[j] - tipdir[j] * P.tip_sink, mid, P.tip_d / 2, P.land_d / 2, 'landed')
            add(mid, pins[j] + tipdir[j] * P.tip_sink, P.land_d / 2, P.land_tip_d / 2, 'landed')
            continue
        td = contacts[j].get('tip_d', P.island_tip_d if contacts[j]['kind'] == 'island' else P.tip_d)
        add(pos[j] - tipdir[j] * P.tip_sink, heads[j], td / 2, max(P.tip_base_d, td) / 2, 'tips')
    trunks = []
    n_props = 0
    tanl = math.tan(math.radians(P.leg_angle))
    for ti, t in tinfo.items():
        ci, js, H, dt = t['ci'], t['js'], t['H'], t['d']
        df = dt + (P.foot_d - P.trunk_d)
        fh = min(P.foot_h, max(H - 0.5, 0.5))
        x, y = C[ci]
        for j in js:
            z, b, dv = link[(ci, j)]
            q = bend[j] if j in bend else heads[j] - np.array([0, 0, dv])
            if dv > 0 or j in bend:
                add(q, heads[j], b / 2, b / 2, 'branches')
            root = np.array([x, y, z], float)
            dr = float(_root_d(np.linalg.norm(q - root), b, P))
            while dr > b and not _taper_clear(col, root, q, dr / 2, b / 2, P.clearance):
                dr = max(b, dr - 0.25)                  # no room for the thick end: as thick as fits
            add(root, q, dr / 2, b / 2, 'branches')
            # too long to be made thick enough: a prop from lower down on the trunk makes a triangle of it
            if np.linalg.norm(q - root) > P.branch_slender * P.branch_d_max:
                for fr in (0.6, 0.5, 0.75):
                    pm = root + fr * (q - root)
                    zb = max(P.pad_h + fh + 1.0, pm[2] - np.linalg.norm(pm[:2] - root[:2]) * tanl)
                    p0 = np.array([x, y, zb])
                    if zb <= z - 3.0 and _seg_clear(col, p0[None], pm[None], P.clearance + P.brace_d / 2, skip_end=0.0)[0]:
                        add(p0, pm, P.brace_d / 2, P.brace_d / 2, 'braces')
                        n_props += 1
                        break
        add((x, y, P.pad_h), (x, y, P.pad_h + fh), df / 2, dt / 2, 'trunks')
        add((x, y, P.pad_h + fh), (x, y, H + 0.3), dt / 2, min(dt, P.trunk_top_d) / 2, 'trunks')
        add((x, y, 0), (x, y, P.pad_h), df / 2 + 1.0 - P.pad_lip, df / 2 + 1.0, 'pads')
        feet.append((x, y))
        trunks.append(dict(xy=C[ci], height=H, tips=len(js), d=dt))
    for j in np.flatnonzero(assign == -2):
        x, y, z = heads[j]
        add((x, y, P.pad_h), (x, y, z), thick[j] / 2, thick[j] / 2, 'pillars')
        add((x, y, 0), (x, y, P.pad_h), thick[j] / 2 + 1.2 - P.pad_lip, thick[j] / 2 + 1.2, 'pads')
        feet.append((x, y))
    for j, (path, d) in routes.items():
        for p0, p1 in zip(path[:-1], path[1:]):
            add(p1, p0, d / 2, d / 2, 'routes')
        end = path[-1]
        if end[2] <= P.pad_h + 1.5:                 # the path went all the way to the plate
            add((end[0], end[1], 0), (end[0], end[1], P.pad_h), d / 2 + 2.0 - P.pad_lip, d / 2 + 2.0, 'pads')
            feet.append((end[0], end[1]))
    for j, (end, dirv, ex, on_plate, used) in landed.items():
        if not used:
            continue
        if on_plate:
            add(heads[j], end, P.land_d / 2, P.land_d / 2, 'landed')
            add((end[0], end[1], 0), (end[0], end[1], P.pad_h), P.land_d / 2 + 1.5 - P.pad_lip, P.land_d / 2 + 1.5, 'pads')
            feet.append((end[0], end[1]))
        else:
            L = np.linalg.norm(end - heads[j])
            neck = end - dirv * min(1.5, L / 2)
            add(heads[j], neck, P.land_d / 2, P.land_d / 2, 'landed')
            add(neck, end + dirv * P.tip_sink, P.land_d / 2, P.land_tip_d / 2, 'landed')
    # --- diagonal braces between neighbouring trunks (each one grows out of a trunk, so it needs no support).
    #     A trunk alone is a pole on one foot and the branches pull at it from the side; braces make triangles of them
    n_braces = 0
    tk = [t for t in trunks if t['height'] >= P.brace_min_h]
    tanb = math.tan(math.radians(P.brace_angle))
    done = set()
    braced = np.zeros(len(tk), bool)
    for ia, ta in enumerate(tk):
        dist = [(float(np.linalg.norm(ta['xy'] - tb['xy'])), ib) for ib, tb in enumerate(tk) if ib != ia]
        for dxy, ib in sorted(dist)[:2]:
            if dxy > P.brace_span or (min(ia, ib), max(ia, ib)) in done:
                continue
            done.add((min(ia, ib), max(ia, ib)))
            tb = tk[ib]
            z, flip = P.brace_first, False
            while z <= max(ta['height'], tb['height']) - 3:
                for lo_t, hi_t in ((tb, ta), (ta, tb)) if flip else ((ta, tb), (tb, ta)):
                    z1 = z + dxy * tanb
                    if z > lo_t['height'] - 3 or z1 > hi_t['height'] - 3:
                        continue
                    p0 = np.array([lo_t['xy'][0], lo_t['xy'][1], z])
                    p1 = np.array([hi_t['xy'][0], hi_t['xy'][1], z1])
                    if _seg_clear(col, p0[None], p1[None], P.clearance + P.brace_d / 2, skip_end=0.0)[0]:
                        add(p0, p1, P.brace_d / 2, P.brace_d / 2, 'braces')
                        n_braces += 1
                        braced[ia] = braced[ib] = True
                        break
                z, flip = z + P.brace_step, not flip
    # a trunk with no neighbour to lean on: two legs from the plate, a tripod
    n_legs = 0
    for ia, ta in enumerate(tk):
        if braced[ia] or ta['height'] < P.leg_min_h:
            continue
        zt = min(0.6 * ta['height'], 35.0)
        got = []
        for ang in np.arange(12) * (math.pi / 6):
            dv2 = np.array([math.cos(ang), math.sin(ang)])
            if any(dv2 @ g > 0.3 for g in got):         # legs point apart (at least about 70 deg between them)
                continue
            f = ta['xy'] + dv2 * (zt - P.pad_h) / tanl
            p0 = np.array([f[0], f[1], P.pad_h])
            p1 = np.array([ta['xy'][0], ta['xy'][1], zt])
            if _seg_clear(col, p0[None], p1[None], P.clearance + P.brace_d / 2, skip_end=0.0)[0] \
                    and col.sdf(p0 + [0, 0, 1.0]) >= P.clearance + P.brace_d / 2 + 1.5:
                add(p0, p1, P.brace_d / 2, P.brace_d / 2, 'braces')
                add((f[0], f[1], 0), (f[0], f[1], P.pad_h), P.brace_d / 2 + 1.5 - P.pad_lip, P.brace_d / 2 + 1.5, 'pads')
                feet.append((f[0], f[1]))
                got.append(dv2)
                n_legs += 1
                if len(got) == 2:
                    break
    # --- flat bars on the plate tie all feet into one net, so the whole base comes off the plate in one piece
    if len(feet) > 1:
        Fp = np.array(feet)
        links = set()
        intree = np.zeros(len(Fp), bool)
        intree[0] = True
        best = np.linalg.norm(Fp - Fp[0], axis=1)
        src = np.zeros(len(Fp), int)
        for _ in range(len(Fp) - 1):                # minimum spanning tree: nothing is left loose
            k = int(np.argmin(np.where(intree, np.inf, best)))
            links.add((min(int(src[k]), k), max(int(src[k]), k)))
            intree[k] = True
            dk = np.linalg.norm(Fp - Fp[k], axis=1)
            upd = dk < best
            best[upd] = dk[upd]
            src[upd] = k
        for i in range(len(Fp)):                    # plus the nearest neighbours: a net instead of a chain
            dd = np.linalg.norm(Fp - Fp[i], axis=1)
            for j in np.argsort(dd)[1:1 + P.raft_links]:
                if dd[j] > 0.5:
                    links.add((min(i, int(j)), max(i, int(j))))
        for i, j in sorted(links):
            add((Fp[i][0], Fp[i][1], 0), (Fp[j][0], Fp[j][1], 0), P.raft_w / 2, P.pad_h, 'raft')
    stats = dict(n_contacts=n, n_trunks=len(trunks), n_pillars=int((assign == -2).sum()),
                 n_unrouted=int((assign == -3).sum()), n_left_out=int(((assign == -6) | (assign == -7) | (assign == -8)).sum()),
                 n_left_out_visible=int((assign == -6).sum()), n_left_out_narrow=int((assign == -7).sum()), n_left_out_hole=int((assign == -8).sum()),
                 n_landed=int((assign == -5).sum()), n_pins=len(pins),
                 n_enclosed=int(enclosed.sum()), n_bent=len(bend), n_path=len(routes), n_braces=n_braces, n_legs=n_legs, n_props=n_props,
                 n_tip_fallback=int(bad.sum()), n_tip_touch=n_tip_touch, n_tip_blocked=int(blocked.sum()),
                 volume_mm3={k: round(float(v), 1) for k, v in vol.items()}, volume_total_cm3=round(float(sum(vol.values())) / 1000, 2),
                 trunk_heights=[round(t['height'], 1) for t in trunks], trunk_d=[round(float(t['d']), 1) for t in trunks],
                 tips_per_trunk=[int(t['tips']) for t in trunks],
                 path_d=[round(d, 1) for _, d in routes.values()])
    log('  structure: %d trunks, %d own pillars, %d by path, %d on the model, %d left out, %d unrouted, %d braces (%.1fs)'
        % (stats['n_trunks'], stats['n_pillars'], stats['n_path'], stats['n_landed'], stats['n_left_out'], stats['n_unrouted'], n_braces, time.time() - t0))
    return dict(prims=prims, kinds=kinds, heads=heads, assign=assign, trunks=trunks, stats=stats,
                landed={int(j): dict(end=v[0], exposure=v[3], on_plate=v[3 + 1], used=v[4 + 0]) for j, v in landed.items()})


class _PathGrid:
    """1 mm grid over the collision field for downward-only path search."""

    def __init__(self, col):
        self.col = col
        o = col.lo % 2
        self.S = col.S[o[0]::2, o[1]::2, o[2]::2]
        self.org = (col.lo + o) * col.h              # world position of cell (0,0,0); cells are 1 mm apart
        self.join = np.zeros(self.S.shape, bool)
        self.owner = np.full(self.S.shape, -1, np.int32)     # which trunk or path a join cell belongs to
        self.axes = []                                       # its axis, a list of points

    def cell(self, p):
        return np.clip(np.rint(np.asarray(p) - self.org).astype(int), 0, np.array(self.S.shape) - 1)

    def mark_column(self, xy, z0, z1):
        c0 = self.cell((xy[0], xy[1], z0))
        c1 = self.cell((xy[0], xy[1], z1))
        self.join[c0[0], c0[1], c0[2]:c1[2] + 1] = True
        self.owner[c0[0], c0[1], c0[2]:c1[2] + 1] = len(self.axes)
        self.axes.append(np.array([[xy[0], xy[1], z0], [xy[0], xy[1], z1]], float))

    def mark_path(self, path):
        for p0, p1 in zip(path[:-1], path[1:]):
            for t in np.linspace(0, 1, int(np.linalg.norm(p1 - p0)) + 2):
                c = self.cell(p0 + (p1 - p0) * t)
                self.join[c[0], c[1], c[2]] = True
                self.owner[c[0], c[1], c[2]] = len(self.axes)
        self.axes.append(np.array(path, float))

    def route(self, head, clr):
        free = self.S >= clr
        c = self.cell(head)
        if not free[c[0], c[1], c[2]]:               # nearest free cell around the head
            best = None
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for dz in (-1, 0):
                        q = c + (dx, dy, dz)
                        if (q >= 0).all() and (q < self.S.shape).all() and free[q[0], q[1], q[2]]:
                            dd = dx * dx + dy * dy + dz * dz
                            if best is None or dd < best[0]:
                                best = (dd, q)
            if best is None:
                return None
            c = best[1]
        kplate = int(self.cell((0, 0, 1.0))[2])
        R = np.zeros(self.S.shape[:2], bool)
        R[c[0], c[1]] = True
        layers = [R]
        k = c[2]
        goal = None
        while k > kplate:
            k -= 1
            N = R.copy()
            N[1:] |= R[:-1]
            N[:-1] |= R[1:]
            N[:, 1:] |= N[:, :-1].copy()
            N[:, :-1] |= N[:, 1:].copy()
            N &= free[:, :, k]
            if not N.any():
                return None
            layers.append(N)
            R = N
            hit = N & self.join[:, :, k]
            if hit.any() or k == kplate:
                q = np.argwhere(hit if hit.any() else N)
                goal = q[np.argmin(((q - c[:2]) ** 2).sum(1))]
                break
        if goal is None:
            return None
        cells = [np.array([goal[0], goal[1], k])]
        cur, last = goal, np.zeros(2, int)
        for li in range(len(layers) - 2, -1, -1):      # walk back up to the head
            k += 1
            L = layers[li]
            opts = []
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    q = cur + (dx, dy)
                    if (q >= 0).all() and (q < L.shape).all() and L[q[0], q[1]]:
                        straight = 0 if (dx, dy) == tuple(last) else 1
                        opts.append((((q - c[:2]) ** 2).sum(), straight, dx, dy))
            _, _, dx, dy = min(opts)
            last = np.array([dx, dy])
            cur = cur + last
            cells.append(np.array([cur[0], cur[1], k]))
        pts = [np.asarray(head, float)] + [self.org + q for q in cells[::-1]]
        out = [pts[0]]
        for i in range(1, len(pts) - 1):               # drop collinear points
            a, b = pts[i] - out[-1], pts[i + 1] - pts[i]
            if np.linalg.norm(np.cross(a, b)) > 1e-6:
                out.append(pts[i])
        out.append(pts[-1])
        # where the path meets a trunk or an earlier path it ends on the axis of that one, not a cell beside it:
        # its end then lies inside the other and no rim of it is left hanging in the air
        oid = int(self.owner[goal[0], goal[1], cells[0][2]])
        if oid >= 0 and len(out) >= 2:
            ax = self.axes[oid]
            best = None
            for a, b in zip(ax[:-1], ax[1:]):
                t = float(np.clip((out[-1] - a) @ (b - a) / max((b - a) @ (b - a), 1e-12), 0, 1))
                q = a + (b - a) * t
                dd = float(np.linalg.norm(q - out[-1]))
                if best is None or dd < best[0]:
                    best = (dd, q)
            if best is not None and best[0] <= 2.0:
                out[-1] = best[1]
        return out


BOX_F = np.array([[0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7], [0, 1, 5], [0, 5, 4],
                  [1, 2, 6], [1, 6, 5], [2, 3, 7], [2, 7, 6], [3, 0, 4], [3, 4, 7]])


def prims_to_mesh(prims, kinds=None, seg=10, lip=Params.pad_lip, rib_t=Params.rib_t):
    """Closed frusta (boxes for 'raft') for every primitive, concatenated; shells overlap and slicers union them."""
    ang = np.linspace(0, 2 * math.pi, seg, endpoint=False)
    Vs, Fs, off = [], [], 0
    for pi, (p0, p1, r0, r1) in enumerate(prims):
        ax = p1 - p0
        L = np.linalg.norm(ax)
        if L < 1e-6:
            continue
        ax = ax / L
        if kinds is not None and kinds[pi] == 'rib':            # wall panel: bottom edge p0-p1, heights r0, r1
            hz = np.array([ax[0], ax[1], 0.0])
            hz /= max(np.linalg.norm(hz), 1e-9)
            side = np.array([-hz[1], hz[0], 0.0]) * (rib_t / 2)
            base = np.array([p0 - side, p1 - side, p1 + side, p0 + side])
            top = base + np.array([[0, 0, r0], [0, 0, r1], [0, 0, r1], [0, 0, r0]])
            Vs.append(np.concatenate([base, top]))
            Fs.append(BOX_F + off)
            off += 8
            continue
        if kinds is not None and kinds[pi] == 'raft':
            side = np.array([-ax[1], ax[0], 0.0])
            up = np.array([0, 0, r1])
            wb, wt = side * max(r0 - lip, 0.3), side * r0      # narrower at the plate
            base = np.array([p0 - wb, p1 - wb, p1 + wb, p0 + wb])
            top = np.array([p0 - wt, p1 - wt, p1 + wt, p0 + wt]) + up
            Vs.append(np.concatenate([base, top]))
            Fs.append(BOX_F + off)
            off += 8
            continue
        ref = np.array([1.0, 0, 0]) if abs(ax[0]) < 0.9 else np.array([0, 1.0, 0])
        e1 = np.cross(ax, ref)
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(ax, e1)
        ring = np.cos(ang)[:, None] * e1 + np.sin(ang)[:, None] * e2
        v = np.concatenate([p0 + ring * r0, p1 + ring * r1, [p0], [p1]])
        i = np.arange(seg)
        j = (i + 1) % seg
        f = np.concatenate([np.c_[i, j, seg + i], np.c_[j, seg + j, seg + i],
                            np.c_[np.full(seg, 2 * seg), j, i], np.c_[np.full(seg, 2 * seg + 1), seg + i, seg + j]])
        Vs.append(v)
        Fs.append(f + off)
        off += len(v)
    return np.concatenate(Vs), np.concatenate(Fs).astype(np.int32)


def force_deficit(contacts, info, P=Params):
    """How many contact points are missing to hold the largest layers against the peel force.

    Every layer of area A needs at least A / area_per_point contact points at or below it.
    A model that stands on the plate is held by the plate.
    """
    A = info['layer_areas']
    zs = info['z0'] + np.arange(len(A)) * info['h']
    solid = np.flatnonzero(A > 0)
    if not len(solid) or zs[solid[0]] <= P.plate_tol:
        return 0
    cz = np.sort(np.array([c['pos'][2] for c in contacts], float))
    have = np.searchsorted(cz, zs + info['h'], side='right')
    return int(max(0, np.max(np.ceil(A / P.area_per_point) - have)))


# ----------------------------------------------------------- load check
NO_SUPPORT = (-3, -6, -7, -8)


class _UF:
    """Union-find over runs, with a 'held by the plate' flag and a list of underside voxels per set.

    born = layer in which the oldest run of the set appeared; joined = two sets that both existed before came
    together in it (a set that is not joined is one piece growing up from where it started, e.g. a blade)."""

    def __init__(self):
        self.p, self.plate, self.under, self.born, self.joined = [], [], [], [], []

    def add(self, plate, k=0):
        self.p.append(len(self.p))
        self.plate.append(plate)
        self.under.append([])
        self.born.append(k)
        self.joined.append(False)
        return len(self.p) - 1

    def find(self, a):
        p = self.p
        r = a
        while p[r] != r:
            r = p[r]
        while p[a] != r:
            p[a], a = r, p[a]
        return r

    def union(self, a, b, k=None):
        a, b = self.find(a), self.find(b)
        if a == b:
            return a
        if len(self.under[a]) < len(self.under[b]):
            a, b = b, a
        self.p[b] = a
        self.plate[a] = self.plate[a] or self.plate[b]
        self.joined[a] = self.joined[a] or self.joined[b] or (k is not None and self.born[a] < k and self.born[b] < k)
        self.born[a] = min(self.born[a], self.born[b])
        self.under[a].extend(self.under[b])
        self.under[b] = []
        return a


def _load_limit(n, P=Params):
    """Accepted pull on the worst of the n tips that hold a part, see Params.load_limit."""
    if n <= P.load_few or P.load_limit_many <= P.load_limit:
        return float(P.load_limit)
    if n >= P.load_many:
        return float(P.load_limit_many)
    return P.load_limit + (P.load_limit_many - P.load_limit) * (n - P.load_few) / (P.load_many - P.load_few)


def _tip_share(xy, C, Fz, R):
    """Peel force Fz pulling at C, shared by tips at xy (n,2) glued to a rigid part.

    Every tip holds the part over a disc of radius R (axial stiffness 1, bending stiffness R^2/4), so tips in a
    line can still resist a little turning. Returns the pull on every tip, the edge load of the bending included."""
    n = len(xy)
    o = xy.mean(0)
    d = xy - o
    M = d.T @ d + np.eye(2) * (n * R * R / 4)
    bc = np.linalg.solve(M, Fz * (C - o))
    return Fz / n + d @ bc + R * float(np.hypot(*bc))


class _Limb:
    """One connected piece of a layer and the sections below it that carry it, down to the last support tip.

    sec: rows (x, y, area, var x, cov xy, var y, z) from the bottom up; held = it leads down to a tip, the plate or a
    piece that is held; under = underside voxels since the last tip, where a new point can go."""
    __slots__ = ('sec', 'held', 'under')

    def __init__(self, sec, held, under):
        self.sec, self.held, self.under = sec, held, under

    def ratio(self, C, A, P):
        """How hard a pull on area A at C bends the worst section: 1 = the limit. (lever / thickness of the section)
        x (A / area of the section) / limb_reach; the thickness is measured in the direction of the lever."""
        # areas are averaged over 3 layers: on a thin rod the number of voxels jumps from layer to layer
        a = np.pad(self.sec[:, 2], 1, mode='edge')
        a = (a[:-2] + a[1:-1] + a[2:]) / 3
        A = min(A, float(np.mean(self.sec[-3:, 2]))) if len(a) >= 3 else A
        d = C - self.sec[:, :2]
        far = (d * d).sum(1) > 1e-6                 # straight below the pull there is no lever
        if not far.any():
            return 0.0
        d, S, a = d[far], self.sec[far], a[far]
        L2 = (d * d).sum(1)
        var = (d[:, 0] ** 2 * S[:, 3] + 2 * d[:, 0] * d[:, 1] * S[:, 4] + d[:, 1] ** 2 * S[:, 5]) / L2
        return float((A / a * np.sqrt(L2) / (2.2 * np.sqrt(var))).max()) / P.limb_reach


def load_check(V, F, contacts, assign, P=Params, avoid=None, fix=True, log=print):
    """Layer by layer: the peel force on the newest layer of every part that hangs on supports, shared by
    the tips that already hold that part (rigid part, see _tip_share). Where a tip would have to hold more
    than the limit for a part on that many tips (_load_limit), and fix is set, a new point is placed on the
    underside of that part, as close as possible to where the force pulls.

    Every tip is taken to hold the part over a disc of `radius` (the same reach the contact points are placed
    with). Parts that hang on no tip at this voxel size are skipped (the independent island check covers them).

    Returns dict(u_max, limit, tips, excess, at, layers_over, new): u = pull on a tip in units of area_per_point,
    reported for the part and layer where u / limit is largest; excess = how far u is over the limit there."""
    h = P.load_voxel
    vox = voxelize(V, F, h, shift=(0.37, 0.41, 0.5))
    nx, ny, nz = vox.shape
    avoid = np.zeros((0, 3)) if avoid is None else np.asarray(avoid, float).reshape(-1, 3)
    tips = [np.asarray(c['pos'], float) for c, a in zip(contacts, assign) if a not in NO_SUPPORT and c['kind'] != 'rib_leg']
    nors = [np.asarray(c['normal'], float) for c, a in zip(contacts, assign) if a not in NO_SUPPORT and c['kind'] != 'rib_leg']
    tk = {}                                         # layer -> list of tip indices that start there
    for t, (p, n) in enumerate(zip(tips, nors)):
        q = p - n * (0.5 * h)
        ijk = np.rint((q + vox.shift) / h).astype(int) - vox.lo
        tk.setdefault(int(np.clip(ijk[2], 0, nz - 1)), []).append((t, int(ijk[0]), int(ijk[1]), 0))
    uf = _UF()
    tip_run = {}                                    # tip index -> run id
    tip_xy = {}
    pending = []
    new = []
    u_max, at, over = 0.0, None, 0
    r_max, lim_at, n_at = 0.0, float(P.load_limit), 0
    s_max, s_at = 0.0, None
    no_tip = {}                                     # root -> [z first, z last, layers, largest layer area, x, y]
    lab_prev = None
    limbs = {}                                      # run id of the layer below -> _Limb
    slack = {}                                      # pieces bent too far: rounded place where they start -> worst case
    limb_max, limb_at = 0.0, None
    capacity = float(P.area_per_point)
    wait = max(2, int(math.ceil(P.radius / h)))     # layers a tip keeps looking for the part it holds
    SL = 32
    for z0 in range(0, nz, SL):
        sol = vox.slab(z0, min(nz, z0 + SL)) < 0
        for kk in range(sol.shape[2]):
            k = z0 + kk
            L = sol[:, :, kk]
            zw = (vox.lo[2] + k) * h - vox.shift[2]
            if not L.any():
                lab_prev = None
                limbs = {}
                continue
            # runs along y in every row x
            pad = np.zeros((nx, ny + 2), np.int8)
            pad[:, 1:-1] = L
            dd = np.diff(pad, axis=1)
            sx, sy = np.nonzero(dd == 1)
            _, ey = np.nonzero(dd == -1)
            on_plate = zw <= P.plate_tol
            ids = np.array([uf.add(on_plate, k) for _ in range(len(sx))], int)
            lab = np.full((nx, ny), -1, int)
            ln = ey - sy
            lab[np.repeat(sx, ln), np.concatenate([np.arange(a, b) for a, b in zip(sy, ey)])] = np.repeat(ids, ln)
            # joins: next row in this layer, same cell in the layer below
            pairs = [np.stack([lab[:-1][(lab[:-1] >= 0) & (lab[1:] >= 0)], lab[1:][(lab[:-1] >= 0) & (lab[1:] >= 0)]], 1)]
            if lab_prev is not None:
                m = (lab >= 0) & (lab_prev >= 0)
                pairs.append(np.stack([lab[m], lab_prev[m]], 1))
            # A thin part that leans (a blade, a strand) moves sideways by a voxel from one layer to the next and
            # then has no voxel directly below it. A run with nothing directly below is joined to what lies within
            # one voxel below it; only what has nothing there either starts a part of its own.
            if lab_prev is not None and len(ids):
                orphan = np.setdiff1d(ids, np.unique(pairs[1][:, 0]))
                if len(orphan):
                    om = np.isin(lab, orphan)
                    pp = np.full((nx + 2, ny + 2), -1, int)
                    pp[1:-1, 1:-1] = lab_prev
                    for di in (-1, 0, 1):
                        for dj in (-1, 0, 1):
                            if di or dj:
                                sh = pp[1 + di:nx + 1 + di, 1 + dj:ny + 1 + dj]
                                m = om & (sh >= 0)
                                if m.any():
                                    pairs.append(np.stack([lab[m], sh[m]], 1))
            pr = np.unique(np.concatenate(pairs), axis=0)
            for a, b in pr:
                uf.union(int(a), int(b), k)
            # underside voxels (nothing below) are where new points can go
            if not on_plate:
                below = np.zeros((nx, ny), bool) if lab_prev is None else lab_prev >= 0
                ui, uj = np.nonzero(L & ~below)
                for i, j in zip(ui[::2], uj[::2]):
                    uf.under[uf.find(int(lab[i, j]))].append((int(i), int(j), k))
            # tips that start here (or a layer or two above, if their voxel was empty)
            # A sharp or thin end (the point of a blade, a strand of hair) is thinner than a voxel here: the part
            # then shows up some layers higher and, when it leans, to the side. So a tip keeps looking for its part
            # over `radius` of height, a voxel further out with every layer, and takes the nearest voxel it finds.
            # The first voxels of such an end can also be cut off from the rest (a layer with no voxel in between).
            # A tip whose part is missing in this layer takes the nearest voxel it finds, and the two are one part.
            here = None
            touched = []                            # (run, tip) attached in this layer
            for t, i, j, tries in tk.get(k, []) + pending:
                if t in tip_run:
                    if here is None:
                        here = set(uf.find(int(a)) for a in ids)
                    if uf.find(tip_run[t]) in here:
                        continue
                r = min(1 + tries, wait)
                i0, j0 = max(0, i - r), max(0, j - r)
                win = lab[i0:i + r + 1, j0:j + r + 1]
                wi, wj = np.nonzero(win >= 0)
                if len(wi):
                    n = int(np.argmin((wi + i0 - i) ** 2 + (wj + j0 - j) ** 2))
                    run = int(win[wi[n], wj[n]])
                    if t in tip_run:
                        uf.union(tip_run[t], run)
                        here = None
                    tip_run[t] = run
                    tip_xy[t] = tips[t][:2]
                    touched.append(run)
            pending = [(t, i, j, n + 1) for t, i, j, n in tk.get(k, []) + pending if n < wait]
            xw = (np.arange(nx) + vox.lo[0]) * h - vox.shift[0]
            yw0 = (vox.lo[1]) * h - vox.shift[1]
            # bending of the pieces that grow out of the rest: every connected piece of this layer is followed down
            # through the layers to the last tip, whatever part it belongs to and also on a part that stands on the plate
            grp = _pieces(len(ids), pairs[0] - ids[0])
            ng = int(grp.max()) + 1
            ci, cj = np.nonzero(lab >= 0)
            cg = grp[lab[ci, cj] - ids[0]]
            cx, cy = xw[ci], yw0 + cj * h
            cnt = np.bincount(cg, minlength=ng).astype(float)
            mx, my = np.bincount(cg, cx, ng) / cnt, np.bincount(cg, cy, ng) / cnt
            dx, dy = cx - mx[cg], cy - my[cg]
            own = h * h / 12
            sec = np.c_[mx, my, cnt * h * h, np.bincount(cg, dx * dx, ng) / cnt + own, np.bincount(cg, dx * dy, ng) / cnt,
                        np.bincount(cg, dy * dy, ng) / cnt + own, np.full(ng, zw)]
            par = [set() for _ in range(ng)]
            for q in pairs[1:]:
                for a, b in np.unique(q, axis=0):
                    par[grp[a - ids[0]]].add(int(b))
            below = np.zeros((nx, ny), bool) if lab_prev is None else lab_prev >= 0
            fresh = [[] for _ in range(ng)]
            fm = ~below[ci, cj]
            for i, j, g_ in zip(ci[fm], cj[fm], cg[fm]):
                fresh[g_].append((int(i), int(j), k))
            hit = set(int(grp[r_ - ids[0]]) for r_ in touched)
            limbs_new = {}
            for g_ in range(ng):
                C, A = sec[g_, :2], float(sec[g_, 2])
                up = {id(limbs[b]): limbs[b] for b in par[g_] if b in limbs}.values()
                up = [m for m in up if m.held]
                if on_plate:
                    m = _Limb(sec[g_:g_ + 1], True, [])
                elif g_ in hit:                     # a tip right here: everything above starts from it
                    m = _Limb(sec[g_:g_ + 1], True, [])
                elif up:                            # where pieces grow together the one that is held best carries the rest
                    m = min(up, key=lambda q: q.ratio(C, A, P))
                    m = _Limb(np.concatenate([m.sec, sec[g_:g_ + 1]]), True, m.under + fresh[g_])
                    r_ = m.ratio(C, A, P) if A >= P.limb_min_area else 0.0
                    if r_ > 1.0 and fix:
                        got = _limb_point(vox, m, C, A, tips, avoid, P)
                        if got is not None:
                            pos, nrm, kc = got
                            tips.append(pos)
                            nors.append(nrm)
                            tip_run[len(tips) - 1] = int(ids[np.flatnonzero(grp == g_)[0]])
                            tip_xy[len(tips) - 1] = pos[:2]
                            new.append(dict(pos=pos, normal=nrm, kind='load', why='limb', must=False))
                            top = m.sec[:, 6] >= (vox.lo[2] + kc) * h - vox.shift[2] - 1e-6
                            m = _Limb(m.sec[top], True, [q for q in m.under if q[2] >= kc])
                            r_ = m.ratio(C, A, P)
                    if r_ > limb_max:
                        limb_max, limb_at = r_, [round(float(C[0]), 1), round(float(C[1]), 1), round(float(zw), 1)]
                    if r_ > 1.0:                    # still bent too far: no room for a point. One entry per piece
                        key = tuple(np.round(m.sec[0, [0, 1, 6]] / 2).astype(int).tolist())
                        if key not in slack or r_ > slack[key][0]:
                            slack[key] = (r_, [round(float(C[0]), 1), round(float(C[1]), 1), round(float(zw), 1)], A)
                else:
                    m = _Limb(sec[g_:g_ + 1], False, [])
                for r_id in ids[grp == g_]:
                    limbs_new[int(r_id)] = m
            limbs = limbs_new
            # load per part hanging on supports
            roots = {}
            for rid, x, a, b in zip(ids, sx, sy, ey):
                rt = uf.find(int(rid))
                if uf.plate[rt]:
                    continue
                e = roots.setdefault(rt, [0.0, 0.0, 0.0, 1e9, -1e9, 1e9, -1e9])
                w = (b - a) * h * h
                e[0] += w
                e[1] += w * xw[x]
                e[2] += w * (yw0 + (a + b - 1) / 2 * h)
                e[3], e[4] = min(e[3], xw[x]), max(e[4], xw[x])
                e[5], e[6] = min(e[5], yw0 + a * h), max(e[6], yw0 + (b - 1) * h)
            if not roots:
                lab_prev = lab
                continue
            by_root = {}
            for t, run in tip_run.items():
                by_root.setdefault(uf.find(run), []).append(t)
            for rt, (A, sxw, syw, x0, x1, y0, y1) in roots.items():
                C = np.array([sxw / A, syw / A])
                # one piece growing up from where it started (not yet joined with another): it also bends. How far
                # its newest layer may reach sideways past the nearest tip is limited by how thick it is there.
                solo = not uf.joined[rt]
                width = max(h, A / math.hypot(x1 - x0 + h, y1 - y0 + h))
                s = 0.0
                lim = float(P.load_limit)
                for _ in range(6 if fix else 1):
                    ts = by_root.get(rt, [])
                    if not ts:
                        # a part that hangs on no tip the check could find: nothing to share the force, so it
                        # cannot be judged here. It is recorded and reported, never passed over in silence.
                        u = 0.0
                        e = None
                        for key in [key for key in no_tip if key != rt and uf.find(key) == rt]:
                            o = no_tip.pop(key)
                            e = o if e is None else [min(e[0], o[0]), max(e[1], o[1]), e[2] + o[2], max(e[3], o[3])] + (e[4:] if e[0] <= o[0] else o[4:])
                        o = no_tip.get(rt)
                        if o is not None:
                            e = o if e is None else [min(e[0], o[0]), max(e[1], o[1]), e[2] + o[2], max(e[3], o[3])] + (e[4:] if e[0] <= o[0] else o[4:])
                        if e is None:
                            e = [zw, zw, 0, 0.0, float(C[0]), float(C[1])]
                        e[1], e[2], e[3] = zw, e[2] + 1, max(e[3], A)
                        no_tip[rt] = e
                        break
                    xy = np.array([tip_xy[t] for t in ts])
                    f = _tip_share(xy, C, A * P.peel_factor, P.radius)
                    u = float(f.max()) / capacity
                    worst = xy[int(f.argmax())]
                    lim = _load_limit(len(ts), P)
                    s = math.sqrt(float(((xy - C) ** 2).sum(1).min())) / (P.slender_reach * width) if solo else 0.0
                    if (u <= lim and s <= 1.0) or not fix:
                        break
                    # a new point on the underside of this part, as close as possible to where the force pulls
                    # (the underside of this very layer counts: a nearly level patch shows up whole within one layer
                    #  of this check, and a tip under it holds it from its first printed layer on)
                    cand = np.array(uf.under[rt], float).reshape(-1, 3)
                    if not len(cand):
                        break
                    cw = (cand + vox.lo) * h - vox.shift
                    far = np.ones(len(cw), bool)
                    for q in avoid:
                        far &= ((cw - q) ** 2).sum(1) > P.radius ** 2
                    d2 = np.full(len(cw), np.inf)           # distance to the nearest tip that holds this part ...
                    for q in [tip_xy[t] for t in ts]:
                        d2 = np.minimum(d2, ((cw[:, :2] - q) ** 2).sum(1))
                    for q in tips:                          # ... or to any other tip (one a layer higher is not holding yet)
                        d2 = np.minimum(d2, ((cw - q) ** 2).sum(1))
                    # among the nearest candidates that face down, take the one that unloads the worst tip most.
                    # On a small piece every spot can be closer than `radius` to a tip: then closer spots are taken
                    best = None
                    for gap in (P.radius, P.load_spacing) if P.load_spacing < P.radius else (P.radius,):
                        ok = far & (d2 > gap * gap)
                        order = np.flatnonzero(ok)[np.argsort(((cw[ok, :2] - C) ** 2).sum(1))]
                        for ci in order[:60]:
                            i, j, kc = cand[ci].astype(int)
                            b3 = vox.block(i, j, kc)
                            g = np.array([b3[2, 1, 1] - b3[0, 1, 1], b3[1, 2, 1] - b3[1, 0, 1], b3[1, 1, 2] - b3[1, 1, 0]], float)
                            gl = np.linalg.norm(g)
                            if gl < 1e-9 or g[2] / gl > -P.load_facing:
                                continue
                            nrm = g / gl
                            pos = vox.world((i, j, kc)) - float(b3[1, 1, 1]) * nrm
                            f2 = _tip_share(np.vstack([xy, pos[:2]]), C, A * P.peel_factor, P.radius)
                            if best is None or f2.max() < best[0]:
                                best = (float(f2.max()), pos, nrm)
                        if best is not None:
                            break
                    placed = best is not None
                    if placed:
                        _, pos, nrm = best
                        t = len(tips)
                        tips.append(pos)
                        nors.append(nrm)
                        tip_run[t] = rt
                        tip_xy[t] = pos[:2]
                        by_root.setdefault(rt, []).append(t)
                        # on a part that few tips hold the point is needed like the one under an island: it gets
                        # a support even where one is hard to cut out again or stands in sight
                        new.append(dict(pos=pos, normal=nrm, kind='load', why='pull' if u > lim else 'reach',
                                        must=bool(len(ts) <= P.load_few and u > lim)))
                    if not placed:
                        break
                if u > lim:
                    over += 1
                if s > s_max:
                    s_max, s_at = s, [round(float(C[0]), 1), round(float(C[1]), 1), round(float(zw), 1)]
                if u / lim > r_max:
                    r_max, u_max, lim_at, n_at = u / lim, u, lim, len(by_root.get(rt, []))
                    at = [round(float(worst[0]), 1), round(float(worst[1]), 1), round(float(zw), 1)]
            lab_prev = lab
    blind = [dict(at=[round(e[4], 1), round(e[5], 1), round(e[0], 1)], height=round(e[2] * h, 1), area=round(e[3], 1))
             for e in no_tip.values() if e[2] * h >= P.load_blind_h]
    blind.sort(key=lambda g: -g['height'])
    return dict(u_max=u_max, at=at, layers_over=over, new=new, limit=lim_at, tips=n_at, excess=max(0.0, u_max - lim_at),
                fix=int(P.load_fix), blind=blind, reach_max=s_max, reach_at=s_at,
                limb_max=limb_max, limb_at=limb_at,
                limbs=[dict(at=a, ratio=round(r, 2), area=round(A, 1)) for r, a, A in sorted(slack.values(), key=lambda q: -q[0])])


def _pieces(n, pairs):
    """Group number (0, 1, ...) of each of n runs; pairs (m,2) = runs that touch."""
    p = list(range(n))

    def find(a):
        while p[a] != a:
            p[a] = p[p[a]]
            a = p[a]
        return a
    for a, b in np.unique(pairs, axis=0):
        a, b = find(int(a)), find(int(b))
        p[max(a, b)] = min(a, b)
    return np.unique([find(i) for i in range(n)], return_inverse=True)[1].reshape(-1)


def _limb_point(vox, m, C, A, tips, avoid, P):
    """Place for a point that keeps the piece m from bending: on its underside, as close to the pull at C as possible.
    Returns (pos, normal, layer) or None."""
    cand = np.array(m.under, float).reshape(-1, 3)
    if not len(cand):
        return None
    cw = (cand + vox.lo) * vox.h - vox.shift
    d2 = np.full(len(cw), np.inf)
    for q in tips:
        d2 = np.minimum(d2, ((cw - q) ** 2).sum(1))
    ok = d2 > P.load_spacing ** 2
    for q in avoid:
        ok &= ((cw - q) ** 2).sum(1) > P.radius ** 2
    order = np.flatnonzero(ok)[np.argsort(((cw[ok, :2] - C) ** 2).sum(1), kind='stable')]
    for facing in (P.load_facing, P.limb_facing):
        for c in order[:60]:
            i, j, kc = cand[c].astype(int)
            b3 = vox.block(i, j, kc)
            g = np.array([b3[2, 1, 1] - b3[0, 1, 1], b3[1, 2, 1] - b3[1, 0, 1], b3[1, 1, 2] - b3[1, 1, 0]], float)
            gl = np.linalg.norm(g)
            if gl < 1e-9 or g[2] / gl > -facing:
                continue
            top = m.sec[:, 6] >= cw[c, 2] - 1e-6        # does it help? only the sections above it are left to bend
            if _Limb(m.sec[top], True, []).ratio(C, A, P) > 0.9 * m.ratio(C, A, P):
                continue
            nrm = g / gl
            return vox.world((i, j, kc)) - float(b3[1, 1, 1]) * nrm, nrm, int(kc)
    return None


# ----------------------------------------------------------- hollows
def find_hollows(V, F, P=Params):
    """Hollows that make trouble whatever the supports are.

    The part hangs upside down from the build plate and the film is at the newest layer. A hollow that opens towards
    the film (a bowl standing upright) and has no way out through the layers already printed is shut off by the film
    and sucks on it at every layer. One that opens towards the plate (a cup upside down) is open and harmless.

    Returns (cups, closed). cups: list of dict(area = largest shut area in one layer, at, z0, z1, layers), largest
    first; closed: volumes (mm3) of cavities with no opening at all: liquid resin stays inside, and the file of
    solid_union() has them filled."""
    h = P.load_voxel
    vox = voxelize(V, F, h, shift=(0.37, 0.41, 0.5))
    nx, ny, nz = vox.shape
    p = [0]                                         # set 0 = the outside

    def find(a):
        while p[a] != a:
            p[a] = p[p[a]]
            a = p[a]
        return a
    rec = {}                                        # set -> [largest area, x, y, z0, z1, layers]
    prev = None
    for z0 in range(0, nz, 32):
        sol = vox.slab(z0, min(nz, z0 + 32)) < 0
        for kk in range(sol.shape[2]):
            air = ~sol[:, :, kk]
            zw = (vox.lo[2] + z0 + kk) * h - vox.shift[2]
            if zw < 0:
                continue                            # below the plate
            if air.all():
                prev = np.zeros((nx, ny), int)
                continue
            seed = np.zeros((nx, ny), bool)
            seed[0] = seed[-1] = True
            seed[:, 0] = seed[:, -1] = True
            lab = np.where(_flood(seed, air), 0, -1)
            rest = air & (lab < 0)
            now = []
            while rest.any():
                i, j = np.unravel_index(np.argmax(rest), rest.shape)
                s0 = np.zeros((nx, ny), bool)
                s0[i, j] = True
                b = _flood(s0, rest)
                rest &= ~b
                if b.sum() < 4:
                    continue
                p.append(len(p))
                lab[b] = len(p) - 1
                now.append((len(p) - 1, b))
            if prev is not None:
                m = (lab >= 0) & (prev >= 0) & (lab + prev > 0)
                for a, b in np.unique(np.stack([lab[m], prev[m]], 1), axis=0):
                    a, b = find(int(a)), find(int(b))
                    if a == b:
                        continue
                    a, b = min(a, b), max(a, b)
                    p[b] = a
                    if b in rec:                    # keep the record of a hollow that finds a way out only now
                        rec.setdefault(('was', b), rec.pop(b)) if a == 0 else None
                        if a and a in rec:
                            o, q = rec[a], rec.pop(b)
                            rec[a] = (o[:3] if o[0] >= q[0] else q[:3]) + [min(o[3], q[3]), max(o[4], q[4]), o[5] + q[5]]
                        elif a:
                            rec[a] = rec.pop(b)
            area = {}
            for n, b in now:
                r = find(n)
                if r:
                    area.setdefault(r, []).append(b)
            for r, bs in area.items():
                b = np.logical_or.reduce(bs)
                A = float(b.sum()) * h * h
                e = rec.setdefault(r, [0.0, 0.0, 0.0, zw, zw, 0])
                if A > e[0]:
                    q = np.argwhere(b).mean(0)
                    e[:3] = [A, (q[0] + vox.lo[0]) * h - vox.shift[0], (q[1] + vox.lo[1]) * h - vox.shift[1]]
                e[4], e[5] = zw, e[5] + 1
            prev = lab
    cups = [dict(area=round(e[0]), at=[round(float(e[1]), 1), round(float(e[2]), 1)], z0=round(float(e[3]), 1), z1=round(float(e[4]), 1), layers=e[5])
            for e in rec.values() if e[0] >= P.suction_min and e[5] * h >= P.suction_min_h]
    cups.sort(key=lambda c: -c['area'])
    sh = shell_labels(F, len(V))
    T = np.asarray(V)[np.asarray(F)]
    vol = np.einsum('ij,ij->i', T[:, 0], np.cross(T[:, 1], T[:, 2])) / 6
    _, inv = np.unique(sh, return_inverse=True)
    vol = np.bincount(inv.reshape(-1), vol)
    closed = sorted((round(float(-v), 1) for v in vol if v <= -P.cavity_min), reverse=True)
    return cups, closed


# ----------------------------------------------------------- walls
def plan_ribs(V, F, contacts, P=Params, mask=None, log=print):
    """Thin walls with a row of teeth along groups of points that sit close together on a downward face.

    A group (points within 2 x radius of each other, at least rib_min_points) gets parallel walls, rib_spacing
    apart, running along the way the face slopes down (along its longest extent if it is flat). Along every wall
    a tooth every tooth_step touches the lowest model surface above it, where that surface faces down, lies
    within radius of a point of the group and mask(pos, normal) allows it. Points of the group that a tooth now
    holds are no longer needed.

    Returns (walls, covered): walls = list of dict(top (n,3) tooth points, nor (n,3), bottom (n,3)), covered =
    set of contact indices."""
    if not contacts:
        return [], set()
    col = collision(V, F, 0.25)
    low = col.free_height(0.0)                      # lowest model surface above every column
    pos = np.array([c['pos'] for c in contacts]).reshape(-1, 3)
    nor = np.array([c['normal'] for c in contacts]).reshape(-1, 3)
    ok = np.array([c['kind'] not in ('tooth', 'rib_leg') for c in contacts]) & (nor[:, 2] <= -P.rib_face)
    if mask is not None and ok.any():
        ok[ok] = np.asarray(mask(pos[ok], nor[ok]), bool)
    idx = np.flatnonzero(ok)
    lab = -np.ones(len(pos), int)
    groups = []
    for s0 in idx:
        if lab[s0] >= 0:
            continue
        lab[s0] = len(groups)
        stack, mem = [s0], []
        while stack:
            a = stack.pop()
            mem.append(a)
            d = np.linalg.norm(pos[idx] - pos[a], axis=1)
            for b in idx[(d <= 2 * P.radius) & (lab[idx] < 0)]:
                lab[b] = lab[s0]
                stack.append(b)
        groups.append(np.array(mem))
    walls = []
    covered = set()
    need = P.pad_h + 2.0 + P.tooth_len + P.rib_h    # room below a tooth for the wall and a leg
    for g in groups:
        if len(g) < P.rib_min_points:
            continue
        Q, N = pos[g], nor[g]
        hz = N[:, :2].sum(0)
        if np.linalg.norm(hz) > 0.3 * len(g):
            dvec = hz / np.linalg.norm(hz)          # the way the face slopes down
        else:
            w, ev = np.linalg.eigh(np.cov((Q[:, :2] - Q[:, :2].mean(0)).T))
            dvec = ev[:, -1]                        # flat: along the longest extent
        evec = np.array([-dvec[1], dvec[0]])
        u, v = Q[:, :2] @ dvec, Q[:, :2] @ evec
        span = v.max() - v.min()
        n_w = int(span // P.rib_spacing) + 1
        v0 = v.min() + (span - (n_w - 1) * P.rib_spacing) / 2
        us = np.arange(u.min() - P.radius, u.max() + P.radius + 1e-6, P.tooth_step)
        for k in range(n_w):
            vk = v0 + k * P.rib_spacing
            xy = us[:, None] * dvec + vk * evec
            zf = col.col(low, xy)
            p = np.c_[xy, zf]
            good = (zf < 1e8) & (zf >= need)
            near = np.zeros(len(p), bool)
            if good.any():
                near[good] = (np.linalg.norm(p[good][:, None, :] - Q[None], axis=2) <= P.radius).any(1)
            good &= near
            nn = np.zeros((len(p), 3))
            for i in np.flatnonzero(good):
                nn[i] = surface_normal(col, p[i])
            good &= nn[:, 2] <= -P.rib_face
            if mask is not None and good.any():
                good[good] = np.asarray(mask(p[good], nn[good]), bool)
            # the top edge stays tooth_len away from the surface measured along its normal (more height on slopes)
            zt = zf - P.tooth_len / np.maximum(-nn[:, 2], 0.4)
            seg_ok = np.zeros(len(p), bool)
            clr = P.rib_t / 2 + 0.25
            for i in range(len(p) - 1):
                if not (good[i] and good[i + 1]) or abs(zf[i + 1] - zf[i]) > 3 * P.tooth_step:
                    continue
                f = np.linspace(0, 1, 5)[:, None]
                top = np.c_[xy[i] + (xy[i + 1] - xy[i]) * f, zt[i] + (zt[i + 1] - zt[i]) * f[:, 0]]
                edge = np.concatenate([top, top - [0, 0, P.rib_h / 2], top - [0, 0, P.rib_h]])
                if (col.sdf(edge) < clr).any():     # the wall would run into the model
                    continue
                seg_ok[i] = True
            i = 0
            while i < len(p) - 1:
                if not seg_ok[i]:
                    i += 1
                    continue
                j = i
                while j < len(p) - 1 and seg_ok[j]:
                    j += 1
                run = np.arange(i, j + 1)           # samples i..j, segments i..j-1
                if (len(run) - 1) * P.tooth_step >= P.rib_min_len:
                    top = p[run]
                    walls.append(dict(top=top, nor=nn[run], bottom=np.c_[xy[run], zt[run] - P.rib_h]))
                i = j
    if not walls:
        return [], set()
    T = np.concatenate([w['top'] for w in walls])
    for gi in idx:
        d = np.linalg.norm(T - pos[gi], axis=1).min()
        if d <= (1.0 if contacts[gi]['kind'] == 'island' else P.radius):
            covered.add(int(gi))
    return walls, covered


def _build(V, F, points, P, log, rib_mask=None):
    """Structure for the contact points; with P.ribs, groups of points become walls with teeth.

    Returns (contacts, st): contacts = the points that still have their own tip, the legs of the walls
    (kind 'rib_leg') and the teeth (kind 'tooth'); st['assign'] lines up with it (-10 = tooth on a wall)."""
    walls, covered = plan_ribs(V, F, points, P, rib_mask, log) if P.ribs else ([], set())
    for attempt in range(2):
        legs = []
        for wi, w in enumerate(walls):
            n = len(w['top'])
            step = max(1, int(round(P.rib_leg_step / P.tooth_step)))
            for i in sorted(set(list(range(0, n, step)) + [n - 1])):
                legs.append(dict(pos=w['bottom'][i], normal=np.array([0, 0, -1.0]), kind='rib_leg', tip_d=P.rib_leg_d, wall=wi))
        sc = [c for i, c in enumerate(points) if i not in covered] + legs
        st = build_structure(V, F, sc, P, log)
        nl = len(sc) - len(legs)
        held = {}
        for c, a in zip(legs, st['assign'][nl:]):
            held.setdefault(c['wall'], []).append(a not in NO_SUPPORT)
        bad = [wi for wi in range(len(walls)) if not any(held.get(wi, [False]))]
        if not bad or attempt == 1:
            break
        log('  %d wall(s) could not be carried down, using single tips there' % len(bad))
        walls = [w for wi, w in enumerate(walls) if wi not in bad]
        T = np.concatenate([w['top'] for w in walls]) if walls else np.zeros((0, 3))
        covered = set(i for i in covered if len(T) and np.linalg.norm(T - points[i]['pos'], axis=1).min()
                      <= (1.0 if points[i]['kind'] == 'island' else P.radius))
    teeth = []
    for w in walls:
        for i in range(len(w['top']) - 1):
            st['prims'].append((w['bottom'][i], w['bottom'][i + 1], P.rib_h, P.rib_h))
            st['kinds'].append('rib')
        for t, nrm, b in zip(w['top'], w['nor'], w['bottom']):
            st['prims'].append((b + [0, 0, P.rib_h - 0.2], t + [0, 0, P.tip_sink], P.rib_t / 2, P.tooth_d / 2))
            st['kinds'].append('teeth')
            teeth.append(dict(pos=t, normal=nrm, kind='tooth'))
    vol = st['stats'].setdefault('volume_mm3', {})
    vol['walls'] = float(sum(np.linalg.norm(w['bottom'][1:] - w['bottom'][:-1], axis=1).sum() for w in walls) * P.rib_h * P.rib_t)
    vol['walls'] += len(teeth) * math.pi * P.tooth_len / 3 * ((P.rib_t / 2) ** 2 + P.rib_t * P.tooth_d / 4 + (P.tooth_d / 2) ** 2)
    st['stats']['volume_total_cm3'] = round(sum(vol.values()) / 1000, 2)
    st['stats']['n_walls'] = len(walls)
    st['stats']['n_teeth'] = len(teeth)
    st['stats']['n_replaced'] = len(covered)
    st['stats']['n_contacts'] = len(sc) - len(legs) + len(teeth)
    st['assign'] = np.concatenate([np.asarray(st['assign'], int), np.full(len(teeth), -10, int)])
    return sc + teeth, st


def generate(V, F, P=Params, log=print, avoid=None, rib_mask=None, islands=True):
    """Contact points and structure.

    avoid: (m,3) positions that points added for the peel force stay away from.
    rib_mask: with P.ribs, function (pos (n,3), normal (n,3)) -> bool where walls with teeth are allowed.
    islands: run the independent island check (the slowest step); without it call check_islands() on the result.
    Returns (contacts, info, st); contacts also holds the legs of the walls (kind 'rib_leg') and their teeth."""
    avoid = np.zeros((0, 3)) if avoid is None else np.asarray(avoid, float).reshape(-1, 3)
    for attempt in range(3):
        log('contact points ...')
        points, info = find_contacts(V, F, P, log, avoid)
        log('structure ...')
        contacts, st = _build(V, F, points, P, log, rib_mask)
        # a point that was added for the peel force but cannot get a support: place it somewhere else
        lost = [c['pos'] for c, a in zip(contacts, st['assign']) if c['kind'] == 'force' and a in NO_SUPPORT]
        if not lost or attempt == 2:
            break
        log('  %d point(s) for the peel force got no support: placing them elsewhere' % len(lost))
        avoid = np.concatenate([avoid, np.array(lost)])
    # --- load check: the peel force pulls where the newest layer is, and a tip far away from it holds more
    lost_load = np.zeros((0, 3))
    for attempt in range(P.load_rounds if P.load_fix else 0):
        lc = load_check(V, F, contacts, st['assign'], P, np.concatenate([avoid, lost_load]), fix=True, log=log)
        if not lc['new']:
            break
        log('  load check: worst tip at %.1f (%.1f allowed for a part on %d tips), %d point(s) added'
            % (lc['u_max'], lc['limit'], lc['tips'], len(lc['new'])))
        points = points + lc['new']
        contacts, st = _build(V, F, points, P, log, rib_mask)
        lost = [c['pos'] for c, a in zip(contacts, st['assign']) if c['kind'] == 'load' and a in NO_SUPPORT]
        if lost:                                    # no support could be built there: drop them and try elsewhere
            lost_load = np.concatenate([lost_load, np.array(lost)])
            L = np.array(lost)
            points = [c for c in points if c['kind'] != 'load' or np.linalg.norm(L - c['pos'], axis=1).min() > 1e-6]
            contacts, st = _build(V, F, points, P, log, rib_mask)
    info['n_load'] = sum(1 for c in points if c['kind'] == 'load')
    info['n_limb'] = sum(1 for c in points if c['kind'] == 'load' and c.get('why') == 'limb')
    info['n_reach'] = sum(1 for c in points if c['kind'] == 'load' and c.get('why') == 'reach')
    st['points'] = points
    info['islands_checked'] = False
    _finish(V, F, contacts, info, st, P)
    if islands:
        contacts, info, st = check_islands(V, F, contacts, info, st, P, log, rib_mask)
    return contacts, info, st


def _finish(V, F, contacts, info, st, P):
    held = [c for c, a in zip(contacts, st['assign']) if a not in NO_SUPPORT and c['kind'] != 'rib_leg']
    info['force_deficit'] = force_deficit(held, info, P)
    info['load'] = load_check(V, F, contacts, st['assign'], P, fix=False)
    if 'cups' not in info:                          # depends on the model only
        info['cups'], info['closed'] = find_hollows(V, F, P)


def check_islands(V, F, contacts, info, st, P=Params, log=print, rib_mask=None):
    """Independent check of a result of generate(islands=False): anything still printed in mid-air gets a support
    of its own (features smaller than the analysis voxel can slip through the layer analysis)."""
    points = list(st['points'])
    info = dict(info)
    # --- independent check of the result: anything still printed in mid-air gets a support of its own
    #     (features smaller than the analysis voxel can slip through the layer analysis above)
    left = []
    changed = False
    for attempt in range(3):
        SV, SF = prims_to_mesh(st['prims'], st['kinds']) if st['prims'] else (np.zeros((0, 3)), np.zeros((0, 3), np.int32))
        groups, _ = find_islands(np.concatenate([V, SV]), np.concatenate([F, SF + len(V)]), P.check_voxel, P.plate_tol)
        left = [g for g in groups if g['volume'] >= P.island_min and g['height'] >= P.island_min_h - 1e-9]
        if not left or attempt == 2:
            break
        log('  check: %d island(s) left in model + supports, adding supports' % len(left))
        for g in left:
            points.append(dict(pos=g['pos'] - np.array([0, 0, P.check_voxel / 2]), normal=np.array([0, 0, -1.0]), kind='island'))
        info['n_islands'] += len(left)
        contacts, st = _build(V, F, points, P, log, rib_mask)
        st['points'] = points
        changed = True
    info['islands_left'] = [dict(pos=[round(float(x), 2) for x in g['pos']], volume=round(g['volume'], 3),
                                 height=round(g['height'], 2)) for g in left]
    info['islands_checked'] = True
    if changed:
        _finish(V, F, contacts, info, st, P)
    return contacts, info, st


# ----------------------------------------------------------- what can be seen
def visibility(V, F, up, front, reach=40.0, back=None):
    """Function (points (n,3), normals (n,3)) -> how visible the surface is there, 0..1.

    0 on the bottom (faces down and lies within bottom_band mm of the lowest point of the standing model);
    otherwise the share of outward directions that do not run into the model within `reach` mm, times
    back + (1 - back) x the larger of: how much it faces `front`, under_weight x how much it faces down.
    back = Params.back_weight: a surface facing straight back counts this much, so marks go there; the
    underside of a skirt or an arm counts more than the back (under_weight) but less than the front.
    up / front are given in the coordinates of V."""
    up = np.asarray(up, float) / np.linalg.norm(up)
    front = np.asarray(front, float)
    front = front - up * (front @ up)
    front /= np.linalg.norm(front)
    back = Params.back_weight if back is None else back
    col = collision(V, F, 0.5)
    floor = float((np.asarray(V) @ up).min())

    memo = {}                                       # the same contact points are asked about in every round

    def vis(c, n):
        c, n = np.asarray(c, float).reshape(-1, 3), np.asarray(n, float).reshape(-1, 3)
        keys = [(*a, *b) for a, b in zip(np.round(c, 4).tolist(), np.round(n, 4).tolist())]
        todo = [i for i, k in enumerate(keys) if k not in memo]
        bottom = [i for i in todo if n[i] @ up < -0.5 and c[i] @ up - floor <= Params.bottom_band]
        for i in bottom:
            memo[keys[i]] = 0.0
        rest = [i for i in todo if keys[i] not in memo]
        if rest:
            ex = exposure_many(col, c[rest], n[rest], reach=reach)
            for i, e in zip(rest, ex):
                q = n[i]
                face = max(0.0, float(q @ front), Params.under_weight * float(-(q @ up)))
                memo[keys[i]] = float(e) * (back + (1 - back) * face)
        return np.array([memo[k] for k in keys], float)
    return vis


def generate_visible(V, F, P=Params, vis=None, log=print, rounds=6, islands=True):
    """generate() that keeps marks off visible surfaces where that costs no holding.

    vis: function from visibility(), in the coordinates of V. Points added for the peel force or the lever that
    land on a surface with vis > visible_min are placed elsewhere, as long as the result holds as well; walls
    (with P.ribs) are only built where vis <= hidden_max. The island check runs once, on the result
    (islands=False leaves it to the caller: check_islands())."""
    mask = (lambda p, n: vis(p, n) <= P.hidden_max) if vis is not None else None
    avoid = np.zeros((0, 3))
    best = None
    for rnd in range(rounds if vis is not None else 1):
        contacts, info, st = generate(V, F, P, log, avoid=avoid, rib_mask=mask, islands=islands and vis is None)
        if vis is None:
            return contacts, info, st
        bad = _on_visible(contacts, info, st, vis, P)
        score = (info['force_deficit'], round(info['load']['excess'], 1), len(info['load']['limbs']), len(bad))
        if best is None or score < best[0]:         # holding first, looks second
            best = (score, contacts, info, st)
        if not len(bad):
            break
        log('  %d point(s) for the peel force or the lever on visible surfaces: placing them elsewhere' % len(bad))
        avoid = np.concatenate([avoid, bad])
    contacts, info, st = best[1], best[2], best[3]
    if islands:
        contacts, info, st = check_islands(V, F, contacts, info, st, P, log, mask)
        _on_visible(contacts, info, st, vis, P)
    return contacts, info, st


def _on_visible(contacts, info, st, vis, P):
    """Sets info['on_visible']; returns the points added for the peel force or the lever that sit on visible surfaces."""
    touch = [(c, a) for c, a in zip(contacts, st['assign']) if c['kind'] != 'rib_leg' and a not in NO_SUPPORT]
    pos = np.array([c['pos'] for c, _ in touch]).reshape(-1, 3)
    nor = np.array([c['normal'] for c, _ in touch]).reshape(-1, 3)
    v = vis(pos, nor) if len(pos) else np.zeros(0)
    movable = np.array([c['kind'] in ('force', 'load') for c, _ in touch], bool)
    info['on_visible'] = int((v > P.visible_min).sum())
    return pos[movable & (v > P.visible_min)]


def find_islands(V, F, h=0.1, plate_tol=0.3):
    """What in this mesh (model + supports) would be printed in mid-air?

    The mesh is cut into layers. A piece of a layer is held if it touches held material of the layer below
    (the first layer is held by the build plate). Everything else is an island: it starts in mid-air and stays
    unsupported until it grows into held material. This uses none of the logic that places the supports.

    Returns (groups, n_layers). groups: list of dict(pos, volume, height, area0, z0), largest volume first;
    pos is the middle of the lowest layer of the island.
    """
    vox = voxelize(V, F, h, shift=(0.37, 0.41, 0.5))
    nx, ny, nz = vox.shape
    held_prev = None
    loose = []                                       # voxel indices (i, j, k) of unsupported material
    SL = 32
    for z0 in range(0, nz, SL):
        sol = vox.slab(z0, min(nz, z0 + SL)) < 0
        for k in range(sol.shape[2]):
            L = sol[:, :, k]
            zz = z0 + k
            if not L.any():
                held_prev = np.zeros((nx, ny), bool) if held_prev is not None else None
                continue
            zw = (vox.lo[2] + zz) * h - vox.shift[2]
            if zw <= plate_tol:
                held = L.copy()                      # on the build plate
            else:
                if held_prev is None:
                    held_prev = np.zeros((nx, ny), bool)
                xs, ys = np.flatnonzero(L.any(1)), np.flatnonzero(L.any(0))
                x0, x1, y0, y1 = xs[0], xs[-1] + 1, ys[0], ys[-1] + 1
                Lc = L[x0:x1, y0:y1]
                S = _flood(held_prev[x0:x1, y0:y1], Lc)   # spread within the layer
                held = np.zeros((nx, ny), bool)
                held[x0:x1, y0:y1] = S
                U = Lc & ~S
                if U.any():
                    ii, jj = np.nonzero(U)
                    loose.append(np.stack([ii + x0, jj + y0, np.full(len(ii), zz)], 1))
            held_prev = held
    if not loose:
        return [], nz
    P = np.concatenate(loose)
    # group voxels that touch (26 neighbours)
    if sgnative is not None:
        mem, st_ = sgnative.group26(np.ascontiguousarray(P, np.int64).tobytes())
        mem, st_ = np.frombuffer(mem, np.int64), np.append(np.frombuffer(st_, np.int64), len(P))
        order = [mem[a:b] for a, b in zip(st_[:-1], st_[1:])]
    else:
        order = _group26(P)
    groups = []
    for members in order:
        Q = P[members]
        low = Q[Q[:, 2] == Q[:, 2].min()]
        mid = low[np.argmin(((low - low.mean(0)) ** 2).sum(1))]
        groups.append(dict(pos=vox.world(mid), volume=len(Q) * h ** 3,
                           height=float((Q[:, 2].max() - Q[:, 2].min() + 1) * h),
                           area0=len(low) * h * h, z0=float(vox.world(low[0])[2])))
    groups.sort(key=lambda g: -g['volume'])
    return groups, nz


def _group26(P):
    """Voxels P (n,3) that touch (26 neighbours), grouped: member indices per group in depth-first order."""
    index = {tuple(p): i for i, p in enumerate(P.tolist())}
    label = np.zeros(len(P), bool)
    nb = [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1) if (a, b, c) != (0, 0, 0)]
    out = []
    for s in range(len(P)):
        if label[s]:
            continue
        label[s] = True
        stack, members = [s], []
        while stack:
            i = stack.pop()
            members.append(i)
            x, y, z = P[i]
            for a, b, c in nb:
                j = index.get((x + a, y + b, z + c))
                if j is not None and not label[j]:
                    label[j] = True
                    stack.append(j)
        out.append(np.array(members, int))
    return out


def outward(V, F):
    """Faces wound so that the normals point out of the solid (flips all of them if the volume is negative)."""
    T = np.asarray(V)[np.asarray(F)]
    return F if np.einsum('ij,ij->i', T[:, 0], np.cross(T[:, 1], T[:, 2])).sum() >= 0 else np.ascontiguousarray(F[:, ::-1])


def mesh_volume(V, F):
    T = np.asarray(V)[np.asarray(F)]
    return float(abs(np.einsum('ij,ij->i', T[:, 0], np.cross(T[:, 1], T[:, 2])).sum()) / 6000)      # cm3


def contact_rows(V, pos, nor, up=(0, 0, 1), extra=None):
    """One record per contact for the viewer: position, slope of the surface, where it sits on the standing model."""
    up = np.asarray(up, float) / np.linalg.norm(up)
    base = (np.asarray(V) @ up).min()
    out = []
    for i, (p, n) in enumerate(zip(pos, nor)):
        h = float(p @ up - base)
        nd = float(n @ up)
        r = dict(p=[round(float(x), 2) for x in p],
                 slope=round(float(np.degrees(np.arccos(np.clip(-n[2], -1, 1)))), 1),
                 where='rim' if h < 0.5 else ('down' if nd < -0.3 else ('side' if nd <= 0.3 else 'up')))
        if extra:
            r.update(extra(i))
        out.append(r)
    return out


def write_view(prefix, V, F, contacts, info, st, up=(0, 0, 1), other=None, P=Params):
    """Write <prefix>.glb and <prefix>.json for viewer.html.

    other: optional supports from another program to show side by side:
           dict(name, V, F, pos (n,3), nor (n,3), volume_cm3).
    """
    SV, SF = prims_to_mesh(st['prims'], st['kinds'])
    meshes = [('model', V, F), ('ours', SV, SF)]
    if other is not None:
        meshes.append(('other', other['V'], other['F']))
    write_glb(prefix + '.glb', meshes)
    keep = [i for i, c in enumerate(contacts) if c['kind'] != 'rib_leg']       # legs carry walls, they do not touch the model
    contacts = [contacts[i] for i in keep]
    pos = np.array([c['pos'] for c in contacts]).reshape(-1, 3)
    nor = np.array([c['normal'] for c in contacts]).reshape(-1, 3)
    assign = np.asarray(st['assign'])[keep]
    state = {-3: 'unrouted', -5: 'landed', -6: 'left_out', -7: 'left_out', -8: 'left_out'}
    data = dict(model_cm3=round(mesh_volume(V, F), 1), max_layer_area=round(info['max_layer_area']),
                bbox=[np.round(V.min(0), 1).tolist(), np.round(V.max(0), 1).tolist()],
                ours=dict(contacts=contact_rows(V, pos, nor, up, lambda i: dict(
                    kind=contacts[i]['kind'], state=state.get(int(assign[i]), 'ok'))),
                    stats=st['stats'], params={k: v for k, v in vars(P).items() if not k.startswith('_')}))
    if other is not None:
        data['other'] = dict(name=other['name'], volume_cm3=round(other['volume_cm3'], 1),
                             contacts=contact_rows(V, other['pos'], other['nor'], up))
    with open(prefix + '.json', 'w') as f:
        json.dump(data, f, ensure_ascii=False, default=float)


def report(info, st):
    s = st['stats']
    v = s['volume_mm3']
    lines = ['contact points      %d  (islands %d, added for the peel force %d)' % (s['n_contacts'], info['n_islands'], info['n_force']),
             'structure           %d trunks, %d single pillars, %d braces, %d legs, %d props under long branches' % (
                 s['n_trunks'], s['n_pillars'], s['n_braces'], s.get('n_legs', 0), s.get('n_props', 0))
             + (', %d walls with %d teeth (instead of %d single points)' % (s['n_walls'], s['n_teeth'], s['n_replaced']) if s.get('n_walls') else ''),
             'standing on model   %d' % s['n_landed'],
             'left out            %d  (gap too narrow %d, deep in a hole %d, only visible landing spots %d)' % (
                 s['n_left_out'], s['n_left_out_narrow'], s['n_left_out_hole'], s['n_left_out_visible']),
             'without a route     %d' % s['n_unrouted'],
             'support volume      %.1f cm3  (%s)' % (s['volume_total_cm3'], ', '.join('%s %.1f' % (k, x / 1000) for k, x in v.items() if x)),
             'largest layer       %.0f mm2,  points missing for the peel force: %d' % (info['max_layer_area'], info['force_deficit']),
             'load check          worst tip pulled with %.1f x area_per_point%s (%.1f allowed for a part on %d tips), '
             '%d layer(s) over the limit, %d point(s) added%s' % (
                 info['load']['u_max'], ' at %s' % info['load']['at'] if info['load']['at'] else '', info['load']['limit'],
                 info['load'].get('tips', 0), info['load']['layers_over'], info.get('n_load', 0),
                 '' if info['load']['fix'] else ' (report only)'),
             'check of the result %d island(s) left in model + supports' % len(info.get('islands_left', []))]
    if info['load'].get('reach_max', 0) > 0:
        lines.insert(-1, 'slender pieces      reach past the nearest tip up to %.1f x the allowed %.0f x thickness%s, %d point(s) added for it' % (
            info['load']['reach_max'], Params.slender_reach, ' at %s' % info['load']['reach_at'] if info['load']['reach_max'] > 1 else '',
            info.get('n_reach', 0)))
    limbs = info['load'].get('limbs', [])
    lines.insert(-1, 'pieces that stick out  bent up to %.1f x the limit, %d point(s) added for it, %d piece(s) still over the limit' % (
        info['load'].get('limb_max', 0), info.get('n_limb', 0), len(limbs)))
    for g in limbs[:8]:
        lines.insert(-1, '                    WARNING at (%.1f, %.1f, %.1f): %.1f x the limit, layer area %.1f mm2: may bend, support it by hand or turn the model' % (
            *g['at'], g['ratio'], g['area']))
    if s.get('n_tip_touch'):
        lines.insert(-1, 'tips                %d run close along the model and will be harder to remove' % s['n_tip_touch'])
    for g in info.get('cups', [])[:8]:
        lines.append('WARNING suction cup  %d mm2 shut off at (%.1f, %.1f), z %.1f to %.1f: needs a hole at its lowest point (near z %.1f)' % (
            g['area'], *g['at'], g['z0'], g['z1'], g['z0']))
    if info.get('closed'):
        lines.append('WARNING closed cavity  %s mm3, no opening: liquid resin would stay inside; --solid fills it' % ', '.join('%.0f' % v for v in info['closed'][:8]))
    blind = info['load'].get('blind', [])
    if blind:
        at_ = lambda x: lines.insert(next(i for i, q in enumerate(lines) if q.startswith('check of the result')), x)      # noqa: E731
        at_('                    %d part(s) not checked: no tip was found holding them' % len(blind))
        for g in blind[:8]:
            at_('                    from (%.1f, %.1f, %.1f) over %.1f mm of height, layer area up to %.0f mm2' % (*g['at'], g['height'], g['area']))
    if 'on_visible' in info:
        lines.insert(1, 'on visible surfaces %d of them' % info['on_visible'])
    for g in info.get('islands_left', []):
        lines.append('                    at (%.1f, %.1f, %.1f): %.2f mm3, unsupported over %.1f mm of height' % (*g['pos'], g['volume'], g['height']))
    return '\n'.join(lines)


def cli_params(over, front):
    """Params with the --set overrides; with --front walls are on unless set otherwise."""
    P = type('Params', (Params,), dict(over)) if over else Params
    if front is not None and 'ribs' not in over:
        P = type('Params', (P,), dict(ribs=1))
    return P


def _orient_job(job):
    """One orientation candidate of --orient, run in its own process. Without the island check (only the chosen one
    gets it). Returns (W, R, off, (contacts, info, st))."""
    import orient_search
    V, F, up, front, d, lift, over = job
    P = cli_params(over, front)
    vis0 = visibility(V, F, up, front)
    W, R, off = orient_search.place(V, d, lift)
    vis_c = lambda p, n: vis0((np.asarray(p) - off) @ R, np.asarray(n) @ R)      # noqa: E731
    return W, R, off, generate_visible(W, F, P, vis_c, lambda *x: None, islands=False)


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description='Generate resin print supports for an oriented STL (mm, build plate at z = 0).')
    ap.add_argument('model', help='binary STL, already in print orientation')
    ap.add_argument('-o', '--out', default='supports.stl', help='supports only (default: supports.stl)')
    ap.add_argument('--merged', help='also write model + supports into one STL (the supports stay separate sticks that cross '
                                     'each other: a slicer may want to repair this file, prefer --solid)')
    ap.add_argument('--solid', help='also write model + supports as ONE closed shell (re-meshed at 0.06 mm): the file for the slicer')
    ap.add_argument('--lift', type=float, help='move the model so its lowest point is this many mm above the plate '
                                                 '(0 = stand it on the plate; default: leave it where it is)')
    ap.add_argument('--view', metavar='PREFIX', help='write PREFIX.glb and PREFIX.json for viewer.html')
    ap.add_argument('--up', default='0,0,1', help='the "up" direction of the standing model in the coordinates of the input')
    ap.add_argument('--front', help='the direction the standing model faces (in the coordinates of the input). With it, '
                                    'points are kept off visible surfaces and walls are used on hidden ones')
    ap.add_argument('--orient', action='store_true', help='search the print orientation first (needs --front); '
                                                          'the input may then stand in any pose')
    ap.add_argument('--report', help='write the statistics as JSON')
    ap.add_argument('--set', action='append', default=[], metavar='NAME=VALUE', help='override a parameter, e.g. --set self_angle=50')
    ap.add_argument('-q', '--quiet', action='store_true')
    a = ap.parse_args(argv)
    P = Params
    over = {}
    for kv in a.set:
        k, v = kv.split('=', 1)
        if not hasattr(Params, k):
            ap.error('unknown parameter: %s' % k)
        over[k] = type(getattr(Params, k))(v) if not isinstance(getattr(Params, k), tuple) else eval(v)
    if over:
        P = type('Params', (Params,), over)
    log = (lambda *x: None) if a.quiet else print
    V, F = load_stl(a.model)
    F = outward(V, F)
    up = np.array([float(x) for x in a.up.split(',')])
    vis = None
    if a.front:
        if 'ribs' not in over:
            P = type('Params', (P,), dict(ribs=1))
        front = np.array([float(x) for x in a.front.split(',')])
        log('visibility ...')
        vis0 = visibility(V, F, up, front)
        vis = vis0
    elif a.orient:
        ap.error('--orient needs --front')
    if a.orient:
        import orient_search
        cands, _ = orient_search.search(V, F, vis0, top=3, log=log)
        lift = 5.0 if a.lift is None else a.lift
        jobs = [(V, F, up, front, c['d'], lift, over) for c in cands]
        if len(jobs) > 1:                           # the candidates do not depend on each other: one process each
            import multiprocessing
            from concurrent.futures import ProcessPoolExecutor
            with ProcessPoolExecutor(len(jobs), mp_context=multiprocessing.get_context('spawn')) as ex:
                done = list(ex.map(_orient_job, jobs))
        else:
            done = [_orient_job(j) for j in jobs]
        runs = []
        for W, R, off, res in done:                 # the quick score knows nothing of the lever: run the real thing
            vis_c = (lambda R, off: lambda p, n: vis0((np.asarray(p) - off) @ R, np.asarray(n) @ R))(R, off)
            s_ = res[2]['stats']
            runs.append(dict(W=W, R=R, off=off, vis=vis_c, res=res, contacts=s_['n_contacts'], vis_contacts=res[1].get('on_visible', 0),
                             volume=s_['volume_total_cm3'], layer=res[1]['max_layer_area'], load_over=res[1]['load']['excess']))
            print('  candidate lean %.0f deg: %d contacts, %d on visible surfaces, %.1f cm3, largest layer %.0f mm2, load %.1f' % (
                math.degrees(math.acos(np.clip(R[2] @ (up / np.linalg.norm(up)), -1, 1))), s_['n_contacts'],
                res[1].get('on_visible', 0), s_['volume_total_cm3'], res[1]['max_layer_area'], res[1]['load']['u_max']))
        best = runs[int(np.argmin(orient_search.full_rank(runs, orient_search.WEIGHTS, P)))]
        V, R, off, vis = best['W'], best['R'], best['off'], best['vis']
        up = R @ (up / np.linalg.norm(up))
        print('  orientation: lean %.0f deg from standing' % math.degrees(math.acos(np.clip(up[2], -1, 1))))
        if a.merged is None:
            write_stl(a.out.replace('.stl', '') + '-model.stl', V, F)
        contacts, info, st = best['res']
        log('island check ...')
        contacts, info, st = check_islands(V, F, contacts, info, st, P, log, lambda p, n: vis(p, n) <= P.hidden_max)
        _on_visible(contacts, info, st, vis, P)
    else:
        if a.lift is not None:
            V = V - [0, 0, V[:, 2].min() - a.lift]
        contacts, info, st = generate_visible(V, F, P, vis, log)
    SV, SF = prims_to_mesh(st['prims'], st['kinds']) if st['prims'] else (np.zeros((0, 3)), np.zeros((0, 3), np.int32))
    write_stl(a.out, SV, SF)
    if a.merged:
        write_stl(a.merged, np.concatenate([V, SV]), np.concatenate([F, SF + len(V)]))
    if a.solid:
        log('one closed shell ...')
        UV, UF, bad = solid_union(np.concatenate([V, SV]), np.concatenate([F, SF + len(V)]))
        write_stl(a.solid, UV, UF)
        print('one closed shell    %d triangles, %.1f cm3 (model %.1f + supports %.1f)%s' % (
            len(UF), mesh_volume(UV, UF), mesh_volume(V, F), st['stats']['volume_total_cm3'],
            '' if not bad else '; %d edge(s) without exactly two faces: the slicer may ask to repair it' % bad))
    if a.view:
        write_view(a.view, V, F, contacts, info, st, up, P=P)
    if a.report:
        with open(a.report, 'w') as f:
            json.dump(dict(stats=st['stats'], n_islands=info['n_islands'], n_force=info['n_force'],
                           max_layer_area=info['max_layer_area'], force_deficit=info['force_deficit'],
                           cups=info['cups'], closed=info['closed'], limbs=info['load']['limbs'],
                           islands_left=info['islands_left']), f, default=float, indent=1)
    print(report(info, st))
    print('written', a.out + (', ' + a.merged if a.merged else '') + (', ' + a.solid if a.solid else '') + (', %s.glb/.json' % a.view if a.view else ''))
    return 0


if __name__ == '__main__':
    sys.exit(main())
