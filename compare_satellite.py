"""Compare supportgen with the automatic supports of ELEGOO SatelLite for the same model.

In SatelLite: add supports, then "export model and supports" as one STL.

usage: python compare_satellite.py <satellite_export.stl> [--up x,y,z] [--out supports.stl] [--view PREFIX]

The export holds the model (its biggest shell) and the supports. Every contact
point of SatelLite is a separate ball of 0.5 mm diameter (1984 triangles), so
counting those balls gives the number of contacts.
"""
import argparse
import sys

import numpy as np

import supportgen as sg

BALL_TRIS = 1984


def near(Q, Pts, chunk=4000):
    out = np.empty(len(Q))
    for i in range(0, len(Q), chunk):
        out[i:i + chunk] = np.sqrt(((Q[i:i + chunk, None, :] - Pts[None]) ** 2).sum(2)).min(1)
    return out


def read_export(path):
    """-> model V, F; supports V, F; contact positions; support volume (cm3)."""
    u, F = sg.load_stl(path)
    sh = sg.shell_labels(F, len(u))
    ids, cnt = np.unique(sh, return_counts=True)
    mid = ids[np.argmax(cnt)]

    def sub(mask):
        vi, inv = np.unique(F[mask], return_inverse=True)
        return u[vi], inv.reshape(-1, 3).astype(np.int32)

    V, T = sub(sh == mid)
    T = sg.outward(V, T)                    # the surface normals below rely on the winding
    SV, ST = sub(sh != mid)
    balls = set(ids[cnt == BALL_TRIS].tolist())
    order = np.argsort(sh, kind='stable')
    shs = sh[order]
    s0 = np.r_[0, np.flatnonzero(np.diff(shs)) + 1]
    e0 = np.r_[s0[1:], len(shs)]
    pos = np.array([u[np.unique(F[order[s:e]])].mean(0) for s, e in zip(s0, e0) if shs[s] in balls]).reshape(-1, 3)
    return V, T, SV, ST, pos, sg.mesh_volume(SV, ST)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('stl')
    ap.add_argument('--up', default='0,0,1', help='the standing "up" direction in print coordinates')
    ap.add_argument('--out', help='write our supports as STL')
    ap.add_argument('--view', metavar='PREFIX', help='write PREFIX.glb and PREFIX.json for viewer.html')
    a = ap.parse_args()
    up = np.array([float(x) for x in a.up.split(',')])
    up /= np.linalg.norm(up)
    P = sg.Params
    V, T, SV, ST, sat, sat_vol = read_export(a.stl)
    print('model %.1f cm3 | SatelLite: %d contacts, supports %.1f cm3' % (sg.mesh_volume(V, T), len(sat), sat_vol))

    contacts, info, st = sg.generate(V, T, log=lambda *x: None)
    pos = np.array([c['pos'] for c in contacts]).reshape(-1, 3)
    nor = np.array([c['normal'] for c in contacts]).reshape(-1, 3)
    print(sg.report(info, st))

    # surface normal at every SatelLite contact: the nearest model triangle
    Tv = V[T]
    n = np.cross(Tv[:, 1] - Tv[:, 0], Tv[:, 2] - Tv[:, 0])
    A = np.linalg.norm(n, axis=1) / 2
    n /= np.maximum(2 * A, 1e-30)[:, None]
    cen = Tv.mean(1)
    fang = np.degrees(np.arccos(np.clip(-n[:, 2], -1, 1)))
    sat_n = np.array([n[np.argmin(((cen - p) ** 2).sum(1))] for p in sat]).reshape(-1, 3)

    bins = [0, 15, 30, 45, 181]
    print('\ncontacts by slope of the surface (deg from horizontal): 0-15 / 15-30 / 30-45 / 45+')
    for name, N_ in (('ours', nor), ('SatelLite', sat_n)):
        ang = np.degrees(np.arccos(np.clip(-N_[:, 2], -1, 1)))
        print('  %-9s %s' % (name, np.histogram(ang, bins=bins)[0].tolist()))
    print('distance from a point on a downward surface to the nearest contact (mm): median / 90% / 99%')
    rng = np.random.default_rng(0)
    for lo, hi in ((0, 15), (15, 30), (30, 45)):
        m = np.flatnonzero((fang >= lo) & (fang < hi))
        if not len(m):
            continue
        pick = rng.choice(m, size=min(20000, len(m)), replace=False, p=A[m] / A[m].sum())
        for name, Pts in (('ours', pos), ('SatelLite', sat)):
            if len(Pts):
                d = near(cen[pick], Pts)
                print('  slope %2d-%2d %-9s %.2f / %.2f / %.2f' % (lo, hi, name, np.median(d), np.quantile(d, .9), np.quantile(d, .99)))
    print('where the contacts sit on the standing model: bottom rim / facing down / sideways / up')
    for name, rows in (('ours', sg.contact_rows(V, pos, nor, up)), ('SatelLite', sg.contact_rows(V, sat, sat_n, up))):
        w = [r['where'] for r in rows]
        print('  %-9s %d / %d / %d / %d' % (name, w.count('rim'), w.count('down'), w.count('side'), w.count('up')))
    print('total contact area: ours %.1f mm2, SatelLite %.1f mm2' % (
        st['stats']['n_contacts'] * np.pi * (P.tip_d / 2) ** 2, len(sat) * np.pi * 0.245 ** 2))
    if a.out:
        OV, OF = sg.prims_to_mesh(st['prims'], st['kinds'])
        sg.write_stl(a.out, OV, OF)
        print('written', a.out)
    if a.view:
        sg.write_view(a.view, V, T, contacts, info, st, up,
                      other=dict(name='SatelLite', V=SV, F=ST, pos=sat, nor=sat_n, volume_cm3=sat_vol))
        print('written %s.glb / .json' % a.view)


if __name__ == '__main__':
    sys.exit(main())
