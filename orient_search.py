#!/usr/bin/env python3
"""Search the print orientation: which direction of the model should point up?

Only the up direction matters for supports (two degrees of freedom: a point on a sphere); turning about the
vertical axis only moves the model on the plate. The cost is not smooth (a small turn can make a whole face
need supports or not), so this does not use gradients:

  1. coarse: 1500 directions spread evenly over the sphere, each scored with quick estimates on a coarse
     copy of the model (seconds for all of them):
        support   area of faces that need supports (facing down, flatter than self_angle)
        visible   the same, weighted by how visible each face is (vis_weight, 0..1 per face)
        volume    projected area of those faces x their height above the plate (how much support is below)
        islands   lowest points that start in mid-air (local minima of the height)
        layer     largest layer area (peel force)
        height    model height (print time)
     each estimate is divided by its median over all directions, then summed with the weights below;
  2. local: from the best few directions that differ by more than 15 deg, step 4, 2, 1 deg around them and
     move whenever the score gets better;
  3. full: run supportgen on the best ones and compare the real result.

python orient_search.py model.stl --up x,y,z --front x,y,z [--lift 5] [--top 3] [--out best.stl] [--w visible=3,...]
  --up     the up direction of the model as it stands
  --front  the direction the model faces (towards whoever looks at it)
  how visible a face is (0..1): 0 if it faces down when the model stands (the bottom of a base); otherwise the
  share of outward directions that do not run into the model, times 0.4 + 0.6 x how much it faces the front.
  The full run in step 3 ranks the results by the same weights, using contacts touching visible faces,
  all contacts, support volume and the load check.
"""
import argparse
import math
import sys
import time

import numpy as np

import supportgen as sg

WEIGHTS = dict(visible=3.0, support=1.0, volume=1.0, islands=0.5, layer=0.5, height=0.3)


def fib_sphere(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    th = math.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]


def rot_to_z(d):
    """Rotation that turns direction d into +z."""
    d = np.asarray(d, float) / np.linalg.norm(d)
    ax = np.cross(d, [0, 0, 1.0])
    s = np.linalg.norm(ax)
    if s < 1e-9:
        return np.eye(3) if d[2] > 0 else np.diag([1.0, -1.0, -1.0])
    ax /= s
    ang = math.atan2(s, d[2])
    K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
    return np.eye(3) + math.sin(ang) * K + (1 - math.cos(ang)) * K @ K


def flat_on_plate(W):
    """Turn about z so that the longest extent runs along x (fits the plate best)."""
    xy = W[:, :2] - W[:, :2].mean(0)
    _, ev = np.linalg.eigh(np.cov(xy[::max(1, len(xy) // 20000)].T))
    a = math.atan2(ev[1, -1], ev[0, -1])
    c, s = math.cos(-a), math.sin(-a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


class Coarse:
    """A coarse copy of the model and solid sample points: everything the quick estimates need."""

    def __init__(self, V, F, h=0.6, inner=1.0):
        vox = sg.Vox(V, F, h)
        pts, tris, quads = vox.g.convertToPolygons(0.0, 0.0)
        pts = np.asarray(pts, float) - vox.shift
        T = np.concatenate([np.asarray(tris, int).reshape(-1, 3),
                            np.asarray(quads, int)[:, [0, 1, 2]], np.asarray(quads, int)[:, [0, 2, 3]]])
        T = sg.outward(pts, T)
        self.V, self.F = pts, T
        A = pts[T]
        cr = np.cross(A[:, 1] - A[:, 0], A[:, 2] - A[:, 0])
        self.area = np.linalg.norm(cr, axis=1) / 2
        self.nor = cr / np.maximum(2 * self.area[:, None], 1e-12)
        self.cen = A.mean(1)
        e = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
        self.edges = np.unique(np.sort(e, 1), axis=0)
        vi = sg.Vox(V, F, inner)
        sol = vi.slab(0, vi.shape[2]) < 0
        self.inner = vi.world(np.argwhere(sol).T.T) if sol.any() else np.zeros((0, 3))
        self.inner_h = inner

    def scores(self, D, vis, P=sg.Params):
        """Quick estimates for every direction in D (n,3). vis: weight per coarse face (0..1)."""
        cosmax = math.cos(math.radians(P.self_angle))
        out = {k: np.zeros(len(D)) for k in WEIGHTS}
        hv_all = self.V @ D.T                                   # (nv, nd)
        for j, d in enumerate(D):
            hv = hv_all[:, j]
            base = hv.min()
            nd = self.nor @ d
            hf = self.cen @ d - base
            need = nd < -cosmax
            a = self.area[need]
            out['support'][j] = a.sum()
            out['visible'][j] = (a * vis[need]).sum()
            out['volume'][j] = (a * -nd[need] * hf[need]).sum()
            lo = np.minimum(hv[self.edges[:, 0]], hv[self.edges[:, 1]])
            nb = np.full(len(hv), np.inf)
            np.minimum.at(nb, self.edges[:, 0], hv[self.edges[:, 1]])
            np.minimum.at(nb, self.edges[:, 1], hv[self.edges[:, 0]])
            out['islands'][j] = int((nb > hv + 1e-6).sum())
            hp = self.inner @ d
            if len(hp):
                cnt = np.bincount(((hp - hp.min()) / self.inner_h).astype(int))
                out['layer'][j] = cnt.max() * self.inner_h ** 2
            out['height'][j] = hv.max() - base
        return out


def fits_plate(Vc, d, P=sg.Params, lift=5.0):
    """Does the model, with d up, lifted by `lift` and turned to its best footprint, fit the build volume?"""
    W = Vc @ rot_to_z(d).T
    if W[:, 2].max() - W[:, 2].min() + lift > P.plate_z:
        return False
    W = W @ flat_on_plate(W).T
    ext = np.sort(W[:, :2].max(0) - W[:, :2].min(0)) + 10.0      # room for the pads around the model
    return bool(ext[1] <= max(P.plate_x, P.plate_y) and ext[0] <= min(P.plate_x, P.plate_y))


def combine(sc, med, w):
    return sum(w[k] * sc[k] / max(med[k], 1e-9) for k in w)


def search(V, F, vis_fn=None, w=WEIGHTS, n_dirs=1500, top=3, P=sg.Params, log=print, coarse_h=None):
    """Returns (candidates, coarse): candidates = list of dict(d, score, est) best first, after the local steps."""
    t0 = time.time()
    if coarse_h is None:                            # about 60000 coarse faces, whatever the size of the model
        T = V[F]
        area = np.linalg.norm(np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1).sum() / 2
        coarse_h = max(0.6, math.sqrt(area / 60000))
    C = Coarse(V, F, coarse_h)
    vis = np.ones(len(C.F)) if vis_fn is None else np.clip(np.asarray(vis_fn(C.cen, C.nor), float), 0, 1)
    D = fib_sphere(n_dirs)
    sc = C.scores(D, vis, P)
    med = {k: np.median(v[v > 0]) if (v > 0).any() else 1.0 for k, v in sc.items()}
    cost = combine(sc, med, w)
    fits = np.array([fits_plate(C.V, d, P) for d in D])
    cost = np.where(fits, cost, np.inf)             # does not fit the printer
    if not fits.any():
        raise ValueError('the model does not fit the build volume in any orientation')
    lay_cap = P.layer_cap * sc['layer'][fits].min()  # much larger layers than needed: high peel force on every layer
    cost = np.where(sc['layer'] <= lay_cap, cost, np.inf)
    log('  coarse: %d directions scored in %.1fs (%d faces)' % (len(D), time.time() - t0, len(C.F)))
    order = np.argsort(cost)
    starts = []
    for i in order:
        if all(D[i] @ D[j] < math.cos(math.radians(15)) for j in starts):
            starts.append(i)
        if len(starts) >= max(top * 2, 5):
            break
    cands = []
    for i in starts:
        d, c = D[i].copy(), cost[i]
        for step in (4.0, 2.0, 1.0):
            moved = True
            while moved:
                moved = False
                e1 = np.cross(d, [0, 0, 1.0] if abs(d[2]) < 0.9 else [1.0, 0, 0])
                e1 /= np.linalg.norm(e1)
                e2 = np.cross(d, e1)
                a = math.radians(step)
                tries = np.array([math.cos(a) * d + math.sin(a) * (math.cos(t) * e1 + math.sin(t) * e2)
                                  for t in np.linspace(0, 2 * math.pi, 8, endpoint=False)])
                ts = C.scores(tries, vis, P)
                tc = combine(ts, med, w)
                tc = np.where([fits_plate(C.V, t_, P) for t_ in tries], tc, np.inf)
                tc = np.where(ts['layer'] <= lay_cap, tc, np.inf)
                k = int(np.argmin(tc))
                if tc[k] < c - 1e-6:
                    d, c, moved = tries[k] / np.linalg.norm(tries[k]), tc[k], True
        est = C.scores(d[None], vis, P)
        cands.append(dict(d=d, score=float(c), est={k: float(v[0]) for k, v in est.items()}))
    cands.sort(key=lambda x: x['score'])
    uniq = []
    for c in cands:
        if all(c['d'] @ u['d'] < math.cos(math.radians(8)) for u in uniq):
            uniq.append(c)
    log('  local steps done in %.1fs' % (time.time() - t0))
    return uniq[:top], C


def place(V, d, lift):
    """Model turned so that d points up, longest extent along x, lowest point at `lift`.
    Returns (W, R, off) with W = V @ R.T + off; a point p of W is p - off @ R in the model's frame."""
    R = rot_to_z(d)
    W = V @ R.T
    R2 = flat_on_plate(W)
    W = W @ R2.T
    off = np.array([0, 0, lift - W[:, 2].min()])
    return W + off, R2 @ R, off


visibility = sg.visibility


def full_rank(rows, w, P=sg.Params):
    """rows: list of dict(vis_contacts, contacts, volume, layer, load_over). Returns a score per row (lower is better).
    Each measure is divided by its median over the rows; load_over (how far the worst tip is over load_limit)
    is divided by load_limit, so a tip pulled twice as hard as allowed costs as much as twice the median support."""
    keys = dict(visible='vis_contacts', support='contacts', volume='volume', layer='layer')
    out = np.zeros(len(rows))
    for wk, rk in keys.items():
        v = np.array([r[rk] for r in rows], float)
        out += w.get(wk, 0) * v / max(np.median(v), 1e-9)
    return out + np.array([r['load_over'] for r in rows]) / P.load_limit * 2.0


def main(argv=None):
    ap = argparse.ArgumentParser(description='Search the print orientation for supportgen.')
    ap.add_argument('stl')
    ap.add_argument('--up', required=True, help='up direction of the standing model')
    ap.add_argument('--front', required=True, help='direction the standing model faces')
    ap.add_argument('--lift', type=float, default=5.0)
    ap.add_argument('--top', type=int, default=3, help='how many orientations get the full supportgen run')
    ap.add_argument('--out', help='write the best orientation (lifted) as STL')
    ap.add_argument('--w', default='', help='weights, e.g. visible=3,support=1 (default %s)' % WEIGHTS)
    a = ap.parse_args(argv)
    w = dict(WEIGHTS)
    for kv in filter(None, a.w.split(',')):
        k, v = kv.split('=')
        w[k] = float(v)
    V, F = sg.load_stl(a.stl)
    F = sg.outward(V, F)
    vec = lambda t: np.array([float(x) for x in t.split(',')]) / np.linalg.norm([float(x) for x in t.split(',')])
    up, front = vec(a.up), vec(a.front)
    front = front - up * (front @ up)
    front /= np.linalg.norm(front)
    vis_fn = sg.visibility(V, F, up, front)
    cands, C = search(V, F, vis_fn, w, top=a.top)
    cands.append(dict(d=up, score=float('nan'), est={}))        # standing straight up, for comparison
    rows = []
    for c in cands:
        W, R, off = place(V, c['d'], a.lift)
        contacts, info, st = sg.generate(W, F, log=lambda *x: None)
        s = st['stats']
        touch = [x for x, g in zip(contacts, st['assign']) if x['kind'] != 'rib_leg' and g not in sg.NO_SUPPORT]
        P0 = (np.array([x['pos'] for x in touch]).reshape(-1, 3) - off) @ R  # back to the model's own frame
        N0 = np.array([x['normal'] for x in touch]).reshape(-1, 3) @ R
        vc = float(vis_fn(P0, N0).sum()) if len(P0) else 0.0
        rows.append(dict(c=c, W=W, contacts=s['n_contacts'], vis_contacts=vc, volume=s['volume_total_cm3'], layer=info['max_layer_area'],
                         load=info['load']['u_max'], load_over=max(0.0, info['load']['u_max'] - sg.Params.load_limit),
                         left=s['n_left_out'], lean=math.degrees(math.acos(np.clip(up @ c['d'], -1, 1)))))
    fr = full_rank(rows, w)
    print('rank  lean   up direction            | contacts (on visible faces) | supports | load | left out | height, footprint')
    for k in np.argsort(fr):
        r = rows[k]
        W = r['W']
        print('%4d  %4.0f   %-22s | %4d (%5.1f) | %5.1f cm3 | %4.1f | %d | %.0f mm, %.0f x %.0f mm%s' % (
            list(np.argsort(fr)).index(k) + 1, r['lean'], np.round(r['c']['d'], 3), r['contacts'], r['vis_contacts'],
            r['volume'], r['load'], r['left'], W[:, 2].max(), *(W[:, :2].max(0) - W[:, :2].min(0)),
            '   (standing straight up)' if np.isnan(r['c']['score']) else ''))
    if a.out and rows:
        best = rows[int(np.argmin(fr))]
        sg.write_stl(a.out, best['W'], F)
        print('written', a.out, '(lean %.0f deg)' % best['lean'])
    return 0


if __name__ == '__main__':
    sys.exit(main())
