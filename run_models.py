"""Run supportgen on several oriented STL files and print one summary line per model.

usage: python run_models.py name=path[:lift] ...    (lift in mm, default 3; 0 = leave on the plate)
"""
import sys
import time

import numpy as np

import supportgen as sg


def main():
    quiet = lambda *x: None
    P = sg.Params
    print('model | tris | vol cm3 | height | max layer mm2 | still missing | contacts (islands, added for peel force) | by slope <15/15-30/30-45/45+ | density-based estimate | on model / left out / unrouted | trunks/pillars | supports cm3 (% of model) | min clearance | sec')
    for arg in sys.argv[1:]:
        name, rest = arg.split('=', 1)
        path, lift = (rest.rsplit(':', 1) + ['3'])[:2] if ':' in rest else (rest, '3')
        lift = float(lift)
        t0 = time.time()
        V, F = sg.load_stl(path)
        V, F, _, _ = sg.largest_shell(V, F)                # keep the model only
        V = V - [0, 0, V[:, 2].min() - lift]
        Tv = V[F]
        vol = abs(np.einsum('ij,ij->i', Tv[:, 0], np.cross(Tv[:, 1], Tv[:, 2])).sum()) / 6000
        n = np.cross(Tv[:, 1] - Tv[:, 0], Tv[:, 2] - Tv[:, 0])
        A = np.linalg.norm(n, axis=1) / 2
        ang = np.degrees(np.arccos(np.clip(-n[:, 2] / np.maximum(2 * A, 1e-30), -1, 1)))
        if lift == 0:                                      # faces lying on the plate need nothing
            A = np.where(Tv[:, :, 2].max(1) < 0.05, 0, A)
        est = A[ang < 30].sum() / 10.4 + A[(ang >= 30) & (ang < 45)].sum() / 14.5
        contacts, info, st = sg.generate(V, F, log=quiet)
        s = st['stats']
        nor = np.array([c['normal'] for c in contacts]).reshape(-1, 3)
        ca = np.degrees(np.arccos(np.clip(-nor[:, 2], -1, 1)))
        hist = np.histogram(ca, bins=[0, 15, 30, 45, 181])[0].tolist()
        col = sg.Collision(V, F, P.coarse)
        worst, worst_kind = 9.0, '-'
        for (p0, p1, r0, r1), k in zip(st['prims'], st['kinds']):
            if k in ('tips', 'pads', 'raft', 'landed'):
                continue
            L = np.linalg.norm(p1 - p0)
            t = np.linspace(0, 1, 60)
            t = t[(1 - t) * L >= 1.5] if L > 2 else t[:1]
            d = col.sdf(p0 + (p1 - p0) * t[:, None])
            d = np.where(d >= 3.9, 99.0, d)                  # the field is only exact within 4 mm of the model
            w_ = float((d - (r0 + (r1 - r0) * t)).min())
            if w_ < worst:
                worst, worst_kind = w_, k
        print('%s | %d | %.1f | %.0f | %.0f | %d | %d (%d, %d) | %s | %.0f | %d / %d / %d | %d/%d | %.1f (%.0f%%) | %.2f %s | %.0f' % (
            name, len(F), vol, V[:, 2].max(), info['max_layer_area'], info['force_deficit'], s['n_contacts'], info['n_islands'], info['n_force'], '/'.join(map(str, hist)), est, s['n_landed'], s['n_left_out'], s['n_unrouted'],
            s['n_trunks'], s['n_pillars'], s['volume_total_cm3'], 100 * s['volume_total_cm3'] / vol, worst, worst_kind, time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
