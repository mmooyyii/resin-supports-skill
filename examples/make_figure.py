"""Build a slender made-up figure and save it, leaning back, as figure.stl.

A tall thin walker with a wide-brimmed hat, a cloak and a staff, put together from sticks and
shells with rounded joints. It is not modelled after any existing character; it only collects the
things that are hard to support: a wide brim, an outstretched arm, a cloak that is open underneath,
thin legs in a stride and a long thin staff.

usage: python examples/make_figure.py [out.stl]      (run from the repository root, no download needed)
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import supportgen as sg                      # noqa: E402
from prepare_model import orient             # noqa: E402
from solids import Solid                     # noqa: E402

LEAN = 25.0        # degrees backwards
LIFT = 4.0         # mm above the plate


def figure():
    s = Solid((-34, -26, -1), (42, 34, 136), h=0.3)
    cap, sph = s.capsule, s.sphere

    # base: a low round plinth
    s.add(s.cyl_z((2, 3), 24, 0, 2.2)).blend(s.cyl_z((2, 3), 20, 2.2, 4.0), 1.5)

    # legs in a stride: hip -> knee -> ankle -> toe
    for hip, knee, ankle, toe in (((-3.2, 0.5, 64), (-5.5, -5.0, 37), (-7.0, -3.0, 7.5), (-8.0, -10.5, 5.6)),
                                  ((3.2, 0.5, 64), (6.5, 6.0, 38), (9.5, 12.0, 8.0), (10.5, 5.0, 5.6))):
        s.blend(cap(hip, knee, 3.3, 2.5), 1.5)
        s.blend(cap(knee, ankle, 2.5, 1.8), 1.2)
        s.blend(cap(ankle, toe, 2.0, 1.7), 1.2)

    # body: hips, narrow waist, chest, shoulders
    s.blend(cap((-3.0, 0.5, 64), (3.0, 0.5, 64), 3.6), 2.0)
    s.blend(cap((0, 0.5, 65), (0, 0.0, 77), 4.3, 3.6), 2.0)
    s.blend(cap((0, 0.0, 77), (0, -0.8, 90), 3.9, 5.6), 2.0)
    s.blend(cap((-8.5, -0.5, 92), (8.5, -0.5, 92), 2.9), 2.0)

    # neck and head
    s.blend(cap((0, -0.8, 93), (0, -1.6, 101), 2.1), 1.2)
    s.blend(cap((0, -2.2, 104.5), (0, -2.4, 108.5), 5.0, 4.6), 1.5)

    # hat: a wide brim, slightly dished, and a tall bent crown
    r = np.sqrt(s.X ** 2 + (s.Y + 2.0) ** 2)
    brim = np.maximum(np.abs(s.Z - (110.5 + 0.004 * r * r)) - 0.75, r - 17.0).astype(np.float32)
    s.blend(brim, 1.0)
    s.blend(cap((0, -2.0, 111), (1.0, 0.5, 121), 5.0, 2.6), 1.5)
    s.blend(cap((1.0, 0.5, 121), (4.5, 5.0, 129), 2.6, 0.9), 1.2)

    # left arm holds the staff; right arm stretched out to the side
    s.blend(cap((-8.5, -0.5, 92), (-15.5, -4.0, 82), 2.3, 1.9), 1.2)
    s.blend(cap((-15.5, -4.0, 82), (-21.0, -9.0, 88), 1.9, 1.6), 1.0)
    s.blend(cap((8.5, -0.5, 92), (20.0, 0.5, 89.5), 2.3, 1.9), 1.2)
    s.blend(cap((20.0, 0.5, 89.5), (32.5, -1.5, 90.5), 1.9, 1.5), 1.0)
    s.blend(sph((34.0, -1.8, 90.6), 2.1), 0.8)

    # staff with a crescent on top
    s.blend(cap((-21.5, -9.5, 4.5), (-21.5, -9.5, 121), 1.25), 0.8)
    s.blend(sph((-21.0, -9.0, 88), 2.3), 0.8)
    ring = np.maximum(s.torus_y((-21.5, -9.5, 127.0), 5.2, 1.15), -(s.Z - 124.0) - 3.0 + 0.6 * (s.X + 21.5)).astype(np.float32)
    s.blend(ring, 0.8)

    # cloak: a thin shell hanging from the shoulders, swept back and open underneath
    yc = 2.0 + (92.0 - s.Z) * 0.16                       # the lower, the further back
    rr = np.sqrt((s.X * 0.82) ** 2 + (s.Y - yc) ** 2)
    cone = rr - (6.0 + (92.0 - s.Z) * 0.34)
    cloak = np.maximum(np.abs(cone) - 0.8, np.maximum(s.Z - 93.0, 22.0 + 0.25 * s.X - s.Z))
    cloak = np.maximum(cloak, -(s.Y - yc + 1.5 + 0.02 * (92.0 - s.Z)))      # keep the back half only
    s.blend(cloak.astype(np.float32), 1.0)
    return s.mesh()


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'figure.stl')
    V, F = figure()
    V, F, _, _ = sg.largest_shell(V, F)
    F = sg.outward(V, F)
    V, up = orient(V, lean=LEAN, lift=LIFT)
    sg.write_stl(out, V, F, b'supportgen example figure')
    print('written %s  (%d triangles, %.1f cm3, %.0f mm tall)' % (out, len(F), sg.mesh_volume(V, F), V[:, 2].max()))
    print('standing "up" in print coordinates (for --up): %.4f,%.4f,%.4f' % tuple(up))


if __name__ == '__main__':
    main()
