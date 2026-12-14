#!/usr/bin/env python3
"""Independent check of a finished file (model + supports in one STL): what would be printed in mid-air?

The file is cut into layers. A piece of a layer is held if it touches held material of the layer below
(the first layer is held by the build plate). Everything else is an island: it starts in mid-air and
stays unsupported until it grows into held material. Islands are grouped and listed with their size.

This does not use any of the logic that places the supports, so it also catches mistakes of supportgen.py.

    python check_islands.py merged.stl [--voxel 0.1] [--min-volume 0.1] [--min-height 0.3]
"""
import argparse
import sys

import supportgen as sg


def main(argv=None):
    ap = argparse.ArgumentParser(description='List everything in a model + supports STL that would be printed in mid-air.')
    ap.add_argument('stl')
    ap.add_argument('--voxel', type=float, default=0.1, help='mm (default 0.1)')
    ap.add_argument('--min-volume', type=float, default=sg.Params.island_min, help='mm3 (default %(default)s)')
    ap.add_argument('--min-height', type=float, default=sg.Params.island_min_h,
                    help='mm; an island is listed if it is at least this big and stays unsupported over at least this height '
                         '(default %(default)s; a flat patch that joins the layer above does not count)')
    a = ap.parse_args(argv)
    V, F = sg.load_stl(a.stl)
    groups, _ = sg.find_islands(V, F, a.voxel)
    big = [g for g in groups if g['volume'] >= a.min_volume and g['height'] >= a.min_height - 1e-9]
    rest = [g for g in groups if not (g['volume'] >= a.min_volume and g['height'] >= a.min_height - 1e-9)]
    print('%d island(s); %d smaller or flat ones not listed (total %.3f mm3, largest %.3f mm3)' % (
        len(big), len(rest), sum(g['volume'] for g in rest), max([g['volume'] for g in rest] or [0])))
    for g in big:
        print('  at (%.1f, %.1f, %.1f): %.3f mm3, starts with %.2f mm2, unsupported over %.1f mm of height' % (
            *g['pos'], g['volume'], g['area0'], g['height']))
    return 1 if big else 0


if __name__ == '__main__':
    sys.exit(main())
