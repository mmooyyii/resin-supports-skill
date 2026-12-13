"""Try several print orientations of one model and report supports for each.

usage: python orient_sweep.py <satellite_export_or_model.stl> --up x,y,z [--lift 3]

The model is first stood upright (so `up` becomes +z); every candidate is a turn
about the vertical axis (yaw) followed by a lean (tilt) about the y axis.
"""
import argparse
import math

import numpy as np

import supportgen as sg


def rot_y(deg):
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def rot_z(deg):
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('stl')
    ap.add_argument('--up', default='0,0,1')
    ap.add_argument('--lift', type=float, default=3.0)
    ap.add_argument('--tilts', default='10,20,30,40,50')
    ap.add_argument('--yaws', default='-60,-30,0,30,60')
    a = ap.parse_args()
    up = np.array([float(x) for x in a.up.split(',')])
    up /= np.linalg.norm(up)
    u, F = sg.load_stl(a.stl)
    V, T, _, _ = sg.largest_shell(u, F)
    # stand the model upright: rotate `up` onto +z (rotation about the axis up x z)
    ax = np.cross(up, [0, 0, 1.0])
    s = np.linalg.norm(ax)
    if s > 1e-9:
        ax /= s
        ang = math.atan2(s, up[2])
        K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
        R0 = np.eye(3) + math.sin(ang) * K + (1 - math.cos(ang)) * K @ K
    else:
        R0 = np.eye(3)
    S = V @ R0.T
    quiet = lambda *x: None
    print('yaw tilt | contacts side/up unrouted | supports cm3 | height mm | footprint mm | max layer mm2')
    for yaw in [float(x) for x in a.yaws.split(',')]:
        for tilt in [float(x) for x in a.tilts.split(',')]:
            R = rot_y(tilt) @ rot_z(yaw)
            W = S @ R.T
            W = W - [0, 0, W[:, 2].min() - a.lift]
            contacts, info, st = sg.generate(W, T, log=quiet)
            nor = np.array([c['normal'] for c in contacts])
            pos = np.array([c['pos'] for c in contacts])
            upv = R @ np.array([0, 0, 1.0])
            hgt = pos @ upv - (W @ upv).min()
            nd = nor @ upv
            side = int(((hgt >= 0.5) & (nd >= -0.3)).sum())
            ends = np.array([p for pr in st['prims'] for p in pr[:2]])
            allp = np.concatenate([W[:, :2], ends[:, :2]])
            ext = allp.max(0) - allp.min(0)
            s_ = st['stats']
            print('%4.0f %4.0f | %4d %3d %2d | %5.1f | %5.1f | %5.1f x %5.1f | %4.0f' % (
                yaw, tilt, s_['n_contacts'], side, s_['n_unrouted'], s_['volume_total_cm3'], W[:, 2].max(), ext[0], ext[1], info['max_layer_area']), flush=True)


if __name__ == '__main__':
    main()
