"""Synthetic test models with known answers for supportgen.

run: python test_supportgen.py [name-filter]

Every model is built from simple shapes (boxes, cylinders, spheres) by adding and
subtracting them on a 0.2 mm grid, so the right answer is known in advance.
"""
import math
import sys
import time

import numpy as np

import supportgen as sg
from solids import Solid

P = sg.Params


# ------------------------------------------------------------------ checks
def islands_independent(V, F, h=0.25):
    """Lowest point of every region that starts in mid-air (a separate, simple implementation)."""
    vox = sg.Vox(V, F, h, shift=(0.37, 0.41, 0.5))
    sol = vox.slab(0, vox.shape[2]) < 0
    out = []
    for k in range(sol.shape[2]):
        L = sol[:, :, k]
        if not L.any() or (vox.lo[2] + k) * h - vox.shift[2] <= P.plate_tol:
            continue
        cur = L & sol[:, :, k - 1] if k else np.zeros_like(L)
        while True:
            nb = sg._dilate(cur) & L
            if (nb == cur).all():
                break
            cur = nb
        rest = L & ~cur
        while rest.any():
            blob = np.zeros_like(rest)
            p = np.argwhere(rest)[0]
            blob[p[0], p[1]] = True
            while True:
                nb = sg._dilate(blob) & rest
                if (nb == blob).all():
                    break
                blob = nb
            q = np.argwhere(blob)
            c = q[np.argmin(((q - q.mean(0)) ** 2).sum(1))]          # a voxel of the blob, not its (possibly empty) centre
            out.append((vox.world((c[0], c[1], k)), [vox.world((a[0], a[1], k)) for a in q[::7]]))
            rest &= ~blob
    return out


class Result:
    def __init__(self, V, F, lift, P=sg.Params):
        self.V = V - [0, 0, V[:, 2].min() - lift]
        self.F = F
        self.contacts, self.info, self.st = sg.generate(self.V, self.F, P, log=lambda *a: None)
        self.s = self.st['stats']
        touch = [c for c in self.contacts if c['kind'] != 'rib_leg']     # legs carry walls, they do not touch the model
        self.pos = np.array([c['pos'] for c in touch]).reshape(-1, 3)
        self.kind = np.array([c['kind'] for c in touch])
        self.n = len(self.pos)

    def common(self):
        """Things that must hold for every model. Returns a list of problems."""
        bad = []
        col = sg.Collision(self.V, self.F, P.coarse)
        if self.info['force_deficit'] > 0:
            bad.append('peel force: %d points missing' % self.info['force_deficit'])
        if self.s['n_unrouted']:
            bad.append('%d contacts without a route' % self.s['n_unrouted'])
        if self.n and np.abs(col.sdf(self.pos)).max() > 0.5:
            bad.append('a contact is %.2f mm away from the surface' % np.abs(col.sdf(self.pos)).max())
        for (p0, p1, r0, r1), k in zip(self.st['prims'], self.st['kinds']):
            if min(p0[2], p1[2]) < -1e-6:
                bad.append('%s goes below the plate' % k)
                break
        worst = 9.0
        for (p0, p1, r0, r1), k in zip(self.st['prims'], self.st['kinds']):
            if k in ('tips', 'pads', 'raft', 'landed'):
                continue
            L = np.linalg.norm(p1 - p0)
            t = np.linspace(0, 1, 60)
            t = t[(1 - t) * L >= 1.5] if L > 2 else t[:1]
            d = col.sdf(p0 + (p1 - p0) * t[:, None])
            worst = min(worst, float((np.where(d >= 3.9, 99.0, d) - (r0 + (r1 - r0) * t)).min()))
        if worst < 0.2:
            bad.append('structure comes within %.2f mm of the model' % worst)
        flat = [math.degrees(math.asin(abs(p1[2] - p0[2]) / np.linalg.norm(p1 - p0))) for (p0, p1, r0, r1), k
                in zip(self.st['prims'], self.st['kinds']) if k in ('branches', 'braces') and np.linalg.norm(p1 - p0) > 1.0]
        if flat and min(flat) < 44.0:
            bad.append('a branch or brace is only %.0f deg from horizontal' % min(flat))
        isl = islands_independent(self.V, self.F)
        for q, cells in isl:
            if not self.n or min(np.linalg.norm(self.pos - c, axis=1).min() for c in cells) > 2.0:
                bad.append('island at %s has no contact within 2 mm' % q.round(1).tolist())
                break
        self.n_islands_independent = len(isl)
        if self.n > 1:
            D = np.linalg.norm(self.pos[:, None] - self.pos[None], axis=2) + np.eye(self.n) * 9
            if D.min() < 0.3:
                bad.append('two contacts only %.2f mm apart' % D.min())
        return bad


TESTS = []


def test(f):
    TESTS.append(f)
    return f


def expect(cond, msg, bad):
    if not cond:
        bad.append(msg)


# ------------------------------------------------------------------- cases
@test
def cube_on_plate():
    """A cube standing on the plate needs nothing."""
    s = _solid((-12, -12, -1), (12, 12, 22))
    s.add(s.box((-10, -10, 0), (10, 10, 20)))
    r = Result(*s.mesh(), lift=0)
    bad = r.common()
    expect(r.n == 0, 'expected 0 contacts, got %d' % r.n, bad)
    return r, bad


def _solid(lo, hi):
    return Solid(lo, hi)


@test
def cube_lifted():
    """Flat 20 x 20 underside: evenly covered, enough points for the peel force, all standing on the plate."""
    s = _solid((-12, -12, -2), (12, 12, 22))
    s.add(s.box((-10, -10, 0), (10, 10, 20)))
    r = Result(*s.mesh(), lift=5)
    bad = r.common()
    expect(36 <= r.n <= 90, 'expected 36..90 contacts, got %d' % r.n, bad)
    gx, gy = np.meshgrid(np.linspace(-9.5, 9.5, 20), np.linspace(-9.5, 9.5, 20))
    d = np.sqrt((gx.ravel()[:, None] - r.pos[:, 0]) ** 2 + (gy.ravel()[:, None] - r.pos[:, 1]) ** 2).min(1) if r.n else np.array([99.0])
    expect(d.max() <= P.radius + 0.6, 'a spot on the underside is %.1f mm from the nearest contact' % d.max(), bad)
    expect(r.s['n_landed'] == 0 and r.s['n_left_out'] == 0, 'nothing should land on the model or be left out', bad)
    return r, bad


@test
def sphere_lifted():
    """One island at the bottom; the peel-force rule decides the rest (largest layer 314 mm2 -> 29 points)."""
    s = _solid((-12, -12, -12), (12, 12, 12))
    s.add(s.sphere((0, 0, 0), 10))
    r = Result(*s.mesh(), lift=5)
    bad = r.common()
    expect((r.kind == 'island').sum() == 1, 'expected 1 island, got %d' % (r.kind == 'island').sum(), bad)
    expect(29 <= r.n <= 60, 'expected 29..60 contacts, got %d' % r.n, bad)
    expect(r.n == 0 or r.pos[:, 2].max() <= 5 + 10 + 0.5, 'no contact should sit above the equator', bad)
    return r, bad


@test
def cone_tip_down():
    """Walls at 60 deg need no points of their own: 1 island, the rest only for the peel force."""
    s = _solid((-14, -14, -1), (14, 14, 22))
    s.add(s.cone_z((0, 0, 0), 30, 20))
    r = Result(*s.mesh(), lift=5)
    bad = r.common()
    expect((r.kind == 'island').sum() == 1, 'expected 1 island, got %d' % (r.kind == 'island').sum(), bad)
    expect((r.kind == 'overhang').sum() == 0, 'steep walls got %d overhang points' % (r.kind == 'overhang').sum(), bad)
    return r, bad


def _slope(angle):
    s = _solid((-22, -12, -22), (22, 12, 22))
    a = math.radians(angle)
    n = (-math.sin(a), 0, math.cos(a))                       # slab normal
    f = np.maximum(np.abs(s.half_space(n, 0)) - 1.5, 0) + 0  # 3 mm thick slab through the origin
    f = np.maximum(np.abs(s.half_space(n, 0)) - 1.5, np.maximum(np.abs(s.half_space((math.cos(a), 0, math.sin(a)), 0)) - 15, np.abs(s.Y) - 10)).astype(np.float32)
    s.add(f)
    return Result(*s.mesh(), lift=5)


@test
def slopes():
    """A 30 x 20 slab at different angles: the flatter, the more points on its underside; none at 65 deg.
    (The narrow end face of the slab is a separate, flatter surface and may get its own points.)"""
    bad, counts = [], {}
    last = None
    for ang in (5, 15, 25, 35, 50, 65):
        r = _slope(ang)
        bad += ['%d deg: %s' % (ang, b) for b in r.common()]
        a = math.radians(ang)
        nrm = np.array([c['normal'] for c in r.contacts]).reshape(-1, 3)
        on_under = (nrm @ np.array([math.sin(a), 0, -math.cos(a)]) > 0.8) if r.n else np.zeros(0, bool)
        above = (r.pos[:, 2] > r.V[:, 2].min() + 1.5) if r.n else np.zeros(0, bool)   # the lowest edge is a line in mid-air and gets its own points
        counts[ang] = (r.n, int(((r.kind == 'overhang') & on_under & above).sum()))   # points on the big underside only
        last = r
    ov = [counts[a][1] for a in (5, 15, 25, 35, 50, 65)]
    tot = [counts[a][0] for a in (5, 15, 25, 35, 50, 65)]
    expect(all(tot[i] >= tot[i + 1] for i in range(len(tot) - 1)), 'contacts should not increase with the angle: %s' % tot, bad)
    expect(ov[-1] == 0, 'no overhang points expected at 65 deg (steeper than the self-supporting angle): %s' % ov, bad)
    expect(tot[0] >= 50, 'a nearly flat 600 mm2 underside needs at least 50 points, got %d' % tot[0], bad)
    last.note = 'angle: (contacts, overhang points on the underside) %s' % counts
    return last, bad


def _shelf(length):
    s = _solid((-8, -12, -1), (5 + length + 3, 12, 32))
    s.add(s.box((-5, -10, 0), (5, 10, 30)))
    s.add(s.box((5, -10, 15), (5 + length, 10, 18)))
    return Result(*s.mesh(), lift=0)


@test
def shelf_short_and_long():
    """A 1 mm ledge needs nothing; a 6 mm shelf gets a row of points under it, standing on the plate."""
    r1 = _shelf(1.0)
    bad = ['1 mm: ' + b for b in r1.common()]
    expect(r1.n == 0, '1 mm ledge: expected 0 contacts, got %d' % r1.n, bad)
    r6 = _shelf(6.0)
    bad += ['6 mm: ' + b for b in r6.common()]
    expect(4 <= r6.n <= 30, '6 mm shelf: expected 4..30 contacts, got %d' % r6.n, bad)
    expect(r6.n == 0 or (np.abs(r6.pos[:, 2] - 15) < 0.6).all(), '6 mm shelf: all contacts should be on the underside (z = 15)', bad)
    expect(r6.s['n_landed'] == 0, '6 mm shelf: nothing should land on the model', bad)
    r6.note = '1 mm ledge: %d contacts; 6 mm shelf: %d' % (r1.n, r6.n)
    return r6, bad


@test
def bridge():
    """Two posts and a 30 mm lintel on the plate: the underside of the lintel is supported from the plate."""
    s = _solid((-22, -7, -1), (22, 7, 26))
    s.add(s.box((-20, -5, 0), (-15, 5, 20))).add(s.box((15, -5, 0), (20, 5, 20))).add(s.box((-20, -5, 20), (20, 5, 24)))
    r = Result(*s.mesh(), lift=0)
    bad = r.common()
    expect(8 <= r.n <= 60, 'expected 8..60 contacts, got %d' % r.n, bad)
    expect(r.n == 0 or (np.abs(r.pos[:, 2] - 20) < 0.6).all(), 'all contacts should be under the lintel (z = 20)', bad)
    return r, bad


@test
def hanging_island():
    """A pin hanging from a lintel starts in mid-air: it must get a contact at its lowest point."""
    s = _solid((-22, -7, -1), (22, 7, 34))
    s.add(s.box((-20, -5, 0), (-15, 5, 30))).add(s.box((15, -5, 0), (20, 5, 30))).add(s.box((-20, -5, 30), (20, 5, 33)))
    s.add(s.cyl_z((0, 0), 2, 18, 30))
    r = Result(*s.mesh(), lift=0)
    bad = r.common()
    isl = r.pos[r.kind == 'island']
    expect(len(isl) >= 1 and np.linalg.norm(isl - [0, 0, 18], axis=1).min() < 1.5, 'no island contact at the tip of the pin (0, 0, 18)', bad)
    return r, bad


@test
def rod():
    """A horizontal 2 mm rod, 20 mm long, fixed at one end: points along its underside."""
    s = _solid((-8, -8, -1), (28, 8, 26))
    s.add(s.box((-5, -5, 0), (5, 5, 25))).add(s.cyl_x((0, 20), 1.0, 5, 25))
    r = Result(*s.mesh(), lift=0)
    bad = r.common()
    expect(4 <= r.n <= 12, 'expected 4..12 contacts, got %d' % r.n, bad)
    expect(r.n == 0 or (r.pos[:, 0] > 4).all(), 'contacts should be under the rod', bad)
    return r, bad


@test
def hollow_box():
    """Closed box with a small drain hole: the ceiling inside can only be held by struts standing on the floor inside."""
    s = _solid((-17, -17, -1), (17, 17, 32))
    s.add(s.box((-15, -15, 0), (15, 15, 30))).cut(s.box((-12, -12, 3), (12, 12, 27))).cut(s.cyl_z((0, 0), 2, -1, 4))
    r = Result(*s.mesh(), lift=5)
    bad = r.common()
    inside = (np.abs(r.pos[:, 2] - (5 + 27)) < 0.8) if r.n else np.array([], bool)
    expect(inside.sum() >= 15, 'the 24 x 24 ceiling inside needs at least 15 points, got %d' % inside.sum(), bad)
    expect(r.s['n_landed'] >= 10, 'expected struts standing on the floor inside, got %d' % r.s['n_landed'], bad)
    expect(r.s['n_left_out'] == 0, '%d points left out; inside a closed box every landing spot is hidden' % r.s['n_left_out'], bad)
    return r, bad


@test
def mushroom_over_base():
    """A wide cap above a base (like a cloak over a pedestal): the plate under the cap is blocked by the base."""
    s = _solid((-22, -22, -1), (22, 22, 30))
    s.add(s.box((-20, -20, 0), (20, 20, 5))).add(s.cyl_z((0, 0), 3, 5, 25)).add(s.cyl_z((0, 0), 18, 25, 28))
    r = Result(*s.mesh(), lift=5)
    bad = r.common()
    under = (np.abs(r.pos[:, 2] - (5 + 25)) < 0.8) if r.n else np.array([], bool)
    expect(under.sum() >= 25, 'the underside of the cap (about 990 mm2) needs at least 25 points, got %d' % under.sum(), bad)
    r.note = 'under the cap %d; on the model %d, left out %d' % (under.sum(), r.s['n_landed'], r.s['n_left_out'])
    return r, bad


def _recess(kind):
    s = _solid((-12, -7, -1), (12, 7, 32))
    s.add(s.box((-10, -5, 0), (10, 5, 30)))
    if kind == 'dimple':
        s.cut(s.sphere((0, -5, 15), 1.5))                   # shallow round dimple
    else:
        s.cut(s.box((-4, -6, 12), (4, 1, 18)))              # 8 wide, 6 deep, flat ceiling
    return Result(*s.mesh(), lift=0)


@test
def recesses():
    """A shallow dimple in a wall (like an eye socket) needs nothing; a deep flat-roofed recess does."""
    r1 = _recess('dimple')
    bad = ['dimple: ' + b for b in r1.common()]
    expect(r1.n == 0, 'dimple: expected 0 contacts, got %d' % r1.n, bad)
    r2 = _recess('box')
    bad += ['recess: ' + b for b in r2.common()]
    expect(r2.n >= 2, 'recess with a 8 x 6 flat ceiling: expected at least 2 contacts, got %d' % r2.n, bad)
    r2.note = 'dimple: %d contacts; recess: %d (on the model %d, left out %d)' % (r1.n, r2.n, r2.s['n_landed'], r2.s['n_left_out'])
    return r2, bad


@test
def lever():
    """A plate standing at 60 deg grows away from the points at its lower edge: the load check must see the lever,
    and with load_fix it must add points on the underside until no tip is overloaded. A flat plate has no lever."""
    s = _solid((-22, -6, -3), (22, 22, 30))
    a = math.radians(60)
    n = np.array([0, -math.sin(a), math.cos(a)])           # normal of the upper face
    t = np.array([0, math.cos(a), math.sin(a)])            # up the slope
    s.add(s.box((-20, -40, -40), (20, 40, 40)))
    s.keep(s.half_space(n, 1.5)).keep(s.half_space(-n, 1.5)).keep(s.half_space(t, 30)).keep(s.half_space(-t, 0))
    V, F = s.mesh()
    r0 = Result(V, F, 5, type('P', (sg.Params,), dict(load_fix=0)))
    bad = ['report: ' + b for b in r0.common()]
    u0 = r0.info['load']['u_max']
    expect(u0 > 1.5, 'tilted plate held at its lower edge: expected a lever (load > 1.5), got %.2f' % u0, bad)
    expect(r0.info['n_load'] == 0, 'report only: no points may be added', bad)
    Pf = type('P', (sg.Params,), dict(load_fix=1, load_limit=1.0, load_limit_many=1.0))
    r1 = Result(V, F, 5, Pf)
    bad += ['fix: ' + b for b in r1.common()]
    u1 = r1.info['load']['u_max']
    # the first millimetre above the lower edge has nothing below it to put a point on, so it can stay a bit over
    expect(u1 <= 2.0 and u1 < u0 / 4, 'with load_fix: worst tip still at %.2f (was %.2f)' % (u1, u0), bad)
    under = np.array([c['normal'] for c in r1.contacts if c['kind'] == 'load']).reshape(-1, 3)
    expect(len(under) > 0, 'with load_fix: expected points added for the load', bad)
    # the rounded lower edge also faces down, and a few points may sit there; none may sit on a face that looks up
    expect(len(under) == 0 or (under[:, 2] <= -sg.Params.load_facing + 1e-6).all(), 'points added for the load must face down', bad)
    expect(len(under) == 0 or (under @ -n > 0.8).mean() >= 0.8, 'most points added for the load must sit on the underside', bad)
    rd = Result(V, F, 5)
    ld = rd.info['load']
    expect(ld['u_max'] <= ld['limit'] * 1.05, 'default settings: worst tip at %.2f, limit %.2f for a part on %d tips'
           % (ld['u_max'], ld['limit'], ld['tips']), bad)
    f = _solid((-12, -12, -2), (12, 12, 4))
    f.add(f.box((-10, -10, 0), (10, 10, 2)))
    rf = Result(*f.mesh(), 5)
    expect(rf.info['load']['u_max'] <= 1.2, 'flat plate: expected no lever (load <= 1.2), got %.2f' % rf.info['load']['u_max'], bad)
    r1.note = 'tilted plate: load %.2f with %d contacts; limit 1: %.2f with %d contacts (+%d); default: %.2f (+%d); flat plate %.2f' % (
        u0, r0.n, u1, r1.n, r1.info['n_load'], rd.info['load']['u_max'], rd.info['n_load'], rf.info['load']['u_max'])
    return r1, bad


@test
def blade():
    """A thin blade that leans and starts at a sharp point, joined to the body only at its upper end (the nail of
    a figure printed leaning back). The point is thinner than the voxel of the load check and every layer sits a
    voxel beside the one below: the check must still follow the blade from its tip, and put points along it."""
    s = _solid((-8, -8, -1), (36, 8, 48))
    s.add(s.box((-5, -5, 0), (5, 5, 45))).add(s.capsule((30, 0, 8), (4, 0, 40), 0.25, 1.6))
    r = Result(*s.mesh(), lift=0)
    bad = r.common()
    blind = r.info['load'].get('blind', [])
    expect(not blind, 'the load check lost a part: %s' % blind, bad)
    on = r.pos[(r.pos[:, 0] > 7) & (r.pos[:, 2] > 6)]
    expect(len(on) >= 3, 'expected at least 3 contacts along the blade, got %d' % len(on), bad)
    expect(len(on) == 0 or on[:, 2].max() - on[:, 2].min() > 12, 'contacts should be spread along the blade, not only at its tip', bad)
    r.note = '%d contacts along the blade (%d added for the load)' % (len(on), r.info['n_load'])
    return r, bad


@test
def strand():
    """A small piece with a flat underside that hangs in the air and joins the body only at its upper end (a strand
    of a cloak on a figure that leans back): the layers grow fast while only a few tips hold it. On the first print
    with this tool such a strand was lost at a load of 2.0..2.5 on 2..4 tips, strands at up to 1.4 came out well.
    A part on few tips has its own, lower limit, and where the piece is too small to keep `radius` between the
    points, points for the load may sit closer together."""
    s = _solid((-8, -8, -1), (22, 8, 48))
    s.add(s.box((-5, -5, 0), (5, 5, 45)))
    f = _solid((-8, -8, -1), (22, 8, 48))
    a = math.radians(3)
    n = np.array([math.sin(a), 0, math.cos(a)])            # the flat underside rises towards the column
    f.add(f.capsule((19, 0, 20.0), (8, 0, 23.5), 0.5, 4.5))  # a hull: pointed at the low end, round and wide at the other
    f.keep(f.half_space(-n, -n @ [19, 0, 19.6]))             # with a flat keel
    s.add(f.d).add(s.capsule((8, 0, 23.5), (4, 0, 34), 3.0))
    V, F = s.mesh()
    # few points to begin with, and a strict limit: the piece is so small that no spot on it is `radius` away from a tip
    far = type('P', (sg.Params,), dict(radius=4.0, load_limit=1.0, load_limit_many=1.0, load_spacing=4.0))
    r0 = Result(V, F, 0, far)
    bad = ['points only at `radius` from the tips: ' + b for b in r0.common()]
    l0 = r0.info['load']
    near = type('P', (far,), dict(load_spacing=sg.Params.load_spacing))
    r = Result(V, F, 0, near)
    bad += r.common()
    ld = r.info['load']
    expect(l0['excess'] > 0.2, 'expected the piece to stay overloaded when points must keep `radius` from the tips, got %.2f (limit %.2f)'
           % (l0['u_max'], l0['limit']), bad)
    expect(ld['excess'] <= 0.1, 'worst tip at %.2f, %.2f allowed for a part on %d tips' % (ld['u_max'], ld['limit'], ld['tips']), bad)
    rd = Result(V, F, 0)
    bad += ['default settings: ' + b for b in rd.common()]
    dd = rd.info['load']
    expect(dd['excess'] <= 0.1, 'default settings: worst tip at %.2f, %.2f allowed for a part on %d tips' % (dd['u_max'], dd['limit'], dd['tips']), bad)
    few, many = sg._load_limit(sg.Params.load_few), sg._load_limit(sg.Params.load_many)
    mid = sg._load_limit((sg.Params.load_few + sg.Params.load_many) // 2)
    expect(few == sg.Params.load_limit and many == sg.Params.load_limit_many and few < mid < many,
           'limit by number of tips: %.2f / %.2f / %.2f' % (few, mid, many), bad)
    r.note = 'points at `radius` only: load %.2f on %d tips (limit %.1f); closer points allowed: %.2f on %d tips; default settings: %.2f (%.2f allowed on %d tips)' % (
        l0['u_max'], l0['tips'], l0['limit'], ld['u_max'], ld['tips'], dd['u_max'], dd['limit'], dd['tips'])
    return r, bad


@test
def frame():
    """A wide top on a thin stem, 40 mm above the plate: tall trunks with branches. A branch is a beam held at one
    end, so a long one must be thicker where it leaves the trunk; a trunk is a pole on one foot, so it must be
    tied to a neighbour by a brace or stand on legs."""
    s = _solid((-20, -20, -1), (20, 20, 46))
    s.add(s.cyl_z((0, 0), 5, 0, 3)).add(s.cyl_z((0, 0), 2.5, 0, 42)).add(s.cyl_z((0, 0), 17, 40, 43))
    r = Result(*s.mesh(), lift=0)
    bad = r.common()
    br = [(float(np.linalg.norm(p1 - p0)), 2 * r0, 2 * r1) for (p0, p1, r0, r1), k in zip(r.st['prims'], r.st['kinds']) if k == 'branches']
    lng = [b for b in br if b[0] > 12]
    expect(all(b[1] >= P.branch_d - 1e-6 for b in br), 'a branch is thinner than branch_d', bad)
    thick = [b for b in lng if b[1] >= min(b[0] / P.branch_slender, P.branch_d_max) - 0.26]
    expect(not lng or len(thick) >= 0.8 * len(lng), 'only %d of %d branches over 12 mm are thick at the trunk' % (len(thick), len(lng)), bad)
    ends = np.array([p[:2] for (p0, p1, r0, r1), k in zip(r.st['prims'], r.st['kinds']) if k == 'braces' for p in (p0, p1)]).reshape(-1, 2)
    tall = [t for t in r.st['trunks'] if t['height'] >= max(P.brace_min_h, P.leg_min_h)]
    loose = [t for t in tall if not len(ends) or np.linalg.norm(ends - t['xy'], axis=1).min() > 1e-6]
    expect(len(tall) > 0, 'expected tall trunks under the top', bad)
    expect(not loose, '%d of %d tall trunks have neither a brace nor a leg' % (len(loose), len(tall)), bad)
    over = [b for b in br if b[0] > P.branch_slender * P.branch_d_max]
    expect(r.s['n_props'] >= 0.8 * len(over), 'only %d props for %d branches too long to be thick enough' % (r.s['n_props'], len(over)), bad)
    r.note = '%d branches (%d over 12 mm, thickest %.1f mm at the trunk; %d too long, %d props), %d tall trunks, %d braces, %d legs' % (
        len(br), len(lng), max([b[1] for b in br], default=0), len(over), r.s['n_props'], len(tall), r.s['n_braces'], r.s.get('n_legs', 0))
    return r, bad


@test
def walls():
    """With ribs on, a lifted flat plate gets walls with teeth instead of single tips: teeth on the surface,
    walls clear of the model, nothing left in mid-air, every layer still held."""
    s = _solid((-17, -12, -2), (17, 12, 4))
    s.add(s.box((-15, -10, 0), (15, 10, 2)))
    V, F = s.mesh()
    Pw = type('P', (sg.Params,), dict(ribs=1))
    r = Result(V, F, 8, Pw)
    bad = r.common()
    st = r.s
    expect(st.get('n_walls', 0) >= 3, 'expected walls under a 30 x 20 plate, got %d' % st.get('n_walls', 0), bad)
    col = sg.Collision(r.V, r.F, 0.1)
    T = np.array([c['pos'] for c in r.contacts if c['kind'] == 'tooth']).reshape(-1, 3)
    expect(len(T) and np.abs(col.sdf(T)).max() <= 0.3, 'a tooth is off the surface', bad)
    worst = 9.0
    for (p0, p1, r0, r1), k in zip(r.st['prims'], r.st['kinds']):
        if k == 'rib':
            for f in np.linspace(0, 1, 5):
                for h in np.linspace(0, r0, 4):
                    worst = min(worst, float(col.sdf((p0 + (p1 - p0) * f + [0, 0, h])[None])[0]))
    expect(worst >= Pw.rib_t / 2 + 0.1, 'a wall comes within %.2f mm of the model' % worst, bad)
    expect(not r.info['islands_left'], 'islands left: %s' % r.info['islands_left'], bad)
    r.note = '%d walls, %d teeth instead of %d single points; walls at least %.2f mm from the model' % (
        st['n_walls'], st['n_teeth'], st['n_replaced'], worst)
    return r, bad


def _stands(feet):
    """A block, or a block on two feet that are printed first and then grow together."""
    s = _solid((-14, -12, -1), (48, 12, 64))
    if feet == 2:
        s.add(s.box((-10, -10, 0), (-4, 10, 8))).add(s.box((4, -10, 0), (10, 10, 8))).add(s.box((-10, -10, 4), (10, 10, 8)))
    else:
        s.add(s.box((-10, -10, 0), (10, 10, 8)))
    return s


@test
def limb():
    """A thin rod that grows out of a body at 65 and 58 deg: too steep to need points as an overhang, but it bends.
    It needs points along it whether the body started as one piece or two, hangs on supports or stands on the plate.
    A short stub, a thick arm and an upright rod need none."""
    bad, note, last = [], [], None
    for ang, feet, lift in ((58, 1, 5), (58, 2, 5), (65, 2, 5), (58, 1, 0)):
        s = _stands(feet)
        a = math.radians(ang)
        s.add(s.capsule((0, 0, 7), (50 * math.cos(a), 0, 7 + 50 * math.sin(a)), 0.6))
        r = Result(*s.mesh(), lift=lift)
        name = '%d deg, %d feet, lift %d' % (ang, feet, lift)
        bad += ['%s: %s' % (name, b) for b in r.common()]
        on = int((r.pos[:, 2] > lift + 9).sum()) if r.n else 0
        expect(on >= 3, '%s: expected at least 3 points along the rod, got %d' % (name, on), bad)
        expect(on <= 10, '%s: %d points on one rod are too many' % (name, on), bad)
        expect(not r.info['load']['limbs'], '%s: still over the limit: %s' % (name, r.info['load']['limbs']), bad)
        note.append('%s: %d' % (name, on))
        last = r
    for name, b, rad in (('upright rod', (0, 0, 50), 0.6), ('short stub', (3, 0, 13), 0.6), ('thick arm', (14, 0, 35), 4.0)):
        s = _stands(1)
        s.add(s.capsule((0, 0, 7), b, rad))
        r = Result(*s.mesh(), lift=0)
        expect(r.n == 0, '%s: expected no points, got %d' % (name, r.n), bad)
    last.note = 'points on the rod: ' + ', '.join(note) + '; upright, short or thick: 0'
    return last, bad


@test
def limb_no_room():
    """With nowhere to put a point the rod must be reported, not passed over in silence."""
    s = _stands(2)
    a = math.radians(65)
    s.add(s.capsule((0, 0, 7), (50 * math.cos(a), 0, 7 + 50 * math.sin(a)), 0.6))
    r = Result(*s.mesh(), lift=5, P=type('P', (sg.Params,), dict(load_facing=1.1, limb_facing=1.1)))
    bad = []
    expect(len(r.info['load']['limbs']) >= 1, 'the bent rod is not listed', bad)
    expect('may bend' in sg.report(r.info, r.st), 'the report has no warning', bad)
    return r, bad


@test
def suction():
    """An upright bowl sucks on the film, the same bowl with a hole at its lowest point or upside down does not;
    a cavity with no opening is reported as closed."""
    bad, got = [], {}
    for name in ('bowl', 'bowl with hole', 'upside down', 'closed', 'closed with hole'):
        s = _solid((-14, -14, -1), (14, 14, 18))
        s.add(s.cyl_z((0, 0), 12, 0, 16))
        s.cut(s.cyl_z((0, 0), 10, *{'b': (2, 20), 'u': (-5, 14), 'c': (2, 14)}[name[0]]))
        if 'hole' in name:
            s.cut(s.cyl_z((0, 0), 1.5, -2, 5))
        V, F = s.mesh()
        F = sg.outward(V, F)
        got[name] = sg.find_hollows(V + [0, 0, 5], F)
    area = math.pi * 100
    expect(len(got['bowl'][0]) == 1 and abs(got['bowl'][0][0]['area'] - area) < 0.1 * area, 'bowl: %s' % (got['bowl'],), bad)
    for name in ('bowl with hole', 'upside down', 'closed with hole'):
        expect(got[name] == ([], []), '%s: expected nothing, got %s' % (name, got[name]), bad)
    expect(len(got['closed'][1]) == 1 and abs(got['closed'][1][0] - area * 12) < 0.1 * area * 12, 'closed: %s' % (got['closed'],), bad)
    s = _solid((-7, -7, -1), (7, 7, 12))
    s.add(s.cyl_z((0, 0), 5, 0, 10)).cut(s.cyl_z((0, 0), 4.2, 2, 12))
    r = Result(*s.mesh(), lift=0)
    expect('WARNING suction cup' in sg.report(r.info, r.st), 'the report has no suction warning', bad)
    r.note = 'bowl: %d mm2 shut off; closed cavity: %.0f mm3' % (got['bowl'][0][0]['area'] if got['bowl'][0] else 0, sum(got['closed'][1]))
    return r, bad


@test
def tip_in_corner():
    """Points on a shelf right beside a wall: a tip must not touch the wall as well."""
    s = _solid((-6, -10, -1), (14, 10, 30))
    s.add(s.box((-5, -8, 0), (0, 8, 28))).add(s.box((-5, -8, 20), (10, 8, 28)))
    r = Result(*s.mesh(), lift=0)
    bad = r.common()
    col = sg.Collision(r.V, r.F, 0.25)
    worst = 9.0
    for (p0, p1, r0, r1), k in zip(r.st['prims'], r.st['kinds']):
        if k == 'tips':
            L = np.linalg.norm(p1 - p0)
            t = np.arange(1.3, L, 0.1)
            worst = min(worst, float((col.sdf(p0 + (p1 - p0) * (t / L)[:, None]) - r0 - (r1 - r0) * t / L).min()))
    expect(worst > 0, 'a tip runs %.2f mm into the model' % -worst, bad)
    r.note = 'tips stay %.2f mm away from the model beyond their first 1.3 mm' % worst
    return r, bad


@test
def strand_below_strand():
    """Two thin strands close above each other: no support for the upper one may go through the lower one."""
    s = _solid((-14, -8, -1), (14, 8, 24))
    s.add(s.box((-12, -1.0, 12), (12, 1.0, 13.0))).add(s.box((-12, -1.6, 14.2), (12, 1.6, 15.4))).add(s.box((-13, -3, 0), (-11, 3, 22)))
    r = Result(*s.mesh(), lift=0)
    bad = r.common()
    col = sg.Collision(r.V, r.F, 0.1)
    worst = 0.0
    for p0, p1, r0, r1 in r.st['prims']:
        L = np.linalg.norm(p1 - p0)
        t = np.arange(0, L, 0.05)
        if len(t):
            worst = max(worst, float((col.sdf(p0 + (p1 - p0) * (t / L)[:, None]) < 0).sum() * 0.05))
    expect(worst <= 0.45, 'a support runs %.2f mm inside the model' % worst, bad)
    r.note = 'deepest support axis inside the model %.2f mm; %d points had something in the way' % (worst, r.s.get('n_tip_blocked', 0))
    return r, bad


@test
def repeatable():
    """Same input, same output."""
    s = _solid((-12, -12, -12), (12, 12, 12))
    s.add(s.sphere((0, 0, 0), 10))
    V, F = s.mesh()
    a, b = Result(V, F, 5), Result(V, F, 5)
    bad = []
    expect(a.n == b.n and np.allclose(a.pos, b.pos), 'two runs gave different contacts', bad)
    expect(a.s['volume_total_cm3'] == b.s['volume_total_cm3'], 'two runs gave different structures', bad)
    return a, bad


def main():
    flt = sys.argv[1] if len(sys.argv) > 1 else ''
    failed = 0
    for f in TESTS:
        if flt not in f.__name__:
            continue
        t0 = time.time()
        try:
            r, bad = f()
            s = r.s
            line = '%d contacts, %d trunks, %d pillars, on model %d, left out %d, %.2f cm3' % (
                r.n, s['n_trunks'], s['n_pillars'], s['n_landed'], s['n_left_out'], s['volume_total_cm3'])
            note = getattr(r, 'note', '')
        except Exception as e:                      # a crash is a failed test, keep going
            import traceback
            bad, line, note = ['crashed: %r' % e, traceback.format_exc().splitlines()[-3].strip()], '', ''
        print('%s  %-22s %s  (%.0fs)' % ('PASS' if not bad else 'FAIL', f.__name__, line, time.time() - t0))
        if note:
            print('      ' + note)
        for b in bad:
            print('      - ' + b)
        failed += bool(bad)
    print('%d of %d failed' % (failed, len([f for f in TESTS if flt in f.__name__])))
    return failed


if __name__ == '__main__':
    sys.exit(1 if main() else 0)
