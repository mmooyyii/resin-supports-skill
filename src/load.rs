//! Load check: does every tip hold its share of the peel force, and does nothing thin bend too far?
use crate::{contacts::*, geom::*, layer::extent, model::Model, params::Params, sdf::Vox, structure::Fate};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::rc::Rc;

/// Union-find over runs of voxels.
#[derive(Default)]
struct Parts { up: Vec<usize>, plate: Vec<bool>, /// Underside voxels, where a new point can go.
    under: Vec<Vec<[i64; 3]>>, /// Layer in which the oldest run appeared.
    born: Vec<usize>, /// Two pieces that both existed before came together in it. If not, it is one piece growing up from where it started, e.g. a blade.
    joined: Vec<bool> }
impl Parts {
    fn add(&mut self, plate: bool, k: usize) -> usize {
        self.up.push(self.up.len());
        self.plate.push(plate);
        self.under.push(vec![]);
        self.born.push(k);
        self.joined.push(false);
        self.up.len() - 1
    }
    fn find(&mut self, mut a: usize) -> usize {
        while self.up[a] != a { self.up[a] = self.up[self.up[a]]; a = self.up[a]; }
        a
    }
    /// k = the layer in which they meet, None if they were one piece all along.
    fn union(&mut self, a: usize, b: usize, k: Option<usize>) {
        let (mut a, mut b) = (self.find(a), self.find(b));
        if a == b { return; }
        if self.under[a].len() < self.under[b].len() { std::mem::swap(&mut a, &mut b); }
        self.up[b] = a;
        self.plate[a] |= self.plate[b];
        self.joined[a] |= self.joined[b] || k.is_some_and(|k| self.born[a] < k && self.born[b] < k);
        self.born[a] = self.born[a].min(self.born[b]);
        let u = std::mem::take(&mut self.under[b]);
        self.under[a].extend(u);
    }
}

/// Accepted pull on the worst of the n tips that hold a part, see Params::load_limit.
pub fn load_limit(n: usize, p: &Params) -> f64 {
    if n <= p.load_few || p.load_limit_many <= p.load_limit { return p.load_limit; }
    if n >= p.load_many { return p.load_limit_many; }
    p.load_limit + (p.load_limit_many - p.load_limit) * (n - p.load_few) as f64 / (p.load_many - p.load_few) as f64
}

/// Peel force f pulling at c, shared by tips glued to a rigid part: the pull on every tip.
///
/// Every tip holds the part over a disc of radius r (axial stiffness 1, bending stiffness r^2/4), so tips in a line
/// can still resist a little turning. The edge load of the bending is included.
fn tip_share(tips: &[V2], c: V2, f: f64, r: f64) -> Vec<f64> {
    let n = tips.len() as f64;
    let o = [tips.iter().map(|q| q[0]).sum::<f64>() / n, tips.iter().map(|q| q[1]).sum::<f64>() / n];
    let e = n * r * r / 4.0;
    let (mut a, mut b, mut d) = (e, 0.0, e);
    for q in tips { let (x, y) = (q[0] - o[0], q[1] - o[1]); a += x * x; b += x * y; d += y * y; }
    let (u, v) = (f * (c[0] - o[0]), f * (c[1] - o[1]));
    let det = a * d - b * b;
    let (s, t) = ((u * d - v * b) / det, (v * a - u * b) / det);
    tips.iter().map(|q| f / n + (q[0] - o[0]) * s + (q[1] - o[1]) * t + r * s.hypot(t)).collect()
}

/// Cross-section of a piece in one layer.
#[derive(Clone, Copy)]
struct Section { c: V2, area: f64, xx: f64, xy: f64, yy: f64, z: f64 }

/// One connected piece of a layer and the sections below it that carry it, down to the last support tip.
struct Limb { sec: Vec<Section>, /// It leads down to a tip, the plate or a piece that is held.
    held: bool, /// Underside voxels since the last tip.
    under: Vec<[i64; 3]> }
impl Limb {
    /// How hard a pull on area a at c bends the worst section: 1 = the limit. (lever / thickness of the section) x
    /// (a / area of the section) / limb_reach; the thickness is measured in the direction of the lever.
    fn ratio(sec: &[Section], c: V2, a: f64, p: &Params) -> f64 {
        let n = sec.len();
        // areas are averaged over 3 layers: on a thin rod the number of voxels jumps from layer to layer
        let mean = |i: usize| (sec[i.saturating_sub(1)].area + sec[i].area + sec[(i + 1).min(n - 1)].area) / 3.0;
        let a = if n >= 3 { a.min(sec[n - 3..].iter().map(|s| s.area).sum::<f64>() / 3.0) } else { a };
        sec.iter().enumerate().map(|(i, s)| {
            let (x, y) = (c[0] - s.c[0], c[1] - s.c[1]);
            let l2 = x * x + y * y;
            if l2 <= 1e-6 { return 0.0; }               // straight below the pull there is no lever
            let var = (x * x * s.xx + 2.0 * x * y * s.xy + y * y * s.yy) / l2;
            a / mean(i) * l2.sqrt() / (2.2 * var.sqrt())
        }).fold(0.0, f64::max) / p.limb_reach
    }
}

#[derive(Clone, Debug)]
pub struct Bent { pub at: V3, pub ratio: f64, pub area: f64 }
#[derive(Clone, Debug)]
pub struct Blind { pub at: V3, pub height: f64, pub area: f64 }

/// Pulls are in units of area_per_point of layer area.
#[derive(Clone, Default, Debug)]
pub struct Load {
    /// Pull on the worst tip, in the part and layer where pull / limit is largest.
    pub max: f64, pub at: Option<V3>, pub limit: f64, pub tips: usize,
    /// How far it is over the limit there.
    pub excess: f64,
    pub layers_over: usize,
    /// Points added.
    pub new: Vec<Contact>,
    /// Parts that hang on no tip the check could find.
    pub blind: Vec<Blind>,
    pub reach_max: f64, pub reach_at: Option<V3>,
    pub limb_max: f64,
    /// Pieces bent over the limit, with no room for a point.
    pub limbs: Vec<Bent>,
}

/// A tip: where it is and which run of voxels it holds.
struct Tip { pos: V3, run: Option<usize> }
/// A tip looking for the part it holds.
#[derive(Clone, Copy)]
struct Seek { tip: usize, i: i64, j: i64, tries: i64 }

struct NoTip { z0: f64, layers: usize, area: f64, c: V2 }
impl NoTip {
    fn join(self, o: NoTip) -> NoTip {
        let c = if self.z0 <= o.z0 { self.c } else { o.c };
        NoTip { z0: self.z0.min(o.z0), layers: self.layers + o.layers, area: self.area.max(o.area), c }
    }
}

/// Place for a point that keeps a piece from bending: on its underside, as close to the pull at c as possible.
#[allow(clippy::too_many_arguments)]
fn limb_point(vox: &Vox, sec: &[Section], under: &[[i64; 3]], c: V2, a: f64, tips: &[Tip], avoid: &[V3], p: &Params) -> Option<(V3, V3, i64)> {
    let mut cand: Vec<(f64, [i64; 3])> = under.iter().filter_map(|&q| {
        let w = vox.world(q[0], q[1], q[2]);
        let ok = tips.iter().all(|t| dist2(w, t.pos) > p.load_spacing.powi(2)) && avoid.iter().all(|&v| dist2(w, v) > p.radius.powi(2));
        ok.then(|| ((w[0] - c[0]).powi(2) + (w[1] - c[1]).powi(2), q))
    }).collect();
    cand.sort_by(|x, y| x.0.total_cmp(&y.0));
    let before = Limb::ratio(sec, c, a, p);
    for facing in [p.load_facing, p.limb_facing] {
        for &(_, [i, j, k]) in cand.iter().take(60) {
            let Some((pos, n)) = vox.surface_at(i, j, k) else { continue };
            if n[2] > -facing { continue; }
            // does it help? only the sections above it are left to bend
            let from = sec.partition_point(|s| s.z < vox.z(k as f64) - 1e-6);
            if Limb::ratio(&sec[from..], c, a, p) > 0.9 * before { continue; }
            return Some((pos, n, k));
        }
    }
    None
}

/// Layer by layer: the peel force on the newest layer of every part that hangs on supports, shared by the tips that
/// already hold that part. Where a tip would have to hold more than the limit and `fix` is set, a new point goes on the
/// underside of that part, as close as possible to where the force pulls.
///
/// Every tip is taken to hold the part over a disc of `radius`, the same reach the contact points are placed with.
pub fn load_check(model: &Model, contacts: &[Contact], fate: &[Fate], p: &Params, avoid: &[V3], fix: bool) -> Load {
    let h = p.load_voxel;
    let vox = &*model.layers(h);
    let (nx, ny) = (vox.nx, vox.ny);
    let (nxi, nyi) = (nx as i64, ny as i64);
    let mut tips: Vec<Tip> = vec![];
    let mut start: HashMap<usize, Vec<Seek>> = HashMap::new();
    for (c, _) in contacts.iter().zip(fate).filter(|(c, f)| f.supported() && c.kind != Kind::RibLeg) {
        let q = add(sub(c.pos, mul(c.normal, 0.5 * h)), vox.shift);
        let v: [i64; 3] = std::array::from_fn(|k| (q[k] / h).round_ties_even() as i64 - vox.lo[k]);
        start.entry(v[2].clamp(0, vox.nz as i64 - 1) as usize).or_default().push(Seek { tip: tips.len(), i: v[0], j: v[1], tries: 0 });
        tips.push(Tip { pos: c.pos, run: None });
    }
    let mut order: Vec<usize> = vec![];                 // tips in the order they found their part
    let mut parts = Parts::default();
    let mut pending: Vec<Seek> = vec![];
    let mut out = Load { limit: p.load_limit, ..Default::default() };
    let mut r_max = 0.0;
    let mut no_tip: BTreeMap<usize, NoTip> = BTreeMap::new();
    let mut limbs: HashMap<usize, Rc<Limb>> = HashMap::new();       // by run of the layer below
    let mut slack: BTreeMap<[i64; 3], Bent> = BTreeMap::new();      // pieces bent too far, by the place where they start
    let wait = 2.max((p.radius / h).ceil() as i64);     // layers a tip keeps looking for the part it holds
    let mut prev: Option<Vec<i32>> = None;              // run of every cell in the layer below, -1 = none
    let mut mask = vec![false; nx * ny];
    vox.each_layer(|k, sd| {
        let zw = vox.z(k as f64);
        for (m, &s) in mask.iter_mut().zip(sd) { *m = s < 0.0; }
        let Some(ext) = extent(&mask, nx, ny) else { prev = None; limbs.clear(); return };
        let on_plate = zw <= p.plate_tol;
        // runs along y in every row x
        let mut lab = vec![-1i32; nx * ny];
        let mut runs: Vec<(usize, usize, usize)> = vec![];          // x, first y, end
        let id0 = parts.up.len();
        for x in ext.x0..ext.x1 {
            let mut y = ext.y0;
            while y < ext.y1 {
                if !mask[x * ny + y] { y += 1; continue; }
                let a = y;
                while y < ext.y1 && mask[x * ny + y] { y += 1; }
                lab[x * ny + a..x * ny + y].fill(parts.add(on_plate, k) as i32);
                runs.push((x, a, y));
            }
        }
        // joins: next row in this layer, same cell in the layer below
        let mut side: Vec<(usize, usize)> = vec![];
        let mut down: Vec<(usize, usize)> = vec![];
        let at = |l: &[i32], x: i64, y: i64| if x < 0 || y < 0 || x >= nxi || y >= nyi { -1 } else { l[(x * nyi + y) as usize] };
        for (r, &(x, a, b)) in runs.iter().enumerate() {
            let id = id0 + r;
            for y in a..b { if x + 1 < nx { let o = lab[(x + 1) * ny + y]; if o >= 0 { side.push((id, o as usize)); } } }
            let Some(pl) = &prev else { continue };
            let n = down.len();
            for y in a..b { let o = pl[x * ny + y]; if o >= 0 { down.push((id, o as usize)); } }
            // A thin part that leans (a blade, a strand) moves sideways by a voxel from one layer to the next and then
            // has no voxel directly below it. A run with nothing directly below is joined to what lies within one
            // voxel below it; only what has nothing there either starts a part of its own.
            if down.len() == n {
                for y in a..b { for d in 0..9 { let o = at(pl, x as i64 + d / 3 - 1, y as i64 + d % 3 - 1); if o >= 0 { down.push((id, o as usize)); } } }
            }
        }
        side.sort_unstable();
        side.dedup();
        down.sort_unstable();
        down.dedup();
        let mut all: Vec<_> = side.iter().chain(&down).copied().collect();
        all.sort_unstable();
        for (a, b) in all { parts.union(a, b, Some(k)); }
        // underside voxels (nothing below) are where new points can go
        let bare = |x: usize, y: usize| prev.as_ref().is_none_or(|l| l[x * ny + y] < 0);
        if !on_plate {
            let mut odd = false;
            for (r, &(x, a, b)) in runs.iter().enumerate() {
                for y in a..b {
                    if !bare(x, y) { continue; }
                    odd = !odd;
                    if odd { let q = parts.find(id0 + r); parts.under[q].push([x as i64, y as i64, k as i64]); }
                }
            }
        }
        // Tips that start here (or a layer or two above, if their voxel was empty).
        // A sharp or thin end (the point of a blade, a strand of hair) is thinner than a voxel here: the part then shows
        // up some layers higher and, when it leans, to the side. So a tip keeps looking for its part over `radius` of
        // height, a voxel further out with every layer, and takes the nearest voxel it finds. The first voxels of such an
        // end can also be cut off from the rest (a layer with no voxel in between): a tip whose part is missing in this
        // layer takes the nearest voxel it finds, and the two are one part.
        let mut here: Option<HashSet<usize>> = None;
        let mut touched: Vec<usize> = vec![];
        let seek: Vec<Seek> = start.remove(&k).unwrap_or_default().into_iter().chain(std::mem::take(&mut pending)).collect();
        for s in &seek {
            if let Some(run) = tips[s.tip].run {
                let h = here.get_or_insert_with(|| (id0..id0 + runs.len()).map(|r| parts.find(r)).collect());
                if h.contains(&parts.find(run)) { continue; }
            }
            let r = (1 + s.tries).min(wait);
            let mut best: Option<(i64, i32)> = None;
            for x in (s.i - r).max(0)..(s.i + r + 1).min(nxi) { for y in (s.j - r).max(0)..(s.j + r + 1).min(nyi) {
                let (o, d) = (lab[(x * nyi + y) as usize], (x - s.i).pow(2) + (y - s.j).pow(2));
                if o >= 0 && best.is_none_or(|b| d < b.0) { best = Some((d, o)); }
            } }
            let Some((_, run)) = best else { continue };
            let run = run as usize;
            match tips[s.tip].run {
                Some(old) => { parts.union(old, run, None); here = None; }
                None => order.push(s.tip),
            }
            tips[s.tip].run = Some(run);
            touched.push(run);
        }
        pending = seek.into_iter().filter(|s| s.tries < wait).map(|s| Seek { tries: s.tries + 1, ..s }).collect();

        // --- bending of the pieces that grow out of the rest: every connected piece of this layer is followed down through
        //     the layers to the last tip, whatever part it belongs to and also on a part that stands on the plate
        let mut grp: Vec<usize> = (0..runs.len()).collect();
        fn root(g: &mut [usize], mut a: usize) -> usize { while g[a] != a { g[a] = g[g[a]]; a = g[a]; } a }
        for &(a, b) in &side { let (a, b) = (root(&mut grp, a - id0), root(&mut grp, b - id0)); grp[a.max(b)] = a.min(b); }
        let mut members: Vec<Vec<usize>> = vec![];
        let mut num: HashMap<usize, usize> = HashMap::new();
        for r in 0..runs.len() {                        // the root is the lowest run, so pieces are numbered in order
            let q = root(&mut grp, r);
            let g = *num.entry(q).or_insert_with(|| { members.push(vec![]); members.len() - 1 });
            members[g].push(r);
        }
        let mut limbs_new: HashMap<usize, Rc<Limb>> = HashMap::new();
        for mem in &members {
            let cells = || mem.iter().flat_map(|&r| { let (x, a, b) = runs[r]; (a..b).map(move |y| (x, y)) });
            let n = cells().count() as f64;
            let c = [cells().map(|q| vox.x(q.0 as f64)).sum::<f64>() / n, cells().map(|q| vox.y(q.1 as f64)).sum::<f64>() / n];
            let (mut xx, mut xy, mut yy) = (0.0, 0.0, 0.0);
            for (x, y) in cells() { let (u, v) = (vox.x(x as f64) - c[0], vox.y(y as f64) - c[1]); xx += u * u; xy += u * v; yy += v * v; }
            let own = h * h / 12.0;
            let area = n * h * h;
            let sec = Section { c, area, xx: xx / n + own, xy: xy / n, yy: yy / n + own, z: zw };
            let is_in = |run: usize| mem.contains(&(run - id0));
            let mut below: BTreeSet<usize> = BTreeSet::new();
            for &r in mem { let s = down.partition_point(|d| d.0 < id0 + r); below.extend(down[s..].iter().take_while(|d| d.0 == id0 + r).map(|d| d.1)); }
            let mut m = Limb { sec: vec![sec], held: on_plate || touched.iter().any(|&t| is_in(t)), under: vec![] };      // a tip right here: everything above starts from it
            if !m.held {
                // where pieces grow together the one that is held best carries the rest
                let mut best: Option<(f64, &Rc<Limb>)> = None;
                let mut seen: Vec<*const Limb> = vec![];
                for l in below.iter().filter_map(|b| limbs.get(b)).filter(|l| l.held) {
                    if seen.contains(&Rc::as_ptr(l)) { continue; }
                    seen.push(Rc::as_ptr(l));
                    let r = Limb::ratio(&l.sec, c, area, p);
                    if best.is_none_or(|b| r < b.0) { best = Some((r, l)); }
                }
                if let Some((_, l)) = best {
                    m = Limb { sec: l.sec.clone(), held: true, under: l.under.clone() };
                    m.sec.push(sec);
                    m.under.extend(cells().filter(|&(x, y)| bare(x, y)).map(|(x, y)| [x as i64, y as i64, k as i64]));
                    let mut r = if area >= p.limb_min_area { Limb::ratio(&m.sec, c, area, p) } else { 0.0 };
                    if r > 1.0 && fix {
                        if let Some((pos, normal, kc)) = limb_point(vox, &m.sec, &m.under, c, area, &tips, avoid, p) {
                            order.push(tips.len());
                            tips.push(Tip { pos, run: Some(id0 + mem[0]) });
                            out.new.push(Contact { why: Some(Why::Limb), ..Contact::new(pos, normal, Kind::Load) });
                            let z = vox.z(kc as f64) - 1e-6;
                            m.sec.retain(|s| s.z >= z);
                            m.under.retain(|q| q[2] >= kc);
                            r = Limb::ratio(&m.sec, c, area, p);
                        }
                    }
                    out.limb_max = out.limb_max.max(r);
                    if r > 1.0 {                        // still bent too far: no room for a point. One entry per piece
                        let s = m.sec[0];
                        let key = [s.c[0], s.c[1], s.z].map(|x| (x / 2.0).round_ties_even() as i64);
                        if slack.get(&key).is_none_or(|b| r > b.ratio) { slack.insert(key, Bent { at: rnd3([c[0], c[1], zw], 1), ratio: r, area }); }
                    }
                }
            }
            let m = Rc::new(m);
            for &r in mem { limbs_new.insert(id0 + r, m.clone()); }
        }
        limbs = limbs_new;

        // --- load per part hanging on supports
        struct Sum { a: f64, x: f64, y: f64, lo: V2, hi: V2 }
        let mut roots: Vec<(usize, Sum)> = vec![];
        let mut idx: HashMap<usize, usize> = HashMap::new();
        for (r, &(x, a, b)) in runs.iter().enumerate() {
            let rt = parts.find(id0 + r);
            if parts.plate[rt] { continue; }
            let i = *idx.entry(rt).or_insert_with(|| { roots.push((rt, Sum { a: 0.0, x: 0.0, y: 0.0, lo: [1e9; 2], hi: [-1e9; 2] })); roots.len() - 1 });
            let e = &mut roots[i].1;
            let (w, xw) = ((b - a) as f64 * h * h, vox.x(x as f64));
            e.a += w;
            e.x += w * xw;
            e.y += w * vox.y((a + b - 1) as f64 / 2.0);
            e.lo = [e.lo[0].min(xw), e.lo[1].min(vox.y(a as f64))];
            e.hi = [e.hi[0].max(xw), e.hi[1].max(vox.y((b - 1) as f64))];
        }
        let mut by_root: HashMap<usize, Vec<usize>> = HashMap::new();
        if !roots.is_empty() { for &t in &order { let r = parts.find(tips[t].run.unwrap()); by_root.entry(r).or_default().push(t); } }
        for (rt, e) in roots {
            let c = [e.x / e.a, e.y / e.a];
            let ts = by_root.entry(rt).or_default();
            if ts.is_empty() {
                // a part that hangs on no tip the check could find: nothing to share the force, so it cannot be judged
                // here. It is recorded and reported, never passed over in silence.
                let old: Vec<usize> = no_tip.keys().copied().filter(|&q| parts.find(q) == rt).collect();
                let e0 = old.iter().filter_map(|q| no_tip.remove(q)).reduce(NoTip::join).unwrap_or(NoTip { z0: zw, layers: 0, area: 0.0, c });
                no_tip.insert(rt, NoTip { layers: e0.layers + 1, area: e0.area.max(e.a), ..e0 });
                continue;
            }
            // One piece growing up from where it started (not yet joined with another): it also bends. How far its newest
            // layer may reach sideways past the nearest tip is limited by how thick it is there.
            let solo = !parts.joined[rt];
            let width = h.max(e.a / (e.hi[0] - e.lo[0] + h).hypot(e.hi[1] - e.lo[1] + h));
            let force = e.a * p.peel_factor;
            let (mut u, mut s, mut lim, mut worst) = (0.0, 0.0, 0.0, [0.0; 2]);
            for _ in 0..if fix { 6 } else { 1 } {
                let xy: Vec<V2> = ts.iter().map(|&t| [tips[t].pos[0], tips[t].pos[1]]).collect();
                let f = tip_share(&xy, c, force, p.radius);
                let w = argmin(f.iter().map(|x| -x)).unwrap();
                u = f[w] / p.area_per_point;
                worst = xy[w];
                lim = load_limit(ts.len(), p);
                s = if solo { xy.iter().map(|&q| dxy(q, c)).fold(f64::INFINITY, f64::min) / (p.slender_reach * width) } else { 0.0 };
                if u <= lim && s <= 1.0 || !fix { break; }
                // a new point on the underside of this part, as close as possible to where the force pulls (the underside of
                // this very layer counts: a nearly level patch shows up whole within one layer of this check, and a tip
                // under it holds it from its first printed layer on)
                let mut cand: Vec<(f64, f64, [i64; 3])> = parts.under[rt].iter().filter_map(|&q| {
                    let w = vox.world(q[0], q[1], q[2]);
                    if avoid.iter().any(|&v| dist2(w, v) <= p.radius * p.radius) { return None; }
                    // distance to the nearest tip that holds this part, or to any other tip (one a layer higher is not holding yet)
                    let d = xy.iter().map(|t| (w[0] - t[0]).powi(2) + (w[1] - t[1]).powi(2)).chain(tips.iter().map(|t| dist2(w, t.pos))).fold(f64::INFINITY, f64::min);
                    Some(((w[0] - c[0]).powi(2) + (w[1] - c[1]).powi(2), d, q))
                }).collect();
                cand.sort_by(|a, b| a.0.total_cmp(&b.0));
                // Among the nearest candidates that face down, the one that unloads the worst tip most. On a small piece
                // every spot can be closer than `radius` to a tip: then closer spots are taken
                let place = |gap: f64| {
                    let mut best: Option<(f64, V3, V3)> = None;
                    for &(_, _, [i, j, kc]) in cand.iter().filter(|q| q.1 > gap * gap).take(60) {
                        let Some((pos, n)) = vox.surface_at(i, j, kc) else { continue };
                        if n[2] > -p.load_facing { continue; }
                        let mut q = xy.clone();
                        q.push([pos[0], pos[1]]);
                        let m = tip_share(&q, c, force, p.radius).into_iter().fold(f64::NEG_INFINITY, f64::max);
                        if best.is_none_or(|b| m < b.0) { best = Some((m, pos, n)); }
                    }
                    best
                };
                let Some((_, pos, normal)) = place(p.radius).or_else(|| (p.load_spacing < p.radius).then(|| place(p.load_spacing)).flatten()) else { break };
                // on a part that few tips hold the point is needed like the one under an island
                let must = ts.len() <= p.load_few && u > lim;
                out.new.push(Contact { must, why: Some(if u > lim { Why::Pull } else { Why::Reach }), ..Contact::new(pos, normal, Kind::Load) });
                order.push(tips.len());
                ts.push(tips.len());
                tips.push(Tip { pos, run: Some(rt) });
            }
            out.layers_over += (u > lim) as usize;
            if s > out.reach_max { out.reach_max = s; out.reach_at = Some(rnd3([c[0], c[1], zw], 1)); }
            if u / lim > r_max {
                r_max = u / lim;
                (out.max, out.limit, out.tips) = (u, lim, ts.len());
                out.at = Some(rnd3([worst[0], worst[1], zw], 1));
            }
        }
        prev = Some(lab);
    });
    out.excess = (out.max - out.limit).max(0.0);
    out.blind = no_tip.values().filter(|e| e.layers as f64 * h >= p.load_blind_h)
        .map(|e| Blind { at: rnd3([e.c[0], e.c[1], e.z0], 1), height: rnd(e.layers as f64 * h, 1), area: rnd(e.area, 1) }).collect();
    out.blind.sort_by(|a, b| b.height.total_cmp(&a.height));
    out.limbs = slack.into_values().collect();
    out.limbs.sort_by(|a, b| b.ratio.total_cmp(&a.ratio));
    out
}

/// How many contact points are missing to hold the largest layers against the peel force: every layer needs at least
/// area / area_per_point points at or below it. A model that stands on the plate is held by the plate.
pub fn force_deficit(z: &mut [f64], l: &Layers, p: &Params) -> usize {
    let at = |k: usize| l.z0 + k as f64 * l.h;
    if l.areas.iter().position(|&a| a > 0.0).is_none_or(|k| at(k) <= p.plate_tol) { return 0; }
    z.sort_by(f64::total_cmp);
    l.areas.iter().enumerate().map(|(k, a)| ((a / p.area_per_point).ceil() as usize).saturating_sub(z.partition_point(|&q| q <= at(k) + l.h))).max().unwrap_or(0)
}
