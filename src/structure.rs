//! Step 2: tips, branches, trunks, braces and the net on the plate for a list of contact points.
use crate::{contacts::*, geom::*, mesh::Mesh, model::*, params::Params, path::PathGrid};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::f64::consts::PI;

#[derive(Clone, Copy, PartialEq, Eq, Debug, PartialOrd, Ord)]
pub enum Part { Tips, Branches, Trunks, Pillars, Routes, Landed, Braces, Pads, Raft, Rib, Teeth }
pub const PART_NAMES: [&str; 9] = ["tips", "branches", "trunks", "pillars", "routes", "landed", "braces", "pads", "raft"];

/// A cone from p0 (radius r0) to p1 (radius r1). Raft: a flat bar with half width r0 and height r1.
/// Rib: a wall panel over the line p0-p1 with heights r0 and r1.
#[derive(Clone, Copy, Debug)]
pub struct Prim { pub p0: V3, pub p1: V3, pub r0: f64, pub r1: f64, pub part: Part }

/// What became of a contact point.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Fate {
    Trunk(usize),
    Pillar,
    Path,
    /// Its strut (or pin) stands on the model, or a strut goes at a slant to the plate.
    Landed,
    Tooth,
    Unrouted,
    /// The only landing spots are in plain sight.
    OutVisible,
    /// The gap is too narrow to ever cut a support out again.
    OutNarrow,
    /// Deep in a hole, where a cutter does not reach.
    OutHole,
}
impl Fate {
    pub fn supported(self) -> bool { !matches!(self, Fate::Unrouted | Fate::OutVisible | Fate::OutNarrow | Fate::OutHole) }
}

#[derive(Clone, Debug)]
pub struct Trunk { pub xy: V2, pub height: f64, pub tips: usize, pub d: f64 }

#[derive(Clone, Default, Debug)]
pub struct Stats {
    pub contacts: usize, pub trunks: usize, pub pillars: usize, pub unrouted: usize,
    pub left_visible: usize, pub left_narrow: usize, pub left_hole: usize,
    pub landed: usize, pub pins: usize, pub enclosed: usize, pub bent: usize, pub paths: usize,
    pub braces: usize, pub legs: usize, pub props: usize, pub tip_fallback: usize, pub tip_touch: usize, pub tip_blocked: usize,
    /// mm3 by part, in the order of PART_NAMES, then walls.
    pub volume: Vec<(&'static str, f64)>,
    pub volume_cm3: f64,
    pub path_d: Vec<f64>,
    pub walls: usize, pub teeth: usize, pub replaced: usize,
}
impl Stats { pub fn left_out(&self) -> usize { self.left_visible + self.left_narrow + self.left_hole } }

#[derive(Clone, Default)]
pub struct Structure { pub prims: Vec<Prim>, pub fate: Vec<Fate>, pub trunks: Vec<Trunk>, pub stats: Stats }

pub type Log<'a> = &'a (dyn Fn(&str) + Sync);

const DOWN: V3 = [0.0, 0.0, -1.0];

/// Diameter of a branch of length l where it leaves the trunk; d = its diameter at the tip end.
fn root_d(l: f64, d: f64, p: &Params) -> f64 { d.max(l / p.branch_slender).min(d.max(p.branch_d_max)) }

/// Same order of additions as numpy, so that ties between equally good trunks fall the same way.
fn sum8(v: &[f64]) -> f64 {
    if v.len() < 8 { return v.iter().sum(); }
    let mut r = [0.0; 8];
    let c = v.chunks_exact(8);
    let rest = c.remainder();
    for q in c { for k in 0..8 { r[k] += q[k]; } }
    ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7])) + rest.iter().sum::<f64>()
}

struct Tip { head: V3, dir: V3, /// Something was in the way of every direction tried.
    touch: bool, fallback: bool, /// Free length in front of the contact if even a short tip would go through something.
    blocked: Option<f64> }

/// A direction for the tip that leaves the surface and has clearance at its end.
fn place_tip(c: &Contact, p: &Params, col: &Collision, fine: &Collision) -> Tip {
    let (pos, nor) = (c.pos, c.normal);
    // the whole tip, not only its end: beyond the first mm it must not touch the model a second time
    let free = |t: V3, l: f64| arange(1.0, l + 1e-6, 0.25).into_iter().all(|s| {
        let (q, r) = (add(pos, mul(t, s)), (p.tip_d + (p.tip_base_d - p.tip_d) * s / l) / 2.0);
        col.sdf(q) >= r + 0.1 && fine.sdf(q) >= r + 0.05
    });
    // second choice: the side of the tip may graze the model, but its core must stay outside
    let core = |t: V3, l: f64| arange(1.0, l + 1e-6, 0.1).into_iter().all(|s| fine.sdf(add(pos, mul(t, s))) >= 0.15);
    let end_ok = |h: V3| col.sdf(h) >= p.clearance && h[2] > 0.5;
    let ways = [(0.8, 1.0), (0.3, 1.0), (2.0, 1.0), (0.8, 1.8), (0.0, 1.8)].map(|(w, k)| (unit(add(nor, mul(DOWN, w))), p.tip_len * k));
    let tip = |dir: V3, l: f64, touch: bool| Tip { head: add(pos, mul(dir, l)), dir, touch, fallback: false, blocked: None };
    for (t, l) in ways { if end_ok(add(pos, mul(t, l))) && free(t, l) { return tip(t, l, false); } }
    for a in 0..8 {                                     // turned aside, away from what is in the way
        let a = a as f64 * PI / 4.0;
        let t = unit(add(add(nor, mul(DOWN, 0.8)), [0.7 * a.cos(), 0.7 * a.sin(), 0.0]));
        if dot(t, nor) >= 0.5 && t[2] < -0.5 && end_ok(add(pos, mul(t, p.tip_len))) && free(t, p.tip_len) { return tip(t, p.tip_len, false); }
    }
    for (t, l) in ways { if end_ok(add(pos, mul(t, l))) && core(t, l) { return tip(t, l, true); } }
    let mut r = Tip { fallback: true, ..tip(nor, p.tip_len, true) };        // no clear direction: straight along the normal
    if !core(nor, p.tip_len) {
        // Something is in the way of every tip (a strand of hair close below another one): a straight support would go
        // right through it. Such a point only gets a path around, a short strut inside the gap, or nothing.
        let mut best: Option<(f64, V3)> = None;
        for w in [0.0, 0.3, 0.8, 2.0] {
            let t = unit(add(nor, mul(DOWN, w)));
            let g = arange(0.3, 12.0, 0.05).into_iter().find(|&s| fine.sdf(add(pos, mul(t, s))) <= 0.0).unwrap_or(99.0);
            if best.is_none_or(|b| g > b.0 + 0.05) { best = Some((g, t)); }
        }
        let (room, dir) = best.unwrap();
        r.dir = dir;
        r.head = add(pos, mul(dir, p.tip_len.min(room / 2.0)));
        r.blocked = Some(room);
    }
    r
}

struct Landing { end: V3, dir: V3, exposure: f64, on_plate: bool }

/// Shortest clear strut from `head` down onto the model (or the plate), a hidden spot preferred.
fn land(col: &Collision, head: V3, p: &Params, dirs: &[V3]) -> Option<Landing> {
    let steps = arange(0.25, p.land_reach + 1e-6, 0.25);
    let r = p.land_d / 2.0;
    let mut best: Vec<(f64, usize, bool)> = vec![];
    for (k, &d) in dirs.iter().enumerate().filter(|(_, d)| d[2] <= -p.land_angle.to_radians().sin()) {
        let mut sd = vec![];
        let Some((l, hit)) = steps.iter().find_map(|&t| {
            let q = add(head, mul(d, t));
            sd.push(col.sdf(q));
            let hit = *sd.last().unwrap() <= 0.05;
            (hit || q[2] <= p.pad_h).then_some((t, hit))
        }) else { continue };
        if l < 0.75 || steps.iter().zip(&sd).any(|(&t, &s)| t >= 1.0 && t <= l - 1.0 && s < r + 0.05) { continue; }
        best.push((l, k, hit));
    }
    best.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let around = sphere_dirs(300);
    best.iter().take(8).map(|&(l, k, hit)| {
        let end = add(head, mul(dirs[k], l));
        let exposure = if hit { col.exposure(end, col.normal(end), &around, 80.0) } else { 0.0 };
        (l + 40.0 * exposure, Landing { end, dir: dirs[k], exposure, on_plate: !hit })
    }).fold(None::<(f64, Landing)>, |a, b| if a.as_ref().is_none_or(|a| b.0 < a.0) { Some(b) } else { a }).map(|x| x.1)
}

/// How a tip hangs on a trunk: height of the joint, branch diameter, how far it drops straight down first.
#[derive(Clone, Copy)]
struct Link { z: f64, d: f64, drop: f64 }

struct TrunkPlan { site: usize, tips: Vec<usize>, height: f64, d: f64 }

#[derive(Default)]
struct Out { prims: Vec<Prim>, vol: [f64; 9], feet: Vec<V2> }
impl Out {
    fn add(&mut self, p0: V3, p1: V3, r0: f64, r1: f64, part: Part) {
        self.prims.push(Prim { p0, p1, r0, r1, part });
        let l = dist(p0, p1);
        self.vol[part as usize] += if part == Part::Raft { l * 2.0 * r0 * r1 } else { PI * l / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1) };
    }
    /// A round pad on the plate, narrower at the bottom.
    fn pad(&mut self, q: V2, r: f64, p: &Params) {
        self.add([q[0], q[1], 0.0], [q[0], q[1], p.pad_h], r - p.pad_lip, r, Part::Pads);
        self.feet.push(q);
    }
}

pub fn build_structure(model: &Model, contacts: &[Contact], p: &Params, log: Log) -> Structure {
    let n = contacts.len();
    if n == 0 { return Structure { stats: Stats { volume: PART_NAMES.map(|k| (k, 0.0)).to_vec(), ..Default::default() }, ..Default::default() }; }
    let col = &*model.near(p.coarse);
    let fine = &*model.near(p.fine);                    // strands thinner than a cell of the coarse grid must not be missed
    let tips: Vec<Tip> = contacts.par_iter().map(|c| place_tip(c, p, col, fine)).collect();
    let mut heads: Vec<V3> = tips.iter().map(|t| t.head).collect();
    let mut dirs: Vec<V3> = tips.iter().map(|t| t.dir).collect();
    let pos: Vec<V3> = contacts.iter().map(|c| c.pos).collect();
    let must = |j: usize| contacts[j].kind == Kind::Island || contacts[j].must;

    // --- free columns below the heads
    let fh_p = col.free_height(p.pillar_d / 2.0 + p.clearance);
    let fh_t = col.free_height(p.trunk_d_max / 2.0 + p.clearance);
    let thick: Vec<f64> = heads.iter().map(|h| p.pillar_d.max(h[2] / p.slender).min(p.trunk_d_max)).collect();   // pillar diameter by height
    let col_free: Vec<bool> = (0..n).map(|j| (if thick[j] > p.pillar_d { &fh_t } else { &fh_p }).at(xy(heads[j])) >= heads[j][2] - 0.3).collect();
    // inside a closed cavity (only a drain hole leads out) a support has to stay inside: it stands on the cavity floor
    let enclosed: Vec<bool> = heads.par_iter().map(|&h| col.openness(h, 80.0) < p.enclosed_max).collect();
    let stay: Vec<bool> = (0..n).map(|j| enclosed[j] || tips[j].blocked.is_some()).collect();
    let mut fate: Vec<Option<Fate>> = (0..n).map(|j| {
        if stay[j] { Some(Fate::Unrouted) } else if heads[j][2] <= p.low_z && col_free[j] { Some(Fate::Pillar) } else { None }
    }).collect();

    // --- places for trunks on a grid
    let reach = p.relax.iter().map(|r| r.0).fold(p.branch_reach, f64::max);
    let line = |k: usize| {
        let (a, b) = pos.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |m, q| (m.0.min(q[k]), m.1.max(q[k])));
        arange(a - reach, b + reach + 1e-6, p.grid_step)
    };
    let fh_foot = col.free_height((p.trunk_d_max + p.foot_d - p.trunk_d) / 2.0 + p.clearance);          // room for the widest foot
    let ys = line(1);
    let (sites, site_free): (Vec<V2>, Vec<f64>) = line(0).iter().flat_map(|&x| ys.iter().map(move |&y| [x, y]))
        .map(|c| (c, fh_t.at(c))).filter(|&(c, f)| f > 6.0 && fh_foot.at(c) > p.pad_h + p.foot_h + 1.0).unzip();
    let trunk_area = PI * (p.trunk_d / 2.0).powi(2);
    let foot_extra = PI * p.foot_h / 3.0 * ((p.foot_d / 2.0).powi(2) + (p.foot_d / 2.0) * (p.trunk_d / 2.0) + (p.trunk_d / 2.0).powi(2)) - trunk_area * p.foot_h;

    // --- greedy: again and again the trunk that carries the most tips for its volume
    let mut chosen: Vec<usize> = vec![];
    let mut trunk_at: HashMap<usize, usize> = HashMap::new();       // site -> trunk
    let mut link: HashMap<(usize, usize), Link> = HashMap::new();   // (site, tip)
    let drop_free: Vec<f64> = heads.par_iter().map(|&h| col.free_drop(h, p.clearance + p.relax_branch_d / 2.0)).collect();
    let mut passes = vec![(p.branch_reach, p.branch_angle, 2, p.branch_d, &[0.0][..])];
    for &(r, a) in &p.relax { passes.push((r, a, 1, p.relax_branch_d, &[0.0, 6.0, 12.0, 20.0, 30.0, 45.0])); }
    for (reach, angle, min_group, bd, drops) in passes {
        let tan = angle.to_radians().tan();
        let area = PI * (bd / 2.0).powi(2);
        for &drop in drops {
            let todo: Vec<usize> = (0..n).filter(|&j| fate[j].is_none() && drop_free[j] >= drop).collect();
            if todo.is_empty() { continue; }
            let from = |j: usize| -> V3 { [heads[j][0], heads[j][1], heads[j][2] - drop] };
            // per site: the tips a straight branch can reach, and the height where it leaves the trunk
            let feas: Vec<Vec<(usize, f64)>> = sites.par_iter().zip(&site_free).map(|(&c, &f)| todo.iter().filter_map(|&j| {
                let q = from(j);
                let d = dxy(xy(q), c);
                let z = q[2] - d * tan;
                (d <= reach && z >= 2.0 && z <= f - 1.0 && col.clear([c[0], c[1], z], q, p.clearance + bd / 2.0, 1.2, 40)).then_some((j, z))
            }).collect()).collect();
            log(&format!("  pass reach {reach:.0} angle {angle:.0} drop {drop:.0}: {} tips, {} feasible pairs", todo.len(), feas.iter().map(Vec::len).sum::<usize>()));
            for &s in &chosen { for &(j, z) in &feas[s] { link.entry((s, j)).or_insert(Link { z, d: bd, drop }); } }
            loop {
                let scores: Vec<Option<f64>> = feas.par_iter().enumerate().map(|(s, list)| {
                    let old = trunk_at.contains_key(&s);        // trunks that already exist are free to reuse
                    let (mut v, mut top) = (vec![], f64::NEG_INFINITY);
                    for &(j, z) in list {
                        // a new trunk only for tips close to it
                        if fate[j].is_some() || !old && dxy(xy(heads[j]), sites[s]) > p.branch_reach { continue; }
                        let l = dist(from(j), [sites[s][0], sites[s][1], z]);
                        let dr = root_d(l, bd, p);              // branches are thicker at the trunk the longer they are
                        v.push(PI / 12.0 * l * (dr * dr + dr * bd + bd * bd));
                        top = top.max(z);
                    }
                    let k = v.len() as f64;
                    if v.is_empty() || v.len() < min_group && !old { return None; }
                    Some(k / (sum8(&v) + area * drop * k + if old { 0.0 } else { trunk_area * top + foot_extra }))
                }).collect();
                let Some(s) = argmin(scores.iter().map(|x| x.map_or(f64::INFINITY, |x| -x))).filter(|&s| scores[s].is_some()) else { break };
                let t = *trunk_at.entry(s).or_insert_with(|| { chosen.push(s); chosen.len() - 1 });
                for &(j, z) in &feas[s] {
                    link.entry((s, j)).or_insert(Link { z, d: bd, drop });
                    fate[j].get_or_insert(Fate::Trunk(t));
                }
            }
        }
    }
    // --- every tip to the chosen trunk with the shortest branch
    for j in 0..n {
        if !matches!(fate[j], Some(Fate::Trunk(_))) { continue; }
        let best = argmin(chosen.iter().map(|&s| link.get(&(s, j)).map_or(f64::INFINITY, |l| dxy(xy(heads[j]), sites[s]) + l.drop)));
        if let Some(t) = best { fate[j] = Some(Fate::Trunk(t)); }
    }
    // --- leftovers: own pillar if the column below is free, else one bend (tip -> waypoint -> trunk)
    let mut bend: HashMap<usize, V3> = HashMap::new();
    let (r_reach, r_angle) = *p.relax.last().unwrap_or(&(p.branch_reach, p.branch_angle));
    let r_tan = r_angle.to_radians().tan();
    let clr_b = p.clearance + p.relax_branch_d / 2.0;
    let way_dirs: Vec<V3> = sphere_dirs(3000).into_iter().filter(|d| d[2] <= -r_angle.to_radians().sin()).collect();
    for j in 0..n {
        if fate[j].is_some() { continue; }
        if col_free[j] { fate[j] = Some(Fate::Pillar); continue; }
        let mut rng = Rng(j as u64);
        let ways: Vec<V3> = way_dirs.iter().map(|&d| add(heads[j], mul(d, 3.0 + 27.0 * rng.next())))
            .filter(|&w| w[2] > 3.0 && col.sdf(w) >= clr_b && col.clear(w, heads[j], clr_b, 1.2, 40)).collect();
        let try_site = |s: usize| ways.iter().filter_map(|&w| {
            let c = sites[s];
            let d = dxy(xy(w), c);
            let a = [c[0], c[1], w[2] - d * r_tan];
            (d <= r_reach && a[2] >= 2.0 && a[2] <= site_free[s] - 1.0 && col.clear(a, w, clr_b, 0.0, 40)).then(|| (dist(w, heads[j]) + dist(w, a), w, s, a[2]))
        }).min_by(|a, b| a.0.total_cmp(&b.0));
        let pick = |l: Vec<usize>| l.into_par_iter().filter_map(try_site).min_by(|a, b| a.0.total_cmp(&b.0).then(a.2.cmp(&b.2)));
        fate[j] = Some(match pick(chosen.clone()).or_else(|| pick((0..sites.len()).collect())) {       // existing trunks first, then any free column
            None => Fate::Unrouted,
            Some((_, w, s, z)) => {
                let t = *trunk_at.entry(s).or_insert_with(|| { chosen.push(s); chosen.len() - 1 });
                link.insert((s, j), Link { z, d: p.relax_branch_d, drop: 0.0 });
                bend.insert(j, w);
                Fate::Trunk(t)
            }
        });
    }
    let mut fate: Vec<Fate> = fate.into_iter().map(Option::unwrap).collect();
    // --- trunk sizes
    let plans: Vec<TrunkPlan> = chosen.iter().enumerate().filter_map(|(t, &site)| {
        let tips: Vec<usize> = (0..n).filter(|&j| fate[j] == Fate::Trunk(t)).collect();
        let height = tips.iter().map(|&j| link[&(site, j)].z).fold(f64::NEG_INFINITY, f64::max);
        (!tips.is_empty()).then(|| TrunkPlan { site, tips, height, d: p.trunk_d.max(height / p.slender).min(p.trunk_d_max) })
    }).collect();
    // --- still unrouted: a path on the grid that only ever goes down until it meets a trunk, an earlier path or the plate
    let mut routes: Vec<(Vec<V3>, f64)> = vec![];
    let mut left: Vec<usize> = (0..n).filter(|&j| fate[j] == Fate::Unrouted && !enclosed[j]).collect();
    if !left.is_empty() {
        let mut g = PathGrid::new(col);
        for t in &plans { g.mark_column(sites[t.site], p.pad_h, t.height); }
        left.sort_by(|&a, &b| heads[a][2].total_cmp(&heads[b][2]));
        for j in left {
            // the tip as it is, then longer tips that reach out of a pocket
            let mut cands = if tips[j].blocked.is_some() { vec![] } else { vec![(heads[j], dirs[j])] };
            for w in [0.0, 0.5, 1.5] {
                let t = unit(add(contacts[j].normal, mul(DOWN, w)));
                for l in [5.0, 8.0, 12.0, 16.0] {
                    let h = add(pos[j], mul(t, l));
                    if h[2] > 1.0 && col.sdf(h) >= p.clearance + p.tip_base_d / 2.0 && col.clear(h, pos[j], p.clearance, 1.5, 40)
                        && fine.clear(h, pos[j], p.tip_base_d / 2.0, 1.0, 80) { cands.push((h, t)); }
                }
            }
            let found = cands.iter().find_map(|&(h, t)| [p.relax_branch_d.max(h[2] / p.slender), 2.0, p.relax_branch_d].iter()
                .find_map(|&d| Some((h, t, d, g.route(h, p.clearance + d / 2.0)?))));
            if let Some((h, t, d, path)) = found {
                heads[j] = h;
                dirs[j] = t;
                g.mark_path(&path);
                routes.push((path, d));
                fate[j] = Fate::Path;
            }
        }
    }
    // --- last resort: a short strut that stands on the model below, but only on a spot that is well hidden
    let mut landed: Vec<(usize, Landing)> = vec![];
    let mut pins: BTreeMap<usize, V3> = BTreeMap::new();
    let land_dirs = sphere_dirs(1200);
    for j in 0..n {
        if fate[j] != Fate::Unrouted { continue; }
        // how much room is there in front of the contact?
        let gap = tips[j].blocked.unwrap_or_else(|| arange(0.3, 12.0, 0.1).into_iter().find(|&s| col.sdf(add(pos[j], mul(dirs[j], s))) <= 0.05).unwrap_or(99.0));
        if gap < p.gap_min {
            if must(j) {                                // an island must be held: a pin straight across the gap
                pins.insert(j, add(pos[j], mul(dirs[j], gap)));
                fate[j] = Fate::Landed;
            } else {
                fate[j] = Fate::OutNarrow;
            }
            continue;
        }
        let Some(l) = land(col, heads[j], p, &land_dirs) else { continue };
        fate[j] = if !l.on_plate && !must(j) && col.openness(heads[j], p.land_open_reach) < p.land_open_min { Fate::OutHole }
            else if l.exposure > p.land_exposure_max && !must(j) { Fate::OutVisible }
            else { landed.push((j, l)); Fate::Landed };
    }

    // --- put it all together
    let mut o = Out::default();
    for j in 0..n {
        if !fate[j].supported() { continue; }           // no structure reaches this point: no loose tip either
        let c = &contacts[j];
        let sunk = sub(pos[j], mul(dirs[j], p.tip_sink));
        if let Some(&e) = pins.get(&j) {
            let mid = lerp(pos[j], e, 0.5);
            o.add(sunk, mid, p.tip_d / 2.0, p.land_d / 2.0, Part::Landed);
            o.add(mid, add(e, mul(dirs[j], p.tip_sink)), p.land_d / 2.0, p.land_tip_d / 2.0, Part::Landed);
            continue;
        }
        let d = c.tip_d.unwrap_or(if c.kind == Kind::Island { p.island_tip_d } else { p.tip_d });
        o.add(sunk, heads[j], d / 2.0, p.tip_base_d.max(d) / 2.0, Part::Tips);
    }
    let mut trunks = vec![];
    let mut props = 0;
    let leg_tan = p.leg_angle.to_radians().tan();
    let brace_r = p.brace_d / 2.0;
    for t in &plans {
        let [x, y] = sites[t.site];
        let foot_h = p.foot_h.min((t.height - 0.5).max(0.5));
        for &j in &t.tips {
            let Link { z, d, drop } = link[&(t.site, j)];
            let q = bend.get(&j).copied().unwrap_or([heads[j][0], heads[j][1], heads[j][2] - drop]);
            if drop > 0.0 || bend.contains_key(&j) { o.add(q, heads[j], d / 2.0, d / 2.0, Part::Branches); }
            let root = [x, y, z];
            let len = dist(q, root);
            let mut dr = root_d(len, d, p);
            while dr > d && !col.taper_clear(root, q, dr / 2.0, d / 2.0, p.clearance, 1.2, 24) { dr = d.max(dr - 0.25); }   // as thick as fits
            o.add(root, q, dr / 2.0, d / 2.0, Part::Branches);
            // too long to be made thick enough: a prop from lower down on the trunk makes a triangle of it
            if len > p.branch_slender * p.branch_d_max {
                for f in [0.6, 0.5, 0.75] {
                    let m = lerp(root, q, f);
                    let a = [x, y, (p.pad_h + foot_h + 1.0).max(m[2] - dxy(xy(m), [x, y]) * leg_tan)];
                    if a[2] <= z - 3.0 && col.clear(a, m, p.clearance + brace_r, 0.0, 40) {
                        o.add(a, m, brace_r, brace_r, Part::Braces);
                        props += 1;
                        break;
                    }
                }
            }
        }
        let foot_r = (t.d + p.foot_d - p.trunk_d) / 2.0;
        o.add([x, y, p.pad_h], [x, y, p.pad_h + foot_h], foot_r, t.d / 2.0, Part::Trunks);
        o.add([x, y, p.pad_h + foot_h], [x, y, t.height + 0.3], t.d / 2.0, t.d.min(p.trunk_top_d) / 2.0, Part::Trunks);
        o.pad([x, y], foot_r + 1.0, p);
        trunks.push(Trunk { xy: [x, y], height: t.height, tips: t.tips.len(), d: t.d });
    }
    for j in 0..n {
        if fate[j] != Fate::Pillar { continue; }
        let h = heads[j];
        o.add([h[0], h[1], p.pad_h], h, thick[j] / 2.0, thick[j] / 2.0, Part::Pillars);
        o.pad(xy(h), thick[j] / 2.0 + 1.2, p);
    }
    for (path, d) in &routes {
        for w in path.windows(2) { o.add(w[1], w[0], d / 2.0, d / 2.0, Part::Routes); }
        let e = path[path.len() - 1];
        if e[2] <= p.pad_h + 1.5 { o.pad(xy(e), d / 2.0 + 2.0, p); }         // the path went all the way to the plate
    }
    for (j, l) in &landed {
        let (h, r) = (heads[*j], p.land_d / 2.0);
        if l.on_plate {
            o.add(h, l.end, r, r, Part::Landed);
            o.pad(xy(l.end), r + 1.5, p);
        } else {
            let neck = sub(l.end, mul(l.dir, 1.5f64.min(dist(l.end, h) / 2.0)));
            o.add(h, neck, r, r, Part::Landed);
            o.add(neck, add(l.end, mul(l.dir, p.tip_sink)), r, p.land_tip_d / 2.0, Part::Landed);
        }
    }
    let (braces, legs) = brace(&trunks, col, p, &mut o);
    raft(p, &mut o);

    let count = |f: Fate| fate.iter().filter(|&&x| x == f).count();
    let volume: Vec<_> = PART_NAMES.iter().zip(o.vol).map(|(&k, v)| (k, rnd(v, 1))).collect();
    let stats = Stats {
        contacts: n, trunks: trunks.len(), pillars: count(Fate::Pillar), unrouted: count(Fate::Unrouted),
        left_visible: count(Fate::OutVisible), left_narrow: count(Fate::OutNarrow), left_hole: count(Fate::OutHole),
        landed: count(Fate::Landed), pins: pins.len(), enclosed: enclosed.iter().filter(|&&e| e).count(), bent: bend.len(),
        paths: routes.len(), braces, legs, props,
        tip_fallback: tips.iter().filter(|t| t.fallback).count(), tip_touch: tips.iter().filter(|t| t.touch).count(),
        tip_blocked: tips.iter().filter(|t| t.blocked.is_some()).count(),
        volume, volume_cm3: rnd(o.vol.iter().sum::<f64>() / 1000.0, 2), path_d: routes.iter().map(|r| rnd(r.1, 1)).collect(),
        ..Default::default()
    };
    log(&format!("  structure: {} trunks, {} own pillars, {} by path, {} on the model, {} left out, {} unrouted, {} braces",
        stats.trunks, stats.pillars, stats.paths, stats.landed, stats.left_out(), stats.unrouted, braces));
    Structure { prims: o.prims, fate, trunks, stats }
}

/// Diagonal braces between neighbouring trunks (each one grows out of a trunk, so it needs no support), and two legs
/// for a trunk with no neighbour to lean on. A trunk alone is a pole on one foot and the branches pull at it from the
/// side; braces make triangles of them. Returns the number of braces and legs.
fn brace(trunks: &[Trunk], col: &Collision, p: &Params, o: &mut Out) -> (usize, usize) {
    let tk: Vec<&Trunk> = trunks.iter().filter(|t| t.height >= p.brace_min_h).collect();
    let (tan, r) = (p.brace_angle.to_radians().tan(), p.brace_d / 2.0);
    let clear = |a: V3, b: V3| col.clear(a, b, p.clearance + r, 0.0, 40);
    let mut done = BTreeSet::new();
    let mut braced = vec![false; tk.len()];
    let (mut braces, mut legs) = (0, 0);
    for ia in 0..tk.len() {
        let mut near: Vec<(f64, usize)> = (0..tk.len()).filter(|&i| i != ia).map(|i| (dxy(tk[ia].xy, tk[i].xy), i)).collect();
        near.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        for &(d, ib) in near.iter().take(2) {
            if d > p.brace_span || !done.insert((ia.min(ib), ia.max(ib))) { continue; }
            let (mut z, mut flip) = (p.brace_first, false);
            while z <= tk[ia].height.max(tk[ib].height) - 3.0 {
                for (lo, hi) in if flip { [(ib, ia), (ia, ib)] } else { [(ia, ib), (ib, ia)] } {
                    let z1 = z + d * tan;
                    if z > tk[lo].height - 3.0 || z1 > tk[hi].height - 3.0 { continue; }
                    let (a, b) = ([tk[lo].xy[0], tk[lo].xy[1], z], [tk[hi].xy[0], tk[hi].xy[1], z1]);
                    if clear(a, b) {
                        o.add(a, b, r, r, Part::Braces);
                        braces += 1;
                        braced[ia] = true;
                        braced[ib] = true;
                        break;
                    }
                }
                z += p.brace_step;
                flip = !flip;
            }
        }
    }
    let leg_tan = p.leg_angle.to_radians().tan();
    for (t, _) in tk.iter().zip(&braced).filter(|(t, &b)| !b && t.height >= p.leg_min_h) {
        let zt = (0.6 * t.height).min(35.0);
        let mut got: Vec<V2> = vec![];
        for i in 0..12 {
            let a = i as f64 * PI / 6.0;
            let v = [a.cos(), a.sin()];
            if got.iter().any(|g| v[0] * g[0] + v[1] * g[1] > 0.3) { continue; }        // legs point apart, at least about 70 deg
            let l = (zt - p.pad_h) / leg_tan;
            let f = [t.xy[0] + v[0] * l, t.xy[1] + v[1] * l];
            let (a, b) = ([f[0], f[1], p.pad_h], [t.xy[0], t.xy[1], zt]);
            if clear(a, b) && col.sdf(add(a, [0.0, 0.0, 1.0])) >= p.clearance + r + 1.5 {
                o.add(a, b, r, r, Part::Braces);
                o.pad(f, r + 1.5, p);
                got.push(v);
                legs += 1;
                if got.len() == 2 { break; }
            }
        }
    }
    (braces, legs)
}

/// Flat bars on the plate tie all feet into one net, so the whole base comes off the plate in one piece.
fn raft(p: &Params, o: &mut Out) {
    let f = o.feet.clone();
    if f.len() < 2 { return; }
    let mut links = BTreeSet::new();
    let mut inside = vec![false; f.len()];
    inside[0] = true;
    let mut near: Vec<(f64, usize)> = f.iter().map(|&q| (dxy(q, f[0]), 0)).collect();
    for _ in 1..f.len() {                               // minimum spanning tree: nothing is left loose
        let k = argmin((0..f.len()).map(|i| if inside[i] { f64::INFINITY } else { near[i].0 })).unwrap();
        links.insert((near[k].1.min(k), near[k].1.max(k)));
        inside[k] = true;
        for i in 0..f.len() { let d = dxy(f[i], f[k]); if d < near[i].0 { near[i] = (d, k); } }
    }
    for i in 0..f.len() {                               // plus the nearest neighbours: a net instead of a chain
        let mut d: Vec<(f64, usize)> = (0..f.len()).map(|j| (dxy(f[i], f[j]), j)).collect();
        d.sort_by(|a, b| a.0.total_cmp(&b.0));
        for &(l, j) in d.iter().skip(1).take(p.raft_links) { if l > 0.5 { links.insert((i.min(j), i.max(j))); } }
    }
    for (i, j) in links { o.add([f[i][0], f[i][1], 0.0], [f[j][0], f[j][1], 0.0], p.raft_w / 2.0, p.pad_h, Part::Raft); }
}

/// Closed solids for all parts in one mesh; they overlap, solid_union() or the slicer joins them.
pub fn prims_to_mesh(prims: &[Prim], p: &Params) -> Mesh {
    const SEG: usize = 10;
    const BOX: [[u32; 3]; 12] = [[0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7], [0, 1, 5], [0, 5, 4], [1, 2, 6], [1, 6, 5], [2, 3, 7], [2, 7, 6], [3, 0, 4], [3, 4, 7]];
    let mut m = Mesh::default();
    for q in prims {
        let l = dist(q.p0, q.p1);
        if l < 1e-6 { continue; }
        let ax = mul(sub(q.p1, q.p0), 1.0 / l);
        let off = m.v.len() as u32;
        if matches!(q.part, Part::Raft | Part::Rib) {
            let side = { let h = unit([ax[0], ax[1], 0.0]); [-h[1], h[0], 0.0] };
            // half width at the bottom and at the top, height at both ends; a bar on the plate is narrower at the bottom
            let (wb, wt, h0, h1) = if q.part == Part::Raft { ((q.r0 - p.pad_lip).max(0.3), q.r0, q.r1, q.r1) } else { (p.rib_t / 2.0, p.rib_t / 2.0, q.r0, q.r1) };
            for (w, h0, h1) in [(wb, 0.0, 0.0), (wt, h0, h1)] {
                for (e, s, h) in [(q.p0, -w, h0), (q.p1, -w, h1), (q.p1, w, h1), (q.p0, w, h0)] { m.v.push(add(add(e, mul(side, s)), [0.0, 0.0, h])); }
            }
            m.f.extend(BOX.iter().map(|f| f.map(|i| i + off)));
            continue;
        }
        let e1 = unit(cross(ax, if ax[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }));
        let e2 = cross(ax, e1);
        for (e, r) in [(q.p0, q.r0), (q.p1, q.r1)] {
            for i in 0..SEG { let a = 2.0 * PI * i as f64 / SEG as f64; m.v.push(add(e, add(mul(e1, a.cos() * r), mul(e2, a.sin() * r)))); }
        }
        m.v.extend([q.p0, q.p1]);
        let s = SEG as u32;
        for i in 0..s {
            let j = (i + 1) % s;
            m.f.extend([[i, j, s + i], [j, s + j, s + i], [2 * s, j, i], [2 * s + 1, s + i, s + j]].map(|f| f.map(|k| k + off)));
        }
    }
    m
}
