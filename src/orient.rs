//! Which direction of the model should point up?
//!
//! Only the up direction matters for supports; turning about the vertical axis only moves the model on the plate. The
//! cost is not smooth (a small turn can make a whole face need supports or not), so no gradients are used:
//!   1. coarse: directions spread evenly over the sphere, each scored with quick estimates on a coarse copy;
//!   2. local: steps of 4, 2, 1 deg around the best few directions, as long as the score gets better;
//!   3. full (by the caller): generate supports for the best ones and compare the real results with full_rank().
use crate::{geom::*, mesh::Mesh, model::Vis, params::Params, sdf::*, structure::Log};
use rayon::prelude::*;

/// What the estimates measure; each is divided by its median over all directions and multiplied by its weight.
pub const MEASURES: [&str; 6] = [
    "visible",  // like support, weighted by how visible each face is
    "support",  // area of faces that need supports (facing down, flatter than self_angle)
    "volume",   // projected area of those faces x their height above the plate
    "islands",  // lowest points that start in mid-air
    "layer",    // largest layer area (peel force)
    "height",   // model height (print time)
];
pub const WEIGHTS: [f64; 6] = [3.0, 1.0, 1.0, 0.5, 0.5, 0.3];
const LAYER: usize = 4;
type Score = [f64; 6];

/// Rotation that turns direction d into +z.
pub fn rot_to_z(d: V3) -> M3 {
    let d = unit(d);
    let ax = cross(d, [0.0, 0.0, 1.0]);
    let s = norm(ax);
    if s < 1e-9 { return if d[2] > 0.0 { IDENTITY } else { [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]] }; }
    let [x, y, z] = mul(ax, 1.0 / s);
    let k = [[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]];
    let kk = mat_mul(&k, &k);
    std::array::from_fn(|i| std::array::from_fn(|j| IDENTITY[i][j] + s * k[i][j] + (1.0 - d[2]) * kk[i][j]))
}
pub fn rot_z(a: f64) -> M3 { let (s, c) = a.sin_cos(); [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]] }

/// Turn about z so that the longest extent runs along x (fits the plate best).
fn flat_on_plate(w: &[V3]) -> M3 {
    let p: Vec<V2> = w.iter().step_by((w.len() / 20000).max(1)).map(|&q| xy(q)).collect();
    let a = main_axis(&p);
    rot_z(-a[1].atan2(a[0]))
}

/// A model turned for printing: a point p of the original sits at rot * p + (0, 0, up).
#[derive(Clone)]
pub struct Placed { pub mesh: Mesh, pub rot: M3, pub up: f64 }
impl Placed {
    /// Direction d up, longest extent along x, lowest point at z = lift.
    pub fn new(m: &Mesh, d: V3, lift: f64) -> Placed {
        let r = rot_to_z(d);
        let r = mat_mul(&flat_on_plate(&m.v.iter().map(|&p| mat_vec(&r, p)).collect::<Vec<_>>()), &r);
        let mut v: Vec<V3> = m.v.iter().map(|&p| mat_vec(&r, p)).collect();
        let up = lift - v.iter().map(|p| p[2]).fold(f64::INFINITY, f64::min);
        for p in &mut v { p[2] += up; }
        Placed { mesh: Mesh { v, f: m.f.clone() }, rot: r, up }
    }
    /// A visibility function of the original, for points and normals of the turned model.
    pub fn vis<'a>(&'a self, vis: &'a Vis<'a>) -> impl Fn(V3, V3) -> f64 + Sync + 'a {
        move |c, n| vis(tmat_vec(&self.rot, [c[0], c[1], c[2] - self.up]), tmat_vec(&self.rot, n))
    }
}

/// A coarse copy of the model and solid sample points: everything the quick estimates need.
struct Coarse { m: Mesh, area: Vec<f64>, nor: Vec<V3>, cen: Vec<V3>, vis: Vec<f64>, edges: Vec<(u32, u32)>, inner: Vec<V3> }

impl Coarse {
    fn new(mesh: &Mesh, h: f64, vis: &Vis) -> Coarse {
        let m = Sdf::build(mesh, h, 2.0, [0.0; 3]).surface([0.0; 3]);
        let t: Vec<[V3; 3]> = m.f.iter().map(|&f| m.corners(f)).collect();
        let cr: Vec<V3> = t.iter().map(|t| cross(sub(t[1], t[0]), sub(t[2], t[0]))).collect();
        let nor: Vec<V3> = cr.iter().map(|&c| mul(c, 1.0 / norm(c).max(1e-12))).collect();
        let cen: Vec<V3> = t.iter().map(|t| mul(add(add(t[0], t[1]), t[2]), 1.0 / 3.0)).collect();
        let mut edges: Vec<(u32, u32)> = m.f.iter().flat_map(|f| [(f[0], f[1]), (f[1], f[2]), (f[2], f[0])]).filter(|e| e.0 < e.1).collect();
        edges.sort_unstable();
        let v = Vox::new(mesh, 1.0, 2.0, 1, [0.0; 3]);
        let mut inner = vec![];
        v.each_layer(|k, sd| for (c, &s) in sd.iter().enumerate() { if s < 0.0 { inner.push(v.world((c / v.ny) as i64, (c % v.ny) as i64, k as i64)); } });
        Coarse { vis: cen.par_iter().zip(&nor).map(|(&c, &n)| vis(c, n).clamp(0.0, 1.0)).collect(), area: cr.iter().map(|&c| norm(c) / 2.0).collect(), nor, cen, edges, inner, m }
    }

    fn score(&self, d: V3, p: &Params) -> Score {
        let hv: Vec<f64> = self.m.v.iter().map(|&q| dot(q, d)).collect();
        let (base, top) = hv.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |m, &x| (m.0.min(x), m.1.max(x)));
        let steep = -p.self_angle.to_radians().cos();
        let mut s = [0.0; 6];
        for i in 0..self.area.len() {
            let nd = dot(self.nor[i], d);
            if nd >= steep { continue; }
            s[0] += self.area[i] * self.vis[i];
            s[1] += self.area[i];
            s[2] += self.area[i] * -nd * (dot(self.cen[i], d) - base);
        }
        let mut lowest = vec![true; hv.len()];
        for &(a, b) in &self.edges {
            let (a, b) = (a as usize, b as usize);
            if hv[b] <= hv[a] + 1e-6 { lowest[a] = false; }
            if hv[a] <= hv[b] + 1e-6 { lowest[b] = false; }
        }
        s[3] = lowest.iter().filter(|&&l| l).count() as f64;
        let hp: Vec<f64> = self.inner.iter().map(|&q| dot(q, d)).collect();
        let lo = hp.iter().copied().fold(f64::INFINITY, f64::min);
        let mut cnt: Vec<u32> = vec![];
        for x in hp { let k = (x - lo) as usize; if k >= cnt.len() { cnt.resize(k + 1, 0); } cnt[k] += 1; }
        s[LAYER] = cnt.into_iter().max().unwrap_or(0) as f64;
        s[5] = top - base;
        s
    }

    /// Does the model with d up, lifted and turned to its best footprint, fit the build volume?
    fn fits(&self, d: V3, lift: f64, p: &Params) -> bool {
        let w = Placed::new(&Mesh { v: self.m.v.clone(), f: vec![] }, d, lift);
        let (a, b) = w.mesh.bounds();
        let (x, y) = (b[0] - a[0] + 10.0, b[1] - a[1] + 10.0);      // room for the pads around the model
        b[2] <= p.plate_z && x.max(y) <= p.plate_x.max(p.plate_y) && x.min(y) <= p.plate_x.min(p.plate_y)
    }
}

pub struct Search { pub weights: [f64; 6], pub directions: usize, pub top: usize, pub lift: f64 }
impl Default for Search { fn default() -> Self { Search { weights: WEIGHTS, directions: 1500, top: 3, lift: 5.0 } } }

/// The best up directions by the quick estimates, best first.
pub fn search(m: &Mesh, vis: &Vis, s: &Search, p: &Params, log: Log) -> Result<Vec<V3>, String> {
    // about 60000 coarse faces, whatever the size of the model
    let area: f64 = m.f.iter().map(|&f| { let t = m.corners(f); norm(cross(sub(t[1], t[0]), sub(t[2], t[0]))) / 2.0 }).sum();
    let c = Coarse::new(m, 0.6f64.max((area / 60000.0).sqrt()), vis);
    let golden = std::f64::consts::PI * (1.0 + 5f64.sqrt());
    let dirs: Vec<V3> = (0..s.directions).map(|i| {
        let i = i as f64 + 0.5;
        let (z, a) = (1.0 - 2.0 * i / s.directions as f64, golden * i);
        let r = (1.0 - z * z).sqrt();
        [a.cos() * r, a.sin() * r, z]
    }).collect();
    let sc: Vec<Score> = dirs.par_iter().map(|&d| c.score(d, p)).collect();
    let med: Score = std::array::from_fn(|k| { let v: Vec<f64> = sc.iter().map(|x| x[k]).filter(|&x| x > 0.0).collect(); if v.is_empty() { 1.0 } else { median(&v) } });
    let fits: Vec<bool> = dirs.par_iter().map(|&d| c.fits(d, s.lift, p)).collect();
    // much larger layers than needed: high peel force on every layer
    let cap = p.layer_cap * sc.iter().zip(&fits).filter(|x| *x.1).map(|x| x.0[LAYER]).fold(f64::INFINITY, f64::min);
    if cap == f64::INFINITY { return Err("the model does not fit the build volume in any orientation".into()); }
    let cost = |x: &Score, fits: bool| if !fits || x[LAYER] > cap { f64::INFINITY } else { (0..6).map(|k| s.weights[k] * x[k] / med[k].max(1e-9)).sum() };
    let mut order: Vec<(f64, usize)> = sc.iter().zip(&fits).enumerate().map(|(i, (x, &f))| (cost(x, f), i)).collect();
    order.sort_by(|a, b| a.0.total_cmp(&b.0));
    log(&format!("  coarse: {} directions scored ({} faces)", dirs.len(), c.m.f.len()));
    let mut starts: Vec<(f64, V3)> = vec![];
    for (x, i) in order {
        if starts.iter().all(|q| dot(q.1, dirs[i]) < 15f64.to_radians().cos()) { starts.push((x, dirs[i])); }
        if starts.len() >= (2 * s.top).max(5) { break; }
    }
    for (best, d) in &mut starts {
        for step in [4f64, 2.0, 1.0] {
            loop {
                let e1 = unit(cross(*d, if d[2].abs() < 0.9 { [0.0, 0.0, 1.0] } else { [1.0, 0.0, 0.0] }));
                let e2 = cross(*d, e1);
                let a = step.to_radians();
                let next = (0..8).into_par_iter().map(|i| {
                    let t = i as f64 * std::f64::consts::PI / 4.0;
                    let q = unit(add(mul(*d, a.cos()), mul(add(mul(e1, t.cos()), mul(e2, t.sin())), a.sin())));
                    (cost(&c.score(q, p), c.fits(q, s.lift, p)), q)
                }).collect::<Vec<_>>().into_iter().min_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
                if next.0 >= *best - 1e-6 { break; }
                (*best, *d) = next;
            }
        }
    }
    starts.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut out: Vec<V3> = vec![];
    for (x, d) in starts { if x.is_finite() && out.iter().all(|&u| dot(u, d) < 8f64.to_radians().cos()) { out.push(d); } }
    out.truncate(s.top);
    Ok(out)
}

/// The real result for one orientation.
pub struct Row { pub visible: f64, pub contacts: f64, pub volume: f64, pub layer: f64, /// How far the worst tip is over its limit.
    pub over: f64 }

/// Score per row, lower is better. Each measure is divided by its median over the rows; the overload is divided by
/// load_limit, so a tip pulled twice as hard as allowed costs as much as twice the median support.
pub fn full_rank(rows: &[Row], w: &[f64; 6], p: &Params) -> Vec<f64> {
    let get: [(usize, fn(&Row) -> f64); 4] = [(0, |r| r.visible), (1, |r| r.contacts), (2, |r| r.volume), (LAYER, |r| r.layer)];
    let med = get.map(|(_, g)| median(&rows.iter().map(g).collect::<Vec<_>>()).max(1e-9));
    rows.iter().map(|r| get.iter().zip(med).map(|(&(k, g), m)| w[k] * g(r) / m).sum::<f64>() + r.over / p.load_limit * 2.0).collect()
}
