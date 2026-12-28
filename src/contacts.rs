//! Step 1: where the supports touch the model. The model is looked at layer by layer, from the plate up.
use crate::{geom::*, layer::*, model::Model, params::Params};
use std::collections::VecDeque;

/// mm of height over which the slope of a face is judged for Params::tip_reach.
const HANG: f64 = 2.0;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    /// A part of a layer with nothing below it.
    Island,
    /// Sticks out too far past what is held.
    Overhang,
    /// Added because the layers up to here have too few points for the peel force.
    Force,
    /// Added by the load check.
    Load,
    /// A leg that carries a wall; does not touch the model.
    RibLeg,
    /// A tooth on a wall.
    Tooth,
}
impl Kind {
    pub fn name(self) -> &'static str {
        match self { Kind::Island => "island", Kind::Overhang => "overhang", Kind::Force => "force", Kind::Load => "load", Kind::RibLeg => "rib_leg", Kind::Tooth => "tooth" }
    }
}

/// Why the load check added a point.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Why { Pull, Reach, Limb }

#[derive(Clone, Debug)]
pub struct Contact {
    pub pos: V3,
    pub normal: V3,
    pub kind: Kind,
    /// Diameter of the tip if it is not the usual one.
    pub tip_d: Option<f64>,
    /// Gets a support even where one is hard to cut out again or stands in sight.
    pub must: bool,
    pub why: Option<Why>,
    /// The wall this leg belongs to.
    pub wall: usize,
}
impl Contact {
    pub fn new(pos: V3, normal: V3, kind: Kind) -> Contact { Contact { pos, normal, kind, tip_d: None, must: false, why: None, wall: 0 } }
}

pub struct Layers {
    pub max_area: f64,
    pub areas: Vec<f64>,
    pub z0: f64,
    pub h: f64,
    pub n_islands: usize,
    pub n_force: usize,
}

/// Slope of the distance field within a layer: the horizontal part of the surface normal.
fn slope(sd: &[f32], i: usize, j: usize, nx: usize, ny: usize, h: f32) -> f32 {
    let g = |a: usize, b: usize, n: usize| (sd[b] - sd[a]) / (n as f32 * h);
    let k = i * ny + j;
    let (a, b) = (if i > 0 { k - ny } else { k }, if i + 1 < nx { k + ny } else { k });
    let (c, d) = (if j > 0 { k - 1 } else { k }, if j + 1 < ny { k + 1 } else { k });
    let (x, y) = (g(a, b, (b - a) / ny), g(c, d, d - c));
    (x * x + y * y).sqrt()
}

/// The cut-out of one layer that is being worked on: u = unsupported distance built up over the layers,
/// w = how far this layer sticks out past the one below.
struct Work { l: Vec<bool>, r: Rect, cy: usize, k: usize, u: Spread, w: Spread, h: f32, iters: usize, credit: f32, pts: Vec<Point> }

/// Voxel and kind of a contact.
type Point = (usize, usize, usize, Kind);

impl Work {
    fn run(&mut self) {
        let cx = self.r.x1 - self.r.x0;
        self.u.run(&self.l, cx, self.cy, self.h, self.iters);
        self.w.run(&self.l, cx, self.cy, self.h, self.iters);
    }
    fn hold(&mut self, c: usize, kind: Kind) {
        let (i, j) = (c / self.cy, c % self.cy);
        self.u.set(i, j, self.cy, 0.0);
        self.w.set(i, j, self.cy, self.credit);
        self.run();
        self.pts.push((self.r.x0 + i, self.r.y0 + j, self.k, kind));
    }
}

/// Layer analysis: contact points on the surface of the model. Points for the peel force keep `radius` away from the
/// spots in `avoid`, where an earlier run found that no support can be built.
pub fn find_contacts(model: &Model, p: &Params, avoid: &[V3]) -> (Vec<Contact>, Layers) {
    let vox = model.layers(p.voxel);
    let h = p.voxel;
    let (nx, ny) = (vox.nx, vox.ny);
    let d = h / p.self_angle.to_radians().tan();        // allowance per layer
    let max_u = p.radius as f32;                        // limit for u
    let max_w = (p.cantilever + d) as f32;              // limit for w
    let credit = (p.cantilever + d - p.radius) as f32;  // w at a contact point: it holds `radius` around it
    let iters = ((p.radius + d + 4.0 * h) / h).ceil() as usize + 2;
    let mut pts: Vec<Point> = vec![];
    let mut areas = vec![0.0; vox.nz];
    let mut u_prev = vec![BIG; nx * ny];
    let mut l_prev = vec![false; nx * ny];
    let mut sd_prev: Vec<f32> = vec![];
    let mut held_by_plate = false;
    let mut full = vec![false; nx * ny];
    let back = (HANG / h).round() as usize;             // layers
    let mut past: VecDeque<Vec<bool>> = VecDeque::new();        // the last `back` layers, oldest first
    vox.each_layer(|k, sd| {
        for (a, &b) in full.iter_mut().zip(sd) { *a = b < 0.0; }
        let below = std::mem::replace(&mut sd_prev, sd.to_vec());
        let Some(e) = extent(&full, nx, ny) else {
            l_prev.fill(false);
            u_prev.fill(BIG);
            past.clear();
            return;
        };
        let zw = vox.z(k as f64);
        let r = e.grown(nx, ny);
        let (cx, cy) = (r.x1 - r.x0, r.y1 - r.y0);
        let n = cx * cy;
        let up = |c: usize| (r.x0 + c / cy) * ny + r.y0 + c % cy;       // cell of the cut-out -> cell of the layer
        let l: Vec<bool> = (0..n).map(|c| full[up(c)]).collect();
        areas[k] = l.iter().filter(|&&b| b).count() as f64 * h * h;
        let on_plate = zw <= p.plate_tol;                               // this layer lies on the build plate
        let seed: Vec<bool> = (0..n).map(|c| l[c] && (on_plate || l_prev[up(c)])).collect();
        let u = (0..n).map(|c| if !seed[c] { BIG } else if on_plate { 0.0 } else { u_prev[up(c)] }).collect();
        let w = seed.iter().map(|&s| if s { 0.0 } else { BIG }).collect();
        let mut g = Work { r, cy, k, u: Spread::new(u, cx, cy), w: Spread::new(w, cx, cy), h: h as f32, iters, credit, l, pts: std::mem::take(&mut pts) };
        g.run();
        // How far a new voxel sticks out past the layer below: the grid distance w is too coarse on slopes
        // (a diagonal step counts 1.41 voxels), so the distance field of the layer below is used where it is smooth
        let mut u = std::mem::take(&mut g.u.u);
        for c in 0..n {
            if !g.l[c] || seed[c] || u[c] >= BIG { continue; }
            let mut ext = g.w.u[c];
            if k > 0 {
                let q = up(c);
                ext = ext.min(below[q].max(0.0) / slope(&below, q / ny, q % ny, nx, ny, h as f32).max(0.02));
            }
            u[c] = (u[c] - g.w.u[c] + ext - d as f32).max(0.0);
        }
        g.u = Spread::new(u, cx, cy);
        loop {
            let mut worst: Option<(f32, usize)> = None;
            let mut island = None;
            for c in 0..n {
                if !g.l[c] { continue; }
                let (a, b) = (g.u.u[c], g.w.u[c]);
                if a >= BIG { island = Some(c); break; }
                if (a > max_u || b > max_w) && worst.is_none_or(|w| a.min(b) < w.0) { worst = Some((a.min(b), c)); }
            }
            if let Some(c) = island {                   // one connected island: hold it near its middle
                let mut m: Vec<bool> = (0..n).map(|c| g.l[c] && g.u.u[c] >= BIG).collect();
                let mut blob = take_connected(&mut m, cx, cy, [c]);
                g.hold(middle_cell(&mut blob, cy), Kind::Island);
            } else if let Some((_, c)) = worst {        // the needy voxel nearest to what is already held
                g.hold(c, Kind::Overhang);
            } else {
                break;
            }
        }
        // u drops back to 0 on a steep wall, so a narrow overhang along such a wall (the rim of a tilted disc) never
        // reaches its limit, however far the last point is. Here the real distance to the points counts
        if !(held_by_plate || on_plate) || zw > p.tip_reach {
            let kr = p.tip_reach / h;
            // new voxels on a face flatter than self_angle, judged over the last HANG mm of height: one layer is too
            // noisy, and a small ledge or dimple does not stick out that far
            let mut hangs = vec![false; n];
            if let Some(old) = past.front().filter(|_| past.len() == back) {
                let q = d * back as f64 / h;
                let m = q.ceil() as i64;
                let disc: Vec<(i64, i64)> = (-m..=m).flat_map(|a| (-m..=m).map(move |b| (a, b))).filter(|&(a, b)| ((a * a + b * b) as f64) <= q * q).collect();
                for c in 0..n {
                    if !g.l[c] || seed[c] { continue; }
                    let (i, j) = ((r.x0 + c / cy) as i64, (r.y0 + c % cy) as i64);
                    hangs[c] = disc.iter().all(|&(a, b)| {
                        let (x, y) = (i + a, j + b);
                        x < 0 || y < 0 || x >= nx as i64 || y >= ny as i64 || !old[x as usize * ny + y as usize]
                    });
                }
            }
            for &(i, j, q, _) in g.pts.iter().rev().take_while(|q| ((k - q.2) as f64) < kr) {
                let r2 = kr * kr - ((k - q) as f64).powi(2);
                for (c, f) in hangs.iter_mut().enumerate() {
                    *f = *f && ((r.x0 + c / cy) as f64 - i as f64).powi(2) + ((r.y0 + c % cy) as f64 - j as f64).powi(2) > r2;
                }
            }
            while let Some(c) = hangs.iter().position(|&f| f) {
                let mut blob = take_connected(&mut hangs.clone(), cx, cy, [c]);
                let m = middle_cell(&mut blob, cy);
                g.hold(m, Kind::Overhang);
                for (c, f) in hangs.iter_mut().enumerate() {
                    *f = *f && ((c / cy) as f64 - (m / cy) as f64).powi(2) + ((c % cy) as f64 - (m % cy) as f64).powi(2) > kr * kr;
                }
            }
        }
        // peel force: every layer needs enough points at or below it; the missing ones go on the part of this layer
        // that sticks out past the layer below, as far as possible from existing points
        held_by_plate |= on_plate;
        let mut need = if held_by_plate { 0 } else { (areas[k] / p.area_per_point).ceil() as i64 - g.pts.len() as i64 };
        if need > 0 {
            let mut fresh: Vec<bool> = (0..n).map(|c| g.l[c] && !seed[c]).collect();
            for q in avoid.iter().filter(|q| (q[2] - zw).abs() < p.radius) {
                let r2 = p.radius * p.radius - (q[2] - zw).powi(2);
                for (c, f) in fresh.iter_mut().enumerate() {
                    *f = *f && (vox.x((r.x0 + c / cy) as f64) - q[0]).powi(2) + (vox.y((r.y0 + c % cy) as f64) - q[1]).powi(2) > r2;
                }
            }
            let ms = p.min_spacing / h;                 // also to the points of the layers just below
            for &(i, j, q, _) in g.pts.iter().rev().take_while(|q| ((k - q.2) as f64) < ms) {
                let r2 = ms * ms - ((k - q) as f64).powi(2);
                for (c, f) in fresh.iter_mut().enumerate() {
                    *f = *f && ((r.x0 + c / cy) as f64 - i as f64).powi(2) + ((r.y0 + c % cy) as f64 - j as f64).powi(2) > r2;
                }
            }
            while need > 0 {
                let mut far: Option<usize> = None;
                for c in 0..n { if fresh[c] && far.is_none_or(|f| g.w.u[c] > g.w.u[f]) { far = Some(c); } }
                let Some(c) = far.filter(|&c| g.w.u[c] > credit + p.min_spacing as f32) else { break };     // else every free spot is next to a point
                g.hold(c, Kind::Force);
                need -= 1;
            }
        }
        u_prev.fill(BIG);
        for c in 0..n { u_prev[up(c)] = g.u.u[c]; }
        l_prev.copy_from_slice(&full);
        if past.len() == back { past.pop_front(); }
        past.push_back(full.clone());
        pts = g.pts;
    });
    let contacts = pts.iter().map(|&(i, j, k, kind)| {
        let (i, j, k) = (i as i64, j as i64, k as i64);
        let (pos, normal) = vox.surface_at(i, j, k).unwrap_or_else(|| {
            let n = [0.0, 0.0, -1.0];
            (sub(vox.world(i, j, k), mul(n, vox.at(i, j, k) as f64)), n)
        });
        Contact::new(pos, normal, kind)
    }).collect();
    let count = |q: Kind| pts.iter().filter(|x| x.3 == q).count();
    let info = Layers { max_area: areas.iter().copied().fold(0.0, f64::max), areas, z0: vox.z(0.0), h, n_islands: count(Kind::Island), n_force: count(Kind::Force) };
    (contacts, info)
}
