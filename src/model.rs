//! The model and the distance grids made from it. Each grid is made once, when it is first needed.
use crate::{geom::*, mesh::Mesh, params::Params, sdf::*};
use rayon::prelude::*;
use std::sync::{Arc, Mutex};

type Cache<T> = Mutex<Vec<(u64, Arc<T>)>>;

pub struct Model { pub mesh: Mesh, layers: Cache<Vox>, near: Cache<Collision> }

fn cached<T>(c: &Cache<T>, key: f64, make: impl FnOnce() -> T) -> Arc<T> {
    let mut c = c.lock().unwrap();
    if let Some(x) = c.iter().find(|x| x.0 == key.to_bits()) { return x.1.clone(); }
    c.push((key.to_bits(), Arc::new(make())));
    c.last().unwrap().1.clone()
}

impl Model {
    pub fn new(mesh: Mesh) -> Model { Model { mesh, layers: Default::default(), near: Default::default() } }
    /// Samples for looking at the model layer by layer.
    pub fn layers(&self, h: f64) -> Arc<Vox> { cached(&self.layers, h, || Vox::new(&self.mesh, h, 3.0, 3, OFF_GRID)) }
    /// Distances for keeping clear of the model: exact up to 4 mm on the coarse grid, up to 1.5 mm on finer ones.
    pub fn near(&self, h: f64) -> Arc<Collision> { cached(&self.near, h, || Collision::new(&self.mesh, h, if h >= 0.5 { 4.0 } else { 1.5 })) }
}

pub struct Collision { pub vox: Vox }

impl Collision {
    pub fn new(mesh: &Mesh, h: f64, band: f64) -> Collision { Collision { vox: Vox::new(mesh, h, band / h, (24.0 / h) as i64, [0.0; 3]) } }
    pub fn h(&self) -> f64 { self.vox.h }

    /// Distance to the model at the nearest sample.
    #[inline]
    pub fn sdf(&self, p: V3) -> f64 {
        let q = p.map(|x| (x / self.vox.h).round_ties_even() as i64);
        self.vox.sdf.get(q[0], q[1], q[2]) as f64
    }

    /// Height of the lowest model voxel above every column, the lowest one within about `radius`.
    pub fn free_height(&self, radius: f64) -> Columns {
        let v = &self.vox;
        let (nx, ny) = (v.nx, v.ny);
        let mut first = vec![u32::MAX; nx * ny];
        v.each_layer(|k, sd| for (f, &s) in first.iter_mut().zip(sd) { if s < 0.0 && *f == u32::MAX { *f = k as u32; } });
        let mut z: Vec<f64> = first.iter().map(|&k| (if k == u32::MAX { (v.nz + 10000) as f64 } else { k as f64 } + v.lo[2] as f64) * v.h).collect();
        for _ in 0..(radius / v.h).ceil() as usize {
            z = (0..nx * ny).into_par_iter().map(|c| {
                let (i, j) = (c / ny, c % ny);
                let mut m = z[c];
                if i > 0 { m = m.min(z[c - ny]); }
                if i + 1 < nx { m = m.min(z[c + ny]); }
                if j > 0 { m = m.min(z[c - 1]); }
                if j + 1 < ny { m = m.min(z[c + 1]); }
                m
            }).collect();
        }
        Columns { z, lo: [v.lo[0], v.lo[1]], nx, ny, h: v.h }
    }

    /// Is the segment a -> b at least `clr` away from the model (ignoring the last `skip_end` mm)?
    pub fn clear(&self, a: V3, b: V3, clr: f64, skip_end: f64, n: usize) -> bool { self.taper_clear(a, b, 0.0, 0.0, clr, skip_end, n) }

    /// The same for a cone with radius ra at a and rb at b.
    #[allow(clippy::too_many_arguments)]
    pub fn taper_clear(&self, a: V3, b: V3, ra: f64, rb: f64, clr: f64, skip_end: f64, n: usize) -> bool {
        let tmax = (1.0 - skip_end / dist(a, b).max(1e-9)).clamp(0.0, 1.0);
        unit_steps(n).all(|t| { let t = t * tmax; self.sdf(lerp(a, b, t)) >= clr + ra + (rb - ra) * t })
    }

    /// Surface normal near p.
    pub fn normal(&self, p: V3) -> V3 {
        let e = self.vox.h;
        let g: V3 = std::array::from_fn(|k| { let (mut a, mut b) = (p, p); a[k] += e; b[k] -= e; self.sdf(a) - self.sdf(b) });
        if norm(g) > 1e-9 { unit(g) } else { [0.0, 0.0, 1.0] }
    }

    fn blocked(&self, p: V3, d: V3, t0: f64, reach: f64) -> bool {
        let mut t = t0;
        while t < reach {
            if self.sdf(add(p, mul(d, t))) <= 0.0 { return true; }
            t += 1.0;
        }
        false
    }

    /// Share of the outward directions at surface point p that do not run into the model within `reach`.
    pub fn exposure(&self, p: V3, n: V3, dirs: &[V3], reach: f64) -> f64 {
        let base = add(p, mul(n, 0.6));
        let (mut used, mut hit) = (0usize, 0usize);
        for &d in dirs { if dot(d, n) > 0.15 { used += 1; hit += self.blocked(base, d, 1.5, reach) as usize; } }
        1.0 - hit as f64 / used.max(1) as f64
    }

    /// Share of all directions from point p (in the air) that get away without meeting the model within `reach`.
    pub fn openness(&self, p: V3, reach: f64) -> f64 {
        let dirs = sphere_dirs(200);
        1.0 - dirs.iter().filter(|&&d| self.blocked(p, d, 1.0, reach)).count() as f64 / dirs.len() as f64
    }

    /// How far a point can go straight down before coming within `clr` of the model or the plate (at most 60 mm).
    pub fn free_drop(&self, p: V3, clr: f64) -> f64 {
        let mut drop = 0.0;
        for k in 1..=120 {
            let q = [p[0], p[1], p[2] - k as f64 * 0.5];
            if q[2] <= 1.0 || self.sdf(q) < clr { break; }
            drop = k as f64 * 0.5;
        }
        drop
    }
}

/// A height per column of the grid.
pub struct Columns { z: Vec<f64>, lo: [i64; 2], nx: usize, ny: usize, h: f64 }
impl Columns {
    pub fn at(&self, p: V2) -> f64 {
        let q: [i64; 2] = std::array::from_fn(|k| (p[k] / self.h).round_ties_even() as i64 - self.lo[k]);
        if q[0] < 0 || q[1] < 0 || q[0] >= self.nx as i64 || q[1] >= self.ny as i64 { return 1e9; }
        self.z[q[0] as usize * self.ny + q[1] as usize]
    }
}

/// How visible the surface is at (point, normal), 0..1.
pub type Vis<'a> = dyn Fn(V3, V3) -> f64 + Sync + 'a;

/// Function for the standing model.
///
/// 0 on the bottom (faces down and lies within bottom_band of the lowest point of the standing model); otherwise the
/// share of outward directions that do not run into the model within 40 mm, times back_weight + (1 - back_weight) x
/// the larger of: how much it faces `front`, under_weight x how much it faces down.
pub fn visibility<'a>(model: &'a Model, p: &Params, up: V3, front: V3) -> impl Fn(V3, V3) -> f64 + Sync + 'a {
    let up = unit(up);
    let front = unit(sub(front, mul(up, dot(front, up))));
    let col = model.near(0.5);
    let floor = model.mesh.v.iter().map(|&q| dot(q, up)).fold(f64::INFINITY, f64::min);
    let dirs = sphere_dirs(300);
    let (band, back, under) = (p.bottom_band, p.back_weight, p.under_weight);
    move |c, n| {
        if dot(n, up) < -0.5 && dot(c, up) - floor <= band { return 0.0; }
        let face = dot(n, front).max(under * -dot(n, up)).max(0.0);
        col.exposure(c, n, &dirs, 40.0) * (back + (1.0 - back) * face)
    }
}
