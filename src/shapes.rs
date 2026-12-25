//! Simple solids (boxes, cylinders, spheres, cones) added and cut on a grid, and meshed. Used by the tests and the
//! example figure. Distances in mm; negative values are inside.
use crate::{geom::*, mesh::Mesh, sdf::Sdf};
use rayon::prelude::*;

pub type Field = Box<dyn Fn(V3) -> f64 + Sync>;

/// Signed distance on a box of samples.
#[derive(Clone)]
pub struct Solid { h: f64, lo: [i64; 3], n: [usize; 3], d: Vec<f32> }

impl Solid {
    pub fn new(lo: V3, hi: V3, h: f64) -> Solid {
        let l = lo.map(|x| (x / h).round_ties_even() as i64);
        let n = std::array::from_fn(|k| ((hi[k] - l[k] as f64 * h) / h).ceil() as usize + 1);
        Solid { h, lo: l, n, d: vec![10.0; n[0] * n[1] * n[2]] }
    }
    fn each(mut self, f: impl Fn(V3, f64) -> f64 + Sync) -> Solid {
        let (n, lo, h) = (self.n, self.lo, self.h);
        self.d.par_iter_mut().enumerate().for_each(|(i, d)| {
            let q = [i / (n[1] * n[2]), i / n[2] % n[1], i % n[2]];
            *d = f([0, 1, 2].map(|k| (lo[k] + q[k] as i64) as f64 * h), *d as f64) as f32;
        });
        self
    }
    pub fn add(self, f: Field) -> Solid { self.each(|p, d| d.min(f(p))) }
    pub fn cut(self, f: Field) -> Solid { self.each(|p, d| d.max(-f(p))) }
    pub fn keep(self, f: Field) -> Solid { self.each(|p, d| d.max(f(p))) }
    /// Adds f with a rounded joint of size k.
    pub fn blend(self, f: Field, k: f64) -> Solid {
        self.each(|p, d| { let f = f(p); let w = (0.5 + 0.5 * (f - d) / k).clamp(0.0, 1.0); f + (d - f) * w - k * w * (1.0 - w) })
    }
    /// Adds another solid on the same grid.
    pub fn with(mut self, o: &Solid) -> Solid { for (a, b) in self.d.iter_mut().zip(&o.d) { *a = a.min(*b); } self }
    pub fn mesh(&self) -> Mesh { Sdf::from_dense(self.h, self.lo, self.n, &self.d).surface([0.0; 3]) }
}

fn rim(a: f64, b: f64) -> f64 { a.max(b).min(0.0) + a.max(0.0).hypot(b.max(0.0)) }

pub fn cuboid(a: V3, b: V3) -> Field {
    Box::new(move |p| {
        let q: V3 = std::array::from_fn(|k| (p[k] - (a[k] + b[k]) / 2.0).abs() - (b[k] - a[k]) / 2.0);
        norm(q.map(|x| x.max(0.0))) + q[0].max(q[1]).max(q[2]).min(0.0)
    })
}
pub fn sphere(c: V3, r: f64) -> Field { Box::new(move |p| dist(p, c) - r) }
pub fn cyl_z(c: V2, r: f64, z0: f64, z1: f64) -> Field { Box::new(move |p| rim(dxy(xy(p), c) - r, (p[2] - (z0 + z1) / 2.0).abs() - (z1 - z0) / 2.0)) }
/// c = (y, z) of the axis.
pub fn cyl_x(c: V2, r: f64, x0: f64, x1: f64) -> Field { Box::new(move |p| rim(dxy([p[1], p[2]], c) - r, (p[0] - (x0 + x1) / 2.0).abs() - (x1 - x0) / 2.0)) }
/// Cone with its tip at `apex`, opening upward.
pub fn cone_z(apex: V3, half_angle: f64, height: f64) -> Field {
    let t = half_angle.to_radians();
    Box::new(move |p| { let z = p[2] - apex[2]; (dxy(xy(p), xy(apex)) * t.cos() - z * t.sin()).max(z - height).max(-z) })
}
/// Rounded stick from a to b with radius ra at a and rb at b.
pub fn capsule(a: V3, b: V3, ra: f64, rb: f64) -> Field {
    let ab = sub(b, a);
    Box::new(move |p| { let t = (dot(sub(p, a), ab) / dot(ab, ab)).clamp(0.0, 1.0); dist(p, lerp(a, b, t)) - (ra + (rb - ra) * t) })
}
/// Ring around the y axis through c: ring radius rr, tube radius r.
pub fn torus_y(c: V3, rr: f64, r: f64) -> Field { Box::new(move |p| (dxy([p[0], p[2]], [c[0], c[2]]) - rr).hypot(p[1] - c[1]) - r) }
pub fn half_space(n: V3, offset: f64) -> Field { let n = unit(n); Box::new(move |p| dot(p, n) - offset) }

/// A slender made-up figure: a tall thin walker with a wide-brimmed hat, a cloak and a staff, put together from sticks
/// and shells with rounded joints. It is not modelled after any existing character; it only collects the things that are
/// hard to support: a wide brim, an outstretched arm, a cloak that is open underneath, thin legs in a stride and a long
/// thin staff.
pub fn figure() -> Mesh {
    let mut s = Solid::new([-34.0, -26.0, -1.0], [42.0, 34.0, 136.0], 0.3);
    // base: a low round plinth
    s = s.add(cyl_z([2.0, 3.0], 24.0, 0.0, 2.2)).blend(cyl_z([2.0, 3.0], 20.0, 2.2, 4.0), 1.5);
    // legs in a stride: hip -> knee -> ankle -> toe
    for [hip, knee, ankle, toe] in [[[-3.2, 0.5, 64.0], [-5.5, -5.0, 37.0], [-7.0, -3.0, 7.5], [-8.0, -10.5, 5.6]],
                                    [[3.2, 0.5, 64.0], [6.5, 6.0, 38.0], [9.5, 12.0, 8.0], [10.5, 5.0, 5.6]]] {
        s = s.blend(capsule(hip, knee, 3.3, 2.5), 1.5).blend(capsule(knee, ankle, 2.5, 1.8), 1.2).blend(capsule(ankle, toe, 2.0, 1.7), 1.2);
    }
    // body: hips, narrow waist, chest, shoulders, neck, head
    for (a, b, ra, rb, k) in [([-3.0, 0.5, 64.0], [3.0, 0.5, 64.0], 3.6, 3.6, 2.0), ([0.0, 0.5, 65.0], [0.0, 0.0, 77.0], 4.3, 3.6, 2.0),
        ([0.0, 0.0, 77.0], [0.0, -0.8, 90.0], 3.9, 5.6, 2.0), ([-8.5, -0.5, 92.0], [8.5, -0.5, 92.0], 2.9, 2.9, 2.0),
        ([0.0, -0.8, 93.0], [0.0, -1.6, 101.0], 2.1, 2.1, 1.2), ([0.0, -2.2, 104.5], [0.0, -2.4, 108.5], 5.0, 4.6, 1.5)] {
        s = s.blend(capsule(a, b, ra, rb), k);
    }
    // hat: a wide brim, slightly dished, and a tall bent crown
    s = s.blend(Box::new(|p| { let r = p[0].hypot(p[1] + 2.0); ((p[2] - (110.5 + 0.004 * r * r)).abs() - 0.75).max(r - 17.0) }), 1.0);
    s = s.blend(capsule([0.0, -2.0, 111.0], [1.0, 0.5, 121.0], 5.0, 2.6), 1.5).blend(capsule([1.0, 0.5, 121.0], [4.5, 5.0, 129.0], 2.6, 0.9), 1.2);
    // left arm holds the staff; right arm stretched out to the side
    s = s.blend(capsule([-8.5, -0.5, 92.0], [-15.5, -4.0, 82.0], 2.3, 1.9), 1.2).blend(capsule([-15.5, -4.0, 82.0], [-21.0, -9.0, 88.0], 1.9, 1.6), 1.0);
    s = s.blend(capsule([8.5, -0.5, 92.0], [20.0, 0.5, 89.5], 2.3, 1.9), 1.2).blend(capsule([20.0, 0.5, 89.5], [32.5, -1.5, 90.5], 1.9, 1.5), 1.0);
    s = s.blend(sphere([34.0, -1.8, 90.6], 2.1), 0.8);
    // staff with a crescent on top
    s = s.blend(capsule([-21.5, -9.5, 4.5], [-21.5, -9.5, 121.0], 1.25, 1.25), 0.8).blend(sphere([-21.0, -9.0, 88.0], 2.3), 0.8);
    let ring = torus_y([-21.5, -9.5, 127.0], 5.2, 1.15);
    s = s.blend(Box::new(move |p| ring(p).max(-(p[2] - 124.0) - 3.0 + 0.6 * (p[0] + 21.5))), 0.8);
    // cloak: a thin shell hanging from the shoulders, swept back and open underneath
    s.blend(Box::new(|p| {
        let down = 92.0 - p[2];
        let yc = 2.0 + down * 0.16;                     // the lower, the further back
        let cone = (p[0] * 0.82).hypot(p[1] - yc) - (6.0 + down * 0.34);
        (cone.abs() - 0.8).max(p[2] - 93.0).max(22.0 + 0.25 * p[0] - p[2]).max(-(p[1] - yc + 1.5 + 0.02 * down))     // the back half only
    }), 1.0).mesh().largest_shell().0
}
