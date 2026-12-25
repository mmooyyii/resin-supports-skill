//! Small vector helpers.
pub type V3 = [f64; 3];
pub type V2 = [f64; 2];
pub type M3 = [[f64; 3]; 3];

pub fn add(a: V3, b: V3) -> V3 { [a[0] + b[0], a[1] + b[1], a[2] + b[2]] }
pub fn sub(a: V3, b: V3) -> V3 { [a[0] - b[0], a[1] - b[1], a[2] - b[2]] }
pub fn mul(a: V3, s: f64) -> V3 { [a[0] * s, a[1] * s, a[2] * s] }
pub fn dot(a: V3, b: V3) -> f64 { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] }
pub fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
pub fn norm(a: V3) -> f64 { dot(a, a).sqrt() }
pub fn dist(a: V3, b: V3) -> f64 { norm(sub(a, b)) }
pub fn dist2(a: V3, b: V3) -> f64 { let d = sub(a, b); dot(d, d) }
/// Unit vector; a zero vector stays (almost) zero.
pub fn unit(a: V3) -> V3 { mul(a, 1.0 / norm(a).max(1e-9)) }
/// a + (b - a) t
pub fn lerp(a: V3, b: V3, t: f64) -> V3 { add(a, mul(sub(b, a), t)) }
pub fn xy(a: V3) -> V2 { [a[0], a[1]] }
pub fn dxy(a: V2, b: V2) -> f64 { let (x, y) = (a[0] - b[0], a[1] - b[1]); (x * x + y * y).sqrt() }

pub fn mat_vec(m: &M3, v: V3) -> V3 { [dot(m[0], v), dot(m[1], v), dot(m[2], v)] }
/// Transposed matrix times vector: the inverse of a rotation.
pub fn tmat_vec(m: &M3, v: V3) -> V3 { add(add(mul(m[0], v[0]), mul(m[1], v[1])), mul(m[2], v[2])) }
pub fn mat_mul(a: &M3, b: &M3) -> M3 {
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 { for j in 0..3 { for k in 0..3 { o[i][j] += a[i][k] * b[k][j]; } } }
    o
}
pub const IDENTITY: M3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// Direction of the largest extent of points in the plane.
pub fn main_axis(p: &[V2]) -> V2 {
    let n = p.len().max(1) as f64;
    let m = [p.iter().map(|q| q[0]).sum::<f64>() / n, p.iter().map(|q| q[1]).sum::<f64>() / n];
    let (mut a, mut b, mut c) = (0.0, 0.0, 0.0);
    for q in p {
        let (x, y) = (q[0] - m[0], q[1] - m[1]);
        a += x * x; b += x * y; c += y * y;
    }
    let t = 0.5 * (2.0 * b).atan2(a - c);
    let d = [t.cos(), t.sin()];
    // which of the two opposite directions: the one LAPACK gives, so that walls start at the same end as they always did
    if (d[1] < 0.0) != (b > 0.0 && a > c) { [-d[0], -d[1]] } else { d }
}

/// a, a + step, ... below b
pub fn arange(a: f64, b: f64, step: f64) -> Vec<f64> {
    let n = ((b - a) / step).ceil().max(0.0) as usize;
    (0..n).map(|i| a + i as f64 * step).collect()
}
/// n evenly spaced values from 0 to 1
pub fn unit_steps(n: usize) -> impl Iterator<Item = f64> + Clone {
    let s = 1.0 / (n.max(2) - 1) as f64;
    (0..n).map(move |i| if i + 1 == n { 1.0 } else { i as f64 * s })
}

/// n directions spread evenly over the sphere.
pub fn sphere_dirs(n: usize) -> Vec<V3> {
    (0..n).map(|i| {
        let i = i as f64 + 0.5;
        let z = 1.0 - 2.0 * i / n as f64;
        let r = (1.0 - z * z).sqrt();
        let ph = i * std::f64::consts::PI * (3.0 - 5f64.sqrt());
        [r * ph.cos(), r * ph.sin(), z]
    }).collect()
}

/// Rounded to n decimals.
pub fn rnd(x: f64, n: i32) -> f64 { let k = 10f64.powi(n); (x * k).round_ties_even() / k }
pub fn rnd3(p: V3, n: i32) -> V3 { [rnd(p[0], n), rnd(p[1], n), rnd(p[2], n)] }

pub fn median(v: &[f64]) -> f64 { quantile(v, 0.5) }
pub fn quantile(v: &[f64], q: f64) -> f64 {
    if v.is_empty() { return f64::NAN; }
    let mut s = v.to_vec();
    s.sort_by(f64::total_cmp);
    let x = q * (s.len() - 1) as f64;
    let i = x.floor() as usize;
    s[i] + (s[(i + 1).min(s.len() - 1)] - s[i]) * (x - i as f64)
}

/// Index of the smallest value, the first one on ties.
pub fn argmin(v: impl IntoIterator<Item = f64>) -> Option<usize> {
    let mut best: Option<(usize, f64)> = None;
    for (i, x) in v.into_iter().enumerate() { if best.is_none_or(|b| x < b.1) { best = Some((i, x)); } }
    best.map(|b| b.0)
}

/// Small repeatable random number generator (splitmix64).
pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
}
