//! Hot loops of supportgen.py. Every function gives exactly the result of the numpy code it replaces
//! (same float32 arithmetic, same visiting order); arrays travel as raw bytes in C order.
use pyo3::prelude::*;
use pyo3::types::PyBytes;
use std::collections::HashMap;

fn f32s(b: &[u8]) -> Vec<f32> {
    b.chunks_exact(4).map(|c| f32::from_ne_bytes([c[0], c[1], c[2], c[3]])).collect()
}

fn i64s(b: &[u8]) -> Vec<i64> {
    b.chunks_exact(8).map(|c| i64::from_ne_bytes(c.try_into().unwrap())).collect()
}

/// supportgen._relax: geodesic min-plus relaxation of u (nx, ny) inside mask l, 8 neighbours,
/// at most `iters` sweeps, every sweep reads only the previous one (like the numpy version).
#[pyfunction]
fn relax<'py>(py: Python<'py>, u: &[u8], l: &[u8], nx: usize, ny: usize, h: f32, dd: f32, big: f32, iters: usize) -> Bound<'py, PyBytes> {
    let mut u = f32s(u);
    let mut m = u.clone();
    for _ in 0..iters {
        m.copy_from_slice(&u);
        for i in 0..nx {
            for j in 0..ny {
                let k = i * ny + j;
                let mut v = m[k];
                if i > 0 { v = v.min(u[k - ny] + h); }
                if i + 1 < nx { v = v.min(u[k + ny] + h); }
                if j > 0 { v = v.min(u[k - 1] + h); }
                if j + 1 < ny { v = v.min(u[k + 1] + h); }
                if i > 0 && j > 0 { v = v.min(u[k - ny - 1] + dd); }
                if i + 1 < nx && j + 1 < ny { v = v.min(u[k + ny + 1] + dd); }
                if i > 0 && j + 1 < ny { v = v.min(u[k - ny + 1] + dd); }
                if i + 1 < nx && j > 0 { v = v.min(u[k + ny - 1] + dd); }
                m[k] = if l[k] != 0 { v } else { big };
            }
        }
        let better = m.iter().zip(u.iter()).any(|(a, b)| a < b);
        if !better { break; }
        std::mem::swap(&mut u, &mut m);
    }
    let out: Vec<u8> = u.iter().flat_map(|x| x.to_ne_bytes()).collect();
    PyBytes::new(py, &out)
}

/// Repeated supportgen._dilate (4 neighbours) & mask until nothing changes: the part of mask
/// 4-connected to seed & mask.
#[pyfunction]
fn flood4<'py>(py: Python<'py>, seed: &[u8], mask: &[u8], nx: usize, ny: usize) -> Bound<'py, PyBytes> {
    let mut out = vec![0u8; nx * ny];
    let mut stack: Vec<usize> = Vec::new();
    for k in 0..nx * ny {
        if seed[k] != 0 && mask[k] != 0 { out[k] = 1; stack.push(k); }
    }
    while let Some(k) = stack.pop() {
        let (i, j) = (k / ny, k % ny);
        let mut go = |q: usize| { if mask[q] != 0 && out[q] == 0 { out[q] = 1; stack.push(q); } };
        if i > 0 { go(k - ny); }
        if i + 1 < nx { go(k + ny); }
        if j > 0 { go(k - 1); }
        if j + 1 < ny { go(k + 1); }
    }
    PyBytes::new(py, &out)
}

/// The 26-neighbour grouping of find_islands: voxels p (n, 3) int64. Returns (members, starts): member indices
/// of every group in the order the Python depth-first search visits them, and where each group starts.
#[pyfunction]
fn group26<'py>(py: Python<'py>, p: &[u8]) -> (Bound<'py, PyBytes>, Bound<'py, PyBytes>) {
    let v = i64s(p);
    let n = v.len() / 3;
    let mut index: HashMap<(i64, i64, i64), usize> = HashMap::with_capacity(n);
    for i in 0..n { index.insert((v[3 * i], v[3 * i + 1], v[3 * i + 2]), i); }   // later duplicates win, like the dict
    let mut nb = Vec::with_capacity(26);
    for a in -1..=1i64 { for b in -1..=1i64 { for c in -1..=1i64 { if (a, b, c) != (0, 0, 0) { nb.push((a, b, c)); } } } }
    let mut label = vec![false; n];
    let mut members: Vec<i64> = Vec::with_capacity(n);
    let mut starts: Vec<i64> = Vec::new();
    let mut stack = Vec::new();
    for s in 0..n {
        if label[s] { continue; }
        starts.push(members.len() as i64);
        label[s] = true;
        stack.push(s);
        while let Some(i) = stack.pop() {
            members.push(i as i64);
            let (x, y, z) = (v[3 * i], v[3 * i + 1], v[3 * i + 2]);
            for &(a, b, c) in &nb {
                if let Some(&j) = index.get(&(x + a, y + b, z + c)) {
                    if !label[j] { label[j] = true; stack.push(j); }
                }
            }
        }
    }
    let m: Vec<u8> = members.iter().flat_map(|x| x.to_ne_bytes()).collect();
    let s: Vec<u8> = starts.iter().flat_map(|x| x.to_ne_bytes()).collect();
    (PyBytes::new(py, &m), PyBytes::new(py, &s))
}

fn f64s(b: &[u8]) -> Vec<f64> {
    b.chunks_exact(8).map(|c| f64::from_ne_bytes(c.try_into().unwrap())).collect()
}

/// The distance grid of supportgen.Collision (S, lo, h), kept on the Rust side so it is copied only once.
#[pyclass]
struct Grid {
    s: Vec<f32>,
    shape: [i64; 3],
    lo: [i64; 3],
    h: f64,
}

impl Grid {
    /// Collision.sdf for one point: nearest sample (np.rint), 4.0 outside the grid.
    #[inline]
    fn at(&self, x: f64, y: f64, z: f64) -> f32 {
        let i = (x / self.h).round_ties_even() as i64 - self.lo[0];
        let j = (y / self.h).round_ties_even() as i64 - self.lo[1];
        let k = (z / self.h).round_ties_even() as i64 - self.lo[2];
        if i < 0 || j < 0 || k < 0 || i >= self.shape[0] || j >= self.shape[1] || k >= self.shape[2] {
            return 4.0;
        }
        self.s[((i * self.shape[1] + j) * self.shape[2] + k) as usize]
    }

    /// Share of directions d (with d.n > min_dot, or all if n is None) along which base + d * t never reaches the model.
    fn free_share(&self, base: [f64; 3], n: Option<[f64; 3]>, dirs: &[f64], t: &[f64], min_dot: f64) -> f64 {
        let (mut used, mut blocked) = (0usize, 0usize);
        for d in dirs.chunks_exact(3) {
            if let Some(n) = n {
                if !(d[0] * n[0] + d[1] * n[1] + d[2] * n[2] > min_dot) { continue; }
            }
            used += 1;
            for &tt in t {
                if self.at(base[0] + d[0] * tt, base[1] + d[1] * tt, base[2] + d[2] * tt) <= 0.0 {
                    blocked += 1;
                    break;
                }
            }
        }
        1.0 - blocked as f64 / used as f64
    }
}

#[pymethods]
impl Grid {
    #[new]
    fn new(s: &[u8], nx: i64, ny: i64, nz: i64, lo: [i64; 3], h: f64) -> Self {
        Grid { s: f32s(s), shape: [nx, ny, nz], lo, h }
    }

    /// supportgen.exposure for many points: p, n (k, 3) float64; dirs (m, 3) and t from the Python code.
    fn exposure<'py>(&self, py: Python<'py>, p: &[u8], n: &[u8], dirs: &[u8], t: &[u8], off: f64, min_dot: f64) -> Bound<'py, PyBytes> {
        let (p, n, dirs, t) = (f64s(p), f64s(n), f64s(dirs), f64s(t));
        let out: Vec<u8> = py.detach(|| {
            p.chunks_exact(3).zip(n.chunks_exact(3)).map(|(p, n)| {
                let base = [p[0] + n[0] * off, p[1] + n[1] * off, p[2] + n[2] * off];
                self.free_share(base, Some([n[0], n[1], n[2]]), &dirs, &t, min_dot)
            }).flat_map(|x| x.to_ne_bytes()).collect()
        });
        PyBytes::new(py, &out)
    }

    /// supportgen.openness for many points p (k, 3).
    fn openness<'py>(&self, py: Python<'py>, p: &[u8], dirs: &[u8], t: &[u8]) -> Bound<'py, PyBytes> {
        let (p, dirs, t) = (f64s(p), f64s(dirs), f64s(t));
        let out: Vec<u8> = py.detach(|| {
            p.chunks_exact(3).map(|p| self.free_share([p[0], p[1], p[2]], None, &dirs, &t, 0.0))
                .flat_map(|x| x.to_ne_bytes()).collect()
        });
        PyBytes::new(py, &out)
    }
}

#[pymodule]
fn sgnative(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(relax, m)?)?;
    m.add_function(wrap_pyfunction!(flood4, m)?)?;
    m.add_function(wrap_pyfunction!(group26, m)?)?;
    m.add_class::<Grid>()?;
    Ok(())
}
