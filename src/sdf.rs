//! Signed distance of a triangle mesh on a sparse voxel grid, and a mesh back out of it.
//!
//! Space is cut into blocks of 8 x 8 x 8 voxels. Only blocks near the surface hold values; every other block is
//! all outside or all inside. Inside is what cannot be reached from the outside without coming within 0.75 voxel of
//! a triangle, so shells may cross each other, closed cavities count as solid, and cracks up to about a voxel
//! wide do no harm. Closer to the surface, a voxel is outside if a few steps along the grid that cross no triangle
//! lead from there to the outside.
use crate::geom::*;
use crate::mesh::Mesh;
use rayon::prelude::*;
use std::sync::OnceLock;

const OUT: u32 = u32::MAX;
const IN: u32 = u32::MAX - 1;
const NONE: u32 = u32::MAX;
const BARRIER: f32 = 0.75;

pub struct Sdf {
    /// Voxel size in mm; the sample (i, j, k) sits at (i, j, k) * h.
    pub h: f64,
    /// Distance reported away from the surface (negative inside).
    pub bg: f32,
    b0: [i64; 3],
    nb: [usize; 3],
    table: Vec<u32>,
    data: Vec<[f32; 512]>,
}

/// Point of triangle abc closest to p.
pub fn closest(p: V3, [a, b, c]: [V3; 3]) -> V3 {
    let (ab, ac, ap) = (sub(b, a), sub(c, a), sub(p, a));
    let (d1, d2) = (dot(ab, ap), dot(ac, ap));
    if d1 <= 0.0 && d2 <= 0.0 { return a; }
    let bp = sub(p, b);
    let (d3, d4) = (dot(ab, bp), dot(ac, bp));
    if d3 >= 0.0 && d4 <= d3 { return b; }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 { return add(a, mul(ab, if d1 > d3 { d1 / (d1 - d3) } else { 0.0 })); }
    let cp = sub(p, c);
    let (d5, d6) = (dot(ab, cp), dot(ac, cp));
    if d6 >= 0.0 && d5 <= d6 { return c; }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 { return add(a, mul(ac, if d2 > d6 { d2 / (d2 - d6) } else { 0.0 })); }
    let va = d3 * d6 - d5 * d4;
    let (e, g) = (d4 - d3, d5 - d6);
    if va <= 0.0 && e >= 0.0 && g >= 0.0 { return add(b, mul(sub(c, b), if e + g > 0.0 { e / (e + g) } else { 0.0 })); }
    let s = va + vb + vc;
    if s == 0.0 { return a; }
    add(a, add(mul(ab, vb / s), mul(ac, vc / s)))
}

/// A block while the grid is built: distance in voxels and the triangle it was measured to.
#[derive(Clone)]
struct Raw { d: [f32; 512], t: [u32; 512], /// Bit z of cross[axis][x * 8 + y]: a triangle lies between the voxel and the next one along the axis.
    cross: [[u8; 64]; 3] }
impl Raw { fn new() -> Raw { Raw { d: [f32::INFINITY; 512], t: [NONE; 512], cross: [[0; 64]; 3] } } }

struct Builder<'a> { mesh: &'a Mesh, inv: f64, shift: V3, b0: [i64; 3], nb: [usize; 3], table: Vec<u32>, raw: Vec<Raw>, pos: Vec<u32> }

fn vox_of(o: usize) -> [usize; 3] { [o >> 6, (o >> 3) & 7, o & 7] }

impl Builder<'_> {
    fn tri(&self, t: u32) -> [V3; 3] { self.mesh.corners(self.mesh.f[t as usize]).map(|p| mul(add(p, self.shift), self.inv)) }
    fn block_at(&self, b: usize) -> [usize; 3] { [b / (self.nb[1] * self.nb[2]), b / self.nb[2] % self.nb[1], b % self.nb[2]] }
    /// Voxel index of the first voxel of a block.
    fn origin(&self, b: usize) -> [i64; 3] { let q = self.block_at(b); [0, 1, 2].map(|k| (q[k] as i64 + self.b0[k]) * 8) }
    fn point(&self, b: usize, o: usize) -> V3 { let (a, v) = (self.origin(b), vox_of(o)); [0, 1, 2].map(|k| (a[k] + v[k] as i64) as f64) }
    /// The 27 blocks around b (b must not lie on the border of the table; borders are always empty).
    fn around(&self, b: usize) -> [usize; 27] {
        let (sx, sy) = (self.nb[1] * self.nb[2], self.nb[2]);
        std::array::from_fn(|i| b + (i / 9) * sx + (i / 3 % 3) * sy + i % 3 - sx - sy - 1)
    }
    fn inner(&self, b: usize) -> bool { let q = self.block_at(b); (0..3).all(|k| q[k] > 0 && q[k] + 1 < self.nb[k]) }
}

/// Does the point lie in the triangle? A point on an edge shared by two triangles lies in exactly one of them.
fn hits(q: V2, t: [V2; 3]) -> bool {
    let side = |a: V2, b: V2| {
        let (a, b, flip) = if a <= b { (a, b, false) } else { (b, a, true) };      // the same numbers for both triangles
        ((b[0] - a[0]) * (q[1] - a[1]) - (b[1] - a[1]) * (q[0] - a[0]) >= 0.0) != flip
    };
    let s = side(t[0], t[1]);
    s == side(t[1], t[2]) && s == side(t[2], t[0])
}

/// Position (block among the 27 around, voxel in it) of the voxel at v + d, v in a block.
fn step(v: [usize; 3], d: [i32; 3]) -> (usize, usize) {
    let mut b = 0;
    let mut o = 0;
    for k in 0..3 {
        let q = v[k] as i32 + d[k] + 8;
        b = b * 3 + (q >> 3) as usize;
        o = o * 8 + (q & 7) as usize;
    }
    (b, o)
}

fn neighbours26() -> &'static [[i32; 3]; 26] {
    static N: OnceLock<[[i32; 3]; 26]> = OnceLock::new();
    N.get_or_init(|| {
        let mut n = [[0; 3]; 26];
        let mut c = 0;
        for i in 0..27 { if i != 13 { n[c] = [i / 9 - 1, i / 3 % 3 - 1, i % 3 - 1]; c += 1; } }
        n
    })
}

/// Rows of bits along z: which voxels of a set have one of the set among themselves and their 26 neighbours.
/// rows: 10 x 10 rows of 10 bits, a block with one voxel around it.
fn dilate26(rows: &[u16; 100]) -> [u8; 64] {
    let s: [u16; 100] = std::array::from_fn(|i| rows[i] | rows[i] << 1 | rows[i] >> 1);
    std::array::from_fn(|i| {
        let c = (i / 8 + 1) * 10 + i % 8 + 1;
        let r = [c - 11, c - 10, c - 9, c - 1, c, c + 1, c + 9, c + 10, c + 11].iter().fold(0, |a, &q| a | s[q]);
        (r >> 1) as u8
    })
}

/// Rows of a block and one voxel around it, from a function giving the 8 bits along z of row (x, y) of each of the 27 blocks.
fn padded(row: impl Fn(usize, usize) -> u8) -> [u16; 100] {
    std::array::from_fn(|i| {
        let (x, y) = (i / 10 + 7, i % 10 + 7);
        let (b, r) = ((x >> 3) * 9 + (y >> 3) * 3, (x & 7) * 8 + (y & 7));
        (row(b, r) as u16 >> 7) | (row(b + 1, r) as u16) << 1 | (row(b + 2, r) as u16 & 1) << 9
    })
}

impl Sdf {
    /// Distances are kept up to `half` voxels from the surface. The mesh is moved by `shift` mm first.
    pub fn build(mesh: &Mesh, h: f64, half: f64, shift: V3) -> Sdf {
        let (lo, hi) = mesh.bounds();
        let r = half + 2.0;
        let (mut b0, mut nb) = ([0i64; 3], [1usize; 3]);
        if !mesh.v.is_empty() {
            for k in 0..3 {
                b0[k] = (((lo[k] + shift[k]) / h - r).floor() as i64 >> 3) - 1;
                nb[k] = ((((hi[k] + shift[k]) / h + r).ceil() as i64 >> 3) + 2 - b0[k]) as usize;
            }
        }
        let n = nb[0] * nb[1] * nb[2];
        let mut g = Builder { mesh, inv: 1.0 / h, shift, b0, nb, table: vec![IN; n], raw: vec![], pos: vec![] };
        g.rasterize();
        g.widen(half as f32);
        let out = g.flood();
        let data = g.signs(out, h, half);
        Sdf { h, bg: (half * h) as f32, b0, nb, table: g.table, data }
    }

    /// From a dense array of distances (x major, z fastest); lo = index of its first sample.
    pub fn from_dense(h: f64, lo: [i64; 3], n: [usize; 3], d: &[f32]) -> Sdf {
        let b0 = lo.map(|x| (x >> 3) - 1);
        let nb: [usize; 3] = std::array::from_fn(|k| (((lo[k] + n[k] as i64) >> 3) + 2 - b0[k]) as usize);
        let mut s = Sdf { h, bg: 10.0, b0, nb, table: vec![OUT; nb[0] * nb[1] * nb[2]], data: vec![] };
        for i in 0..n[0] { for j in 0..n[1] { for k in 0..n[2] {
            let q = [lo[0] + i as i64, lo[1] + j as i64, lo[2] + k as i64];
            let b = s.block_of(q).unwrap();
            if s.table[b] == OUT { s.table[b] = s.data.len() as u32; s.data.push([10.0; 512]); }
            let o = (q[0] & 7) * 64 + (q[1] & 7) * 8 + (q[2] & 7);
            s.data[s.table[b] as usize][o as usize] = d[(i * n[1] + j) * n[2] + k];
        } } }
        s
    }

    #[inline]
    fn block_of(&self, q: [i64; 3]) -> Option<usize> {
        let mut b = 0;
        for k in 0..3 {
            let x = (q[k] >> 3) - self.b0[k];
            if x < 0 || x >= self.nb[k] as i64 { return None; }
            b = b * self.nb[k] + x as usize;
        }
        Some(b)
    }

    #[inline]
    pub fn get(&self, i: i64, j: i64, k: i64) -> f32 {
        match self.block_of([i, j, k]).map(|b| self.table[b]) {
            None | Some(OUT) => self.bg,
            Some(IN) => -self.bg,
            Some(b) => self.data[b as usize][((i & 7) * 64 + (j & 7) * 8 + (k & 7)) as usize],
        }
    }

    /// The samples (lo.x + i, lo.y + j, k) for i < nx, j < ny.
    pub fn layer(&self, lo: [i64; 2], nx: usize, ny: usize, k: i64, out: &mut Vec<f32>) {
        out.clear();
        out.resize(nx * ny, self.bg);
        let (x0, y0) = (self.b0[0] * 8, self.b0[1] * 8);
        for bx in 0..self.nb[0] { for by in 0..self.nb[1] {
            let (ax, ay) = (x0 + bx as i64 * 8 - lo[0], y0 + by as i64 * 8 - lo[1]);
            let Some(b) = self.block_of([ax + lo[0], ay + lo[1], k]) else { return };
            let t = self.table[b];
            if t == OUT { continue; }
            let (jb, je) = (ay.clamp(0, ny as i64), (ay + 8).clamp(0, ny as i64));
            for i in ax.clamp(0, nx as i64)..(ax + 8).clamp(0, nx as i64) {
                let row = &mut out[i as usize * ny..][..ny];
                if t == IN { row[jb as usize..je as usize].fill(-self.bg); continue; }
                let d = &self.data[t as usize];
                let o = ((i - ax) * 64 + (k & 7)) as usize;
                for j in jb..je { row[j as usize] = d[o + (j - ay) as usize * 8]; }
            }
        } }
    }
}

impl Builder<'_> {
    /// Exact distances for all voxels within one voxel of a triangle.
    fn rasterize(&mut self) {
        let mut pairs: Vec<(u32, u32)> = (0..self.mesh.f.len() as u32).into_par_iter().flat_map_iter(|t| {
            let p = self.tri(t);
            let lo: [i64; 3] = std::array::from_fn(|k| ((p[0][k].min(p[1][k]).min(p[2][k]) - 1.0).ceil() as i64 >> 3) - self.b0[k]);
            let hi: [i64; 3] = std::array::from_fn(|k| ((p[0][k].max(p[1][k]).max(p[2][k]) + 1.0).floor() as i64 >> 3) - self.b0[k]);
            let n = unit(cross(sub(p[1], p[0]), sub(p[2], p[0])));
            let big = (0..3).any(|k| hi[k] > lo[k] + 1);
            let mut o = Vec::new();
            for x in lo[0]..=hi[0] { for y in lo[1]..=hi[1] { for z in lo[2]..=hi[2] {
                let b = (x as usize * self.nb[1] + y as usize) * self.nb[2] + z as usize;
                if big {                             // a large slanted triangle passes only few of the blocks around it
                    let c = add(self.point(b, 0), [3.5; 3]);
                    if dot(sub(c, p[0]), n).abs() > 7.1 || dist2(c, closest(c, p)) > 7.1 * 7.1 { continue; }
                }
                o.push((b as u32, t));
            } } }
            o
        }).collect();
        pairs.par_sort_unstable();
        let groups: Vec<&[(u32, u32)]> = pairs.chunk_by(|a, b| a.0 == b.0).collect();
        let done: Vec<(u32, Raw)> = groups.par_iter().filter_map(|g| {
            let mut r = Raw::new();
            let a = self.origin(g[0].0 as usize);
            for &(_, t) in *g {
                let p = self.tri(t);
                let n = unit(cross(sub(p[1], p[0]), sub(p[2], p[0])));
                let lo: [i64; 3] = std::array::from_fn(|k| ((p[0][k].min(p[1][k]).min(p[2][k]) - 1.0).ceil() as i64 - a[k]).max(0));
                let hi: [i64; 3] = std::array::from_fn(|k| ((p[0][k].max(p[1][k]).max(p[2][k]) + 1.0).floor() as i64 - a[k]).min(7));
                for x in lo[0]..=hi[0] { for y in lo[1]..=hi[1] { for z in lo[2]..=hi[2] {
                    let q = [(a[0] + x) as f64, (a[1] + y) as f64, (a[2] + z) as f64];
                    if dot(sub(q, p[0]), n).abs() > 1.0 { continue; }
                    let d = dist(q, closest(q, p)) as f32;
                    let o = (x * 64 + y * 8 + z) as usize;
                    if d <= 1.0 && d < r.d[o] { r.d[o] = d; r.t[o] = t; }
                } } }
                for axis in 0..3 {                   // grid lines along the axis that pass through the triangle
                    let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
                    if n[axis] == 0.0 { continue; }
                    for i in lo[u]..=hi[u] { for j in lo[v]..=hi[v] {
                        let q = [(a[u] + i) as f64, (a[v] + j) as f64];
                        if !hits(q, p.map(|c| [c[u], c[v]])) { continue; }
                        let w = p[0][axis] - ((q[0] - p[0][u]) * n[u] + (q[1] - p[0][v]) * n[v]) / n[axis];
                        let k = w.floor() as i64 - a[axis];
                        if !(0..8).contains(&k) { continue; }
                        let mut c = [0; 3];
                        (c[axis], c[u], c[v]) = (k as usize, i as usize, j as usize);
                        r.cross[axis][c[0] * 8 + c[1]] |= 1 << c[2];
                    } }
                }
            }
            r.t.iter().any(|&t| t != NONE).then_some((g[0].0, r))
        }).collect();
        for (b, r) in done { self.push(b, r); }
    }

    fn push(&mut self, b: u32, r: Raw) { self.table[b as usize] = self.raw.len() as u32; self.pos.push(b); self.raw.push(r); }
    fn at(&self, b: usize) -> Option<&Raw> { self.raw.get(self.table[b] as usize) }

    /// Distances outwards from the known voxels, one voxel per round: a new voxel measures to the triangles of its neighbours.
    fn widen(&mut self, half: f32) {
        let mut active: Vec<u32> = self.pos.clone();
        for round in 2..=half.ceil() as usize {
            // nearer voxels first: whoever is further out than this waits until its neighbours have settled
            let reach = half.min(round as f32);
            let mut todo: Vec<u32> = active.par_iter().flat_map_iter(|&b| self.around(b as usize)).map(|b| b as u32).collect();
            todo.par_sort_unstable();
            todo.dedup();
            type News = (u32, Vec<(u16, f32, u32)>);
            let new: Vec<News> = todo.par_iter().filter_map(|&b| {
                if !self.inner(b as usize) { return None; }
                let nb = self.around(b as usize).map(|q| self.at(q));
                let row = |q: usize, r: usize| nb[q].map_or(0, |a| (0..8).fold(0u8, |m, z| m | ((a.t[r * 8 + z] != NONE) as u8) << z));
                let near = dilate26(&padded(row));
                let mut o = Vec::new();
                let mut later = false;
                for (r, &bits) in near.iter().enumerate() {
                    let mut m = bits & !row(13, r);
                    while m != 0 {
                        let v = r * 8 + m.trailing_zeros() as usize;
                        m &= m - 1;
                        let p = self.point(b as usize, v);
                        let mut seen = [NONE; 26];
                        let mut n = 0;
                        let mut best = (half + 1e-6, NONE);
                        for &d in neighbours26() {
                            let (q, w) = step(vox_of(v), d);
                            let t = nb[q].map_or(NONE, |a| a.t[w]);
                            if t == NONE || seen[..n].contains(&t) { continue; }
                            seen[n] = t;
                            n += 1;
                            let e = dist(p, closest(p, self.tri(t))) as f32;
                            if e < best.0 { best = (e, t); }
                        }
                        if best.1 == NONE { continue; }
                        if best.0 <= reach { o.push((v as u16, best.0, best.1)); } else { later = true; }
                    }
                }
                (later || !o.is_empty()).then_some((b, o))
            }).collect();
            active = new.iter().map(|n| n.0).collect();
            for (b, list) in new {
                if list.is_empty() { continue; }
                if self.table[b as usize] == IN { self.push(b, Raw::new()); }
                let r = &mut self.raw[self.table[b as usize] as usize];
                for (v, d, t) in list { r.d[v as usize] = d; r.t[v as usize] = t; }
            }
        }
    }

    /// What can be reached from the outside: marks empty blocks OUT and returns the reached voxels of the others.
    fn flood(&mut self) -> Vec<[u8; 64]> {
        let free: Vec<[u8; 64]> = self.raw.par_iter()
            .map(|a| std::array::from_fn(|r| (0..8).fold(0u8, |m, z| m | ((a.d[r * 8 + z] > BARRIER) as u8) << z))).collect();
        let mut out = vec![[0u8; 64]; self.raw.len()];
        let mut wait = vec![[0u8; 64]; self.raw.len()];
        let (sx, sy) = (self.nb[1] * self.nb[2], self.nb[2]);
        self.table[0] = OUT;
        let mut queue = std::collections::VecDeque::from([0usize]);
        while let Some(b) = queue.pop_front() {
            let t = self.table[b];
            let new: [u8; 64] = if t == OUT { [255; 64] } else {
                let t = t as usize;
                let w = std::mem::replace(&mut wait[t], [0; 64]);
                let mut s = w;
                loop {
                    let p = s;
                    for r in 0..64 {
                        let mut m = s[r];
                        if r >= 8 { m |= s[r - 8]; }
                        if r < 56 { m |= s[r + 8]; }
                        if r % 8 > 0 { m |= s[r - 1]; }
                        if r % 8 < 7 { m |= s[r + 1]; }
                        m |= m << 1 | m >> 1;
                        s[r] = m & free[t][r];
                    }
                    if s == p { break; }
                }
                for r in 0..64 { s[r] &= !out[t][r]; out[t][r] |= s[r]; }
                s
            };
            let q = self.block_at(b);
            let mut go = |ok: bool, c: usize, row: &dyn Fn(usize) -> u8| {
                if !ok { return; }
                let m: [u8; 64] = std::array::from_fn(row);
                if m == [0; 64] { return; }
                match self.table[c] {
                    OUT => {}
                    IN => { self.table[c] = OUT; queue.push_back(c); }
                    t => {
                        let t = t as usize;
                        let w = &mut wait[t];
                        let queued = *w != [0; 64];
                        for r in 0..64 { w[r] |= m[r] & free[t][r] & !out[t][r]; }
                        if !queued && *w != [0; 64] { queue.push_back(c); }
                    }
                }
            };
            go(q[0] > 0, b.wrapping_sub(sx), &|r| if r >= 56 { new[r - 56] } else { 0 });
            go(q[0] + 1 < self.nb[0], b + sx, &|r| if r < 8 { new[r + 56] } else { 0 });
            go(q[1] > 0, b.wrapping_sub(sy), &|r| if r % 8 == 7 { new[r - 7] } else { 0 });
            go(q[1] + 1 < self.nb[1], b + sy, &|r| if r % 8 == 0 { new[r + 7] } else { 0 });
            go(q[2] > 0, b.wrapping_sub(1), &|r| new[r] << 7);
            go(q[2] + 1 < self.nb[2], b + 1, &|r| new[r] >> 7);
        }
        out
    }

    /// Signed values in mm.
    fn signs(&self, mut out: Vec<[u8; 64]>, h: f64, half: f64) -> Vec<[f32; 512]> {
        const X: usize = 9;                             // steps between the 27 blocks around one
        const Y: usize = 3;
        for _ in 0..3 {                                 // few steps only: through a crack in the mesh this must not lead far
            let new: Vec<[u8; 64]> = self.pos.par_iter().zip(&self.raw).enumerate().map(|(i, (&b, a))| {
                let nb = self.around(b as usize).map(|q| self.table[q]);
                // the row (x, y) of a block that can be left towards the next voxel along the axis, and what is outside
                let get = |q: usize, r: usize| match nb[q] { OUT => 255, IN => 0, t => out[t as usize][r] };
                let wall = |q: usize, axis: usize, r: usize| self.raw.get(nb[q] as usize).map_or(0, |a| a.cross[axis][r]);
                std::array::from_fn(|r| {
                    let (x, y) = (r / 8, r % 8);
                    let (q, s) = if x > 0 { (13, r - 8) } else { (13 - X, r + 56) };
                    let mut m = get(q, s) & !wall(q, 0, s);
                    let (q, s) = if x < 7 { (13, r + 8) } else { (13 + X, r - 56) };
                    m |= get(q, s) & !a.cross[0][r];
                    let (q, s) = if y > 0 { (13, r - 1) } else { (13 - Y, r + 7) };
                    m |= get(q, s) & !wall(q, 1, s);
                    let (q, s) = if y < 7 { (13, r + 1) } else { (13 + Y, r - 7) };
                    m |= get(q, s) & !a.cross[1][r];
                    let o = out[i][r];
                    m |= (o & !a.cross[2][r]) << 1 | (get(12, r) & !wall(12, 2, r)) >> 7;
                    m |= (o >> 1 | get(14, r) << 7) & !a.cross[2][r];
                    let near = (0..8).fold(0u8, |m, z| m | ((a.d[r * 8 + z] <= BARRIER) as u8) << z);
                    o | m & near
                })
            }).collect();
            out = new;
        }
        self.raw.par_iter().zip(&out).map(|(a, o)| std::array::from_fn(|v| {
            let x = (if a.t[v] == NONE { half } else { a.d[v] as f64 } * h) as f32;
            // a sample can lie exactly on a triangle inside the solid (two parts that share a face): never 0 there
            if o[v >> 3] >> (v & 7) & 1 != 0 { x } else { -x.max(1e-6) }
        })).collect()
    }
}

// ------------------------------------------------------------ marching cubes
// Corner c of a cell sits at (c & 1, c >> 1 & 1, c >> 2 & 1); edge e = 4 * axis + number, see EDGES.

struct Table { tris: Vec<Vec<[u8; 3]>>, edges: [(u8, u8); 12] }

/// Triangles for each of the 256 ways the corners of a cell can lie inside or outside.
///
/// On a face with two opposite corners inside, these are always kept apart, whichever cell looks at the face:
/// neighbouring cells agree and the surface has no holes. Diagonals that run within a face are avoided, since the
/// neighbour could have the same one and the edge would get four triangles.
fn table() -> &'static Table {
    static T: OnceLock<Table> = OnceLock::new();
    T.get_or_init(|| {
        let mut edges = [(0u8, 0u8); 12];
        let mut n = 0;
        for a in 0..3 { for c in 0..8u8 { if c >> a & 1 == 0 { edges[n] = (c, c | 1 << a); n += 1; } } }
        let edge = |a: u8, b: u8| edges.iter().position(|&e| e == (a.min(b), a.max(b))).unwrap() as u8;
        let faces: [[u8; 4]; 6] = [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]];   // counterclockwise from outside
        let on_face = |a: u8, b: u8| faces.iter().any(|f| [a, b].iter().all(|&e| { let (p, q) = edges[e as usize]; f.contains(&p) && f.contains(&q) }));
        /// Fewest diagonals within a face for the polygon l[i..=j], and its triangles.
        fn cut(l: &[u8], i: usize, j: usize, bad: &dyn Fn(u8, u8) -> bool) -> (u32, Vec<[u8; 3]>) {
            if j < i + 2 { return (0, vec![]); }
            (i + 1..j).map(|k| {
                let (a, mut t) = cut(l, i, k, bad);
                let (b, u) = cut(l, k, j, bad);
                t.extend(u);
                t.push([l[i], l[j], l[k]]);
                (a + b + (k > i + 1 && bad(l[i], l[k])) as u32 + (j > k + 1 && bad(l[k], l[j])) as u32, t)
            }).min_by_key(|x| x.0).unwrap()
        }
        let tris = (0..256u32).map(|m| {
            let ins = |c: u8| m >> c & 1 != 0;
            let mut next = [u8::MAX; 12];
            for f in faces { for i in 0..4 {
                if ins(f[i]) || !ins(f[(i + 1) % 4]) { continue; }          // a run of inside corners starts here
                let mut j = i + 1;
                while ins(f[(j + 1) % 4]) { j += 1; }
                next[edge(f[j % 4], f[(j + 1) % 4]) as usize] = edge(f[i], f[(i + 1) % 4]);
            } }
            let mut t = vec![];
            for s in 0..12 {
                if next[s] == u8::MAX { continue; }
                let mut l = vec![];
                let mut e = s;
                while next[e] != u8::MAX { l.push(e as u8); e = std::mem::replace(&mut next[e], u8::MAX) as usize; }
                let (n, c) = cut(&l, 0, l.len() - 1, &on_face);
                assert_eq!(n, 0, "cell {m}: no clean cut of {l:?}");
                t.extend(c);
            }
            t
        }).collect();
        Table { tris, edges }
    })
}

impl Sdf {
    /// The zero surface as a closed mesh with outward normals, in mm (minus `shift`).
    pub fn surface(&self, shift: V3) -> Mesh {
        let tb = table();
        let n = self.table.len();
        let st = [self.nb[1] * self.nb[2], self.nb[2], 1];
        // blocks that may hold cells or crossing edges; the border of the table is always outside
        let blocks: Vec<usize> = (0..n).into_par_iter().filter(|&b| {
            let q = [b / st[0], b / st[1] % self.nb[1], b % self.nb[2]];
            (0..3).all(|k| q[k] + 1 < self.nb[k]) && (0..8).any(|c| self.table[b + (0..3).map(|k| (c >> k & 1) * st[k]).sum::<usize>()] < IN)
        }).collect();
        let vals = |b: usize| -> Box<[f32; 729]> {
            let near: [u32; 8] = std::array::from_fn(|c| self.table[b + (0..3).map(|k| (c >> k & 1) * st[k]).sum::<usize>()]);
            let mut o = Box::new([0f32; 729]);
            for (i, x) in o.iter_mut().enumerate() {
                let v = [i / 81, i / 9 % 9, i % 9];
                let c = (v[0] >> 3) | (v[1] >> 3) << 1 | (v[2] >> 3) << 2;
                *x = match near[c] { OUT => self.bg, IN => -self.bg, t => self.data[t as usize][(v[0] & 7) * 64 + (v[1] & 7) * 8 + (v[2] & 7)] };
            }
            o
        };
        const S9: [usize; 3] = [81, 9, 1];
        let at9 = |v: usize| (v >> 6) * 81 + (v >> 3 & 7) * 9 + (v & 7);
        // vertices: one per crossing edge, owned by the voxel at its lower end
        let made: Vec<([[u64; 8]; 3], Vec<V3>)> = blocks.par_iter().map(|&b| {
            let d = vals(b);
            let q = [b / st[0], b / st[1] % self.nb[1], b % self.nb[2]];
            let (mut bits, mut pts) = ([[0u64; 8]; 3], vec![]);
            for a in 0..3 { for v in 0..512 {
                let (x, y) = (d[at9(v)], d[at9(v) + S9[a]]);
                if (x < 0.0) == (y < 0.0) { continue; }
                bits[a][v >> 6] |= 1 << (v & 63);
                let w = vox_of(v);
                let mut p: V3 = std::array::from_fn(|k| ((self.b0[k] + q[k] as i64) * 8 + w[k] as i64) as f64);
                p[a] += (x as f64 / (x as f64 - y as f64)).clamp(0.02, 0.98);      // no triangles of zero size
                pts.push(sub(mul(p, self.h), shift));
            } }
            (bits, pts)
        }).collect();
        let mut slot = vec![u32::MAX; n];
        let mut first = vec![0u32; made.len()];
        let mut total = 0;
        for (i, (_, p)) in made.iter().enumerate() { slot[blocks[i]] = i as u32; first[i] = total; total += p.len() as u32; }
        let id = |b: usize, a: usize, v: usize| -> u32 {
            let i = slot[b] as usize;
            let bits = &made[i].0;
            let mut c = first[i];
            for w in &bits[..a] { c += w.iter().map(|x| x.count_ones()).sum::<u32>(); }
            c += bits[a][..v >> 6].iter().map(|x| x.count_ones()).sum::<u32>();
            c + (bits[a][v >> 6] & ((1u64 << (v & 63)) - 1)).count_ones()
        };
        let f: Vec<[u32; 3]> = blocks.par_iter().flat_map_iter(|&b| {
            let d = vals(b);
            let mut o = vec![];
            for v in 0..512 {
                let c0 = at9(v);
                let m = (0..8).fold(0usize, |m, c| m | ((d[c0 + (c & 1) * 81 + (c >> 1 & 1) * 9 + (c >> 2)] < 0.0) as usize) << c);
                for t in &tb.tris[m] {
                    o.push(t.map(|e| {
                        let c = tb.edges[e as usize].0 as usize;
                        let w = vox_of(v);
                        let q: [usize; 3] = std::array::from_fn(|k| w[k] + (c >> k & 1));
                        let nb = b + (0..3).map(|k| (q[k] >> 3) * st[k]).sum::<usize>();
                        id(nb, e as usize / 4, (q[0] & 7) * 64 + (q[1] & 7) * 8 + (q[2] & 7))
                    }));
                }
            }
            o
        }).collect();
        Mesh { v: made.into_iter().flat_map(|m| m.1).collect(), f }
    }
}

// ------------------------------------------------------------- box of samples
/// Distances of a mesh on a box of samples; sample (i, j, k) sits at (lo + (i, j, k)) * h - shift.
pub struct Vox {
    pub sdf: Sdf,
    pub h: f64,
    pub shift: V3,
    pub lo: [i64; 3],
    pub nx: usize,
    pub ny: usize,
    pub nz: usize,
}

/// Flat faces at round heights (a base lifted by exactly 5 mm ...) must not coincide with a plane of samples.
pub const OFF_GRID: V3 = [0.37, 0.41, 0.5];

impl Vox {
    /// shift in voxels.
    pub fn new(mesh: &Mesh, h: f64, half: f64, pad: i64, shift: V3) -> Vox {
        let shift = mul(shift, h);
        let (a, b) = if mesh.v.is_empty() { ([0.0; 3], [0.0; 3]) } else { mesh.bounds() };
        let mut lo: [i64; 3] = std::array::from_fn(|k| ((a[k] + shift[k]) / h).floor() as i64 - pad);
        let hi: [i64; 3] = std::array::from_fn(|k| ((b[k] + shift[k]) / h).ceil() as i64 + pad);
        lo[2] = lo[2].min(0);
        let n: [usize; 3] = std::array::from_fn(|k| (hi[k] - lo[k] + 1) as usize);
        Vox { sdf: Sdf::build(mesh, h, half, shift), h, shift, lo, nx: n[0], ny: n[1], nz: n[2] }
    }
    pub fn at(&self, i: i64, j: i64, k: i64) -> f32 { self.sdf.get(self.lo[0] + i, self.lo[1] + j, self.lo[2] + k) }
    pub fn layer(&self, k: usize, out: &mut Vec<f32>) { self.sdf.layer([self.lo[0], self.lo[1]], self.nx, self.ny, self.lo[2] + k as i64, out) }
    pub fn x(&self, i: f64) -> f64 { (i + self.lo[0] as f64) * self.h - self.shift[0] }
    pub fn y(&self, j: f64) -> f64 { (j + self.lo[1] as f64) * self.h - self.shift[1] }
    pub fn z(&self, k: f64) -> f64 { (k + self.lo[2] as f64) * self.h - self.shift[2] }
    pub fn world(&self, i: i64, j: i64, k: i64) -> V3 { [self.x(i as f64), self.y(j as f64), self.z(k as f64)] }

    /// (point on the surface next to the voxel, surface normal there); None if the distances give no direction.
    pub fn surface_at(&self, i: i64, j: i64, k: i64) -> Option<(V3, V3)> {
        let g = [self.at(i + 1, j, k) - self.at(i - 1, j, k), self.at(i, j + 1, k) - self.at(i, j - 1, k), self.at(i, j, k + 1) - self.at(i, j, k - 1)].map(f64::from);
        let l = norm(g);
        if l <= 1e-9 { return None; }
        let n = mul(g, 1.0 / l);
        Some((sub(self.world(i, j, k), mul(n, self.at(i, j, k) as f64)), n))
    }

    /// Calls f(k, samples of layer k) from the bottom up; the layers are read in parallel, 32 at a time.
    pub fn each_layer(&self, mut f: impl FnMut(usize, &[f32])) {
        let mut buf: Vec<Vec<f32>> = vec![vec![]; 32];
        for z0 in (0..self.nz).step_by(32) {
            buf.par_iter_mut().enumerate().for_each(|(i, b)| if z0 + i < self.nz { self.layer(z0 + i, b) });
            for (i, b) in buf.iter().enumerate().take(self.nz - z0) { f(z0 + i, b); }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn edges_ok(m: &Mesh) -> bool {
        let mut e: Vec<(u32, u32)> = m.f.iter().flat_map(|f| [(f[0], f[1]), (f[1], f[2]), (f[2], f[0])]).collect();
        e.sort();
        let n = e.len();
        e.dedup();
        e.len() == n && e.iter().all(|&(a, b)| e.binary_search(&(b, a)).is_ok())
    }

    #[test]
    fn random_signs_give_a_closed_surface() {
        let mut r = Rng(1);
        let n = 20;
        let d: Vec<f32> = (0..n * n * n).map(|i| {
            let v = [i / (n * n), i / n % n, i % n];
            if v.iter().any(|&x| x == 0 || x == n - 1) { 1.0 } else { r.next() as f32 - 0.5 }
        }).collect();
        let m = Sdf::from_dense(1.0, [-3, 0, 5], [n; 3], &d).surface([0.0; 3]);
        assert!(m.f.len() > 1000 && edges_ok(&m));
        assert!(m.volume_cm3() > 0.0 && m.clone().outward().f == m.f);
    }

    #[test]
    fn ball_keeps_its_volume_and_distances() {
        let n = 64;
        let d: Vec<f32> = (0..n * n * n).map(|i| {
            let v = [i / (n * n), i / n % n, i % n].map(|x| x as f64 * 0.4 - 12.6);
            (norm(v) - 10.0) as f32
        }).collect();
        let m = Sdf::from_dense(0.4, [0; 3], [n; 3], &d).surface([12.6; 3]);
        assert!((m.volume_cm3() - 4.18879).abs() < 0.02, "{}", m.volume_cm3());
        let s = Sdf::build(&m, 0.25, 4.0, [0.0; 3]);
        for i in -48..48i64 { for j in -48..48i64 {
            let (x, q) = (s.get(i, j, 7), norm([i as f64 * 0.25, j as f64 * 0.25, 1.75]) - 10.0);
            assert!((x as f64 - q.clamp(-1.0, 1.0)).abs() < 0.03, "{i} {j}: {x} {q}");
        } }
        assert!(edges_ok(&s.surface([0.0; 3])));
    }
}
