//! One closed shell out of many overlapping ones, and a mesh reducer that keeps it closed.
use crate::{geom::*, mesh::Mesh, sdf::Sdf};
use rayon::prelude::*;

/// Model and supports as ONE closed shell, for the slicer.
///
/// The supports are separate sticks that run through each other and into the model. A slicer that repairs such a file can
/// cut the sticks where they cross (seen with ELEGOO SatelLite: 104 "intersections" repaired, after which supports were
/// reported as islands). Here everything is turned into a signed distance on a grid of `voxel` mm and meshed again: one
/// surface, nothing crossing. Details smaller than `voxel` are rounded off, and closed cavities are filled.
///
/// The surface is meshed at full resolution and then reduced, moving it by about `simplify` mm at most.
pub fn solid_union(mesh: &Mesh, voxel: f64, simplify: f64) -> Mesh {
    let s = Sdf::build(mesh, voxel, 1.5, [0.0; 3]).surface([0.0; 3]);
    reduce_clean(s.largest_shell().0, simplify, voxel * 48.0)
}

/// Slicers merge points that are about this close (mm), which can damage a mesh.
const APART: f64 = 0.0105;

/// `reduce` for a file: coordinates that fit an STL, all points more than 0.01 mm apart, and no triangles that run
/// through each other. Both only happen where a gap or a wall is thinner than a voxel; there the points are smoothed.
pub fn reduce_clean(m: Mesh, tol: f64, cell: f64) -> Mesh {
    let mut m = reduce(m, tol, cell);
    let mut near = vec![];                  // neighbours of every vertex, only made if needed
    for round in 0..60 {
        push_apart(&mut m);
        m.v.par_iter_mut().for_each(|p| *p = p.map(|x| x as f32 as f64));
        let bad = crossings(&m);
        if bad.is_empty() { break; }
        if near.is_empty() {
            near = vec![vec![]; m.v.len()];
            for f in &m.f { for k in 0..3 { near[f[k] as usize].push(f[(k + 1) % 3]); } }     // closed: every neighbour once
        }
        let mut s: Vec<u32> = bad.iter().flat_map(|x| [x.0, x.1]).flat_map(|t| m.f[t as usize]).collect();
        if round >= 6 { for i in 0..s.len() { s.extend(&near[s[i] as usize]); } }
        s.sort_unstable();
        s.dedup();
        for _ in 0..2 {
            let to: Vec<V3> = s.iter().map(|&i| {
                let n = &near[i as usize];
                let c = mul(n.iter().fold([0.0; 3], |a, &j| add(a, m.v[j as usize])), 1.0 / n.len() as f64);
                let p = m.v[i as usize];
                let q = lerp(p, c, 0.5);
                if p[2] == 0.0 { [q[0], q[1], 0.0] } else { q }        // what stands on the plate stays there
            }).collect();
            for (&i, p) in s.iter().zip(to) { m.v[i as usize] = p; }
        }
    }
    m
}

/// Moves points apart that are closer than APART.
fn push_apart(m: &mut Mesh) {
    for _ in 0..20 {
        let near = in_cells(&m.v, 0.05, |&p| (p.map(|x| x - APART / 2.0), p.map(|x| x + APART / 2.0)), |i, j| dist2(m.v[i as usize], m.v[j as usize]) < APART * APART);
        if near.is_empty() { return; }
        for (i, j) in near {
            let (a, b) = (m.v[i as usize], m.v[j as usize]);
            let l = dist(a, b);
            if l >= APART { continue; }
            let d = if l > 1e-6 { mul(sub(b, a), 1.0 / l) } else { [0.0, 0.0, 1.0] };
            let by = (APART * 1.05 - l) / 2.0;
            m.v[i as usize] = sub(a, mul(d, by));
            m.v[j as usize] = add(b, mul(d, by));
        }
    }
}

/// All pairs i < j whose boxes overlap and that pass `test`, found with cubes of `cell` mm.
fn in_cells<T: Sync>(items: &[T], cell: f64, bounds: impl Fn(&T) -> (V3, V3) + Sync, test: impl Fn(u32, u32) -> bool + Sync) -> Vec<(u32, u32)> {
    let at = |p: V3| p.map(|x| (x / cell).floor() as i64);
    let mut all: Vec<([i32; 3], u32)> = items.par_iter().enumerate().flat_map_iter(|(i, t)| {
        let (lo, hi) = bounds(t);
        let (a, b) = (at(lo), at(hi));
        (a[0]..=b[0]).flat_map(move |x| (a[1]..=b[1]).flat_map(move |y| (a[2]..=b[2]).map(move |z| ([x as i32, y as i32, z as i32], i as u32))))
    }).collect();
    all.par_sort_unstable();
    let groups: Vec<&[([i32; 3], u32)]> = all.chunk_by(|a, b| a.0 == b.0).filter(|g| g.len() > 1).collect();
    let mut out: Vec<(u32, u32)> = groups.par_iter().flat_map_iter(|g| {
        let mut b: Vec<(V3, V3, u32)> = g.iter().map(|x| { let (lo, hi) = bounds(&items[x.1 as usize]); (lo, hi, x.1) }).collect();
        b.sort_unstable_by(|a, b| a.0[0].total_cmp(&b.0[0]));
        let mut out = vec![];
        for (i, x) in b.iter().enumerate() {
            for y in b[i + 1..].iter().take_while(|y| y.0[0] <= x.1[0]) {
                if (1..3).any(|k| y.0[k] > x.1[k] || x.0[k] > y.1[k]) { continue; }
                let (i, j) = (x.2.min(y.2), x.2.max(y.2));
                if test(i, j) { out.push((i, j)); }
            }
        }
        out
    }).collect();
    out.par_sort_unstable();
    out.dedup();
    out
}

/// Pairs of triangles without a common vertex that run through each other.
pub fn crossings(m: &Mesh) -> Vec<(u32, u32)> {
    let through = |p: V3, q: V3, t: [V3; 3]| {              // does the edge p-q go through the triangle?
        let (d, e1, e2) = (sub(q, p), sub(t[1], t[0]), sub(t[2], t[0]));
        let h = cross(d, e2);
        let det = dot(e1, h);
        if det.abs() < 1e-18 { return false; }
        let s = sub(p, t[0]);
        let u = dot(s, h) / det;
        let c = cross(s, e1);
        let (v, w) = (dot(d, c) / det, dot(e2, c) / det);
        u >= -1e-6 && v >= -1e-6 && u + v <= 1.0 + 1e-6 && (0.0..=1.0).contains(&w)
    };
    let bounds = |f: &[u32; 3]| -> (V3, V3) { let t = m.corners(*f); (std::array::from_fn(|k| t[0][k].min(t[1][k]).min(t[2][k])), std::array::from_fn(|k| t[0][k].max(t[1][k]).max(t[2][k]))) };
    in_cells(&m.f, 0.5, bounds, |i, j| {
        let (f, g) = (m.f[i as usize], m.f[j as usize]);
        if f.iter().any(|v| g.contains(v)) { return false; }
        let (p, q) = (m.corners(f), m.corners(g));
        (0..3).any(|k| through(p[k], p[(k + 1) % 3], q) || through(q[k], q[(k + 1) % 3], p))
    })
}

/// Number of edges that do not have exactly two faces, one on each side.
pub fn open_edges(m: &Mesh) -> usize {
    let mut e: Vec<(u32, u32, bool)> = m.f.par_iter().flat_map_iter(|f| [(f[0], f[1]), (f[1], f[2]), (f[2], f[0])]).map(|(a, b)| (a.min(b), a.max(b), a < b)).collect();
    e.par_sort_unstable();
    e.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)).filter(|g| g.len() != 2 || g[0].2 == g[1].2).count()
}

/// Weighted sum of squared distances to planes, as a function of the position relative to its vertex.
#[derive(Clone, Copy, Default)]
struct Quadric { a: [f32; 6], b: [f32; 3], c: f32, w: f32 }
impl Quadric {
    fn add_plane(&mut self, n: V3, d: f64, w: f64) {
        for (k, x) in [n[0] * n[0], n[0] * n[1], n[0] * n[2], n[1] * n[1], n[1] * n[2], n[2] * n[2]].iter().enumerate() { self.a[k] += (x * w) as f32; }
        for k in 0..3 { self.b[k] += (n[k] * d * w) as f32; }
        self.c += (d * d * w) as f32;
        self.w += w as f32;
    }
    fn times(&self, x: V3) -> V3 {
        let a = self.a.map(f64::from);
        [a[0] * x[0] + a[1] * x[1] + a[2] * x[2], a[1] * x[0] + a[3] * x[1] + a[4] * x[2], a[2] * x[0] + a[4] * x[1] + a[5] * x[2]]
    }
    fn at(&self, x: V3) -> f64 { (dot(x, self.times(x)) + 2.0 * dot(self.b.map(f64::from), x) + self.c as f64).max(0.0) }
    /// The same function seen from a vertex that lies at x.
    fn moved(&self, x: V3) -> Quadric {
        let ax = self.times(x);
        Quadric { b: std::array::from_fn(|k| self.b[k] + ax[k] as f32), c: self.at(x) as f32, ..*self }
    }
    fn plus(&self, o: &Quadric) -> Quadric {
        Quadric { a: std::array::from_fn(|k| self.a[k] + o.a[k]), b: std::array::from_fn(|k| self.b[k] + o.b[k]), c: self.c + o.c, w: self.w + o.w }
    }
}

/// Fewer triangles for (almost) the same surface: vertices are merged into a neighbour as long as the root mean square
/// distance to the planes of the original triangles around them stays below tol / 2. Closed meshes stay closed.
///
/// Works on cubes of `cell` mm in parallel; what lies on the border of a cube waits for the next round, which has the
/// cubes elsewhere.
pub fn reduce(mut m: Mesh, tol: f64, cell: f64) -> Mesh {
    let mut q = vec![Quadric::default(); m.v.len()];
    for &f in &m.f {
        let t = m.corners(f);
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        let l = norm(n);
        if l > 0.0 { for (k, &i) in f.iter().enumerate() { let n = mul(n, 1.0 / l); q[i as usize].add_plane(n, dot(n, sub(t[k], t[0])), l); } }
    }
    for round in 0..4 {
        let size = cell * [1.0, 1.0, 2.0, 2.0][round];
        let off = [0.0, 0.5, 0.25, 0.75][round];
        let key = |f: [u32; 3]| -> u64 {
            let t = m.corners(f);
            (0..3).fold(0, |a, k| a << 21 | (((t[0][k] + t[1][k] + t[2][k]) / 3.0 / size + off).floor() as i64 + (1 << 20)) as u64)
        };
        let mut order: Vec<(u64, u32)> = m.f.par_iter().enumerate().map(|(i, &f)| (key(f), i as u32)).collect();
        order.par_sort_unstable();
        const MANY: u64 = u64::MAX;
        let mut home = vec![0u64; m.v.len()];           // key + 1 of the cube that has all faces of the vertex
        for &(k, i) in &order { for v in m.f[i as usize] { let h = &mut home[v as usize]; *h = if *h == 0 || *h == k + 1 { k + 1 } else { MANY }; } }
        let groups: Vec<&[(u64, u32)]> = order.chunk_by(|a, b| a.0 == b.0).collect();
        let done: Vec<(Vec<[u32; 3]>, Vec<(u32, Quadric)>)> = groups.par_iter().map(|g| Patch::new(&m, &q, &home, g).run(tol)).collect();
        let mut num = vec![u32::MAX; m.v.len()];
        let (mut v, mut nq) = (vec![], vec![]);
        for (_, c) in &done { for &(i, x) in c { q[i as usize] = x; } }
        let mut f = Vec::with_capacity(m.f.len() / 2);
        for (faces, _) in done {
            for t in faces {
                f.push(t.map(|i| {
                    let n = &mut num[i as usize];
                    if *n == u32::MAX { *n = v.len() as u32; v.push(m.v[i as usize]); nq.push(q[i as usize]); }
                    *n
                }));
            }
        }
        m = Mesh { v, f };
        q = nq;
    }
    m
}

/// The faces of one cube. Vertices that also have faces elsewhere are locked: they stay where they are.
struct Patch { ids: Vec<u32>, p: Vec<V3>, q: Vec<Quadric>, locked: Vec<bool>, f: Vec<[u32; 3]>, dead: Vec<bool>, at: Vec<Vec<u32>> }

impl Patch {
    fn new(m: &Mesh, q: &[Quadric], home: &[u64], g: &[(u64, u32)]) -> Patch {
        let mut ids: Vec<u32> = g.iter().flat_map(|x| m.f[x.1 as usize]).collect();
        ids.sort_unstable();
        ids.dedup();
        let f: Vec<[u32; 3]> = g.iter().map(|x| m.f[x.1 as usize].map(|i| ids.binary_search(&i).unwrap() as u32)).collect();
        let mut at = vec![vec![]; ids.len()];
        for (i, t) in f.iter().enumerate() { for &v in t { at[v as usize].push(i as u32); } }
        let of = |i: &u32| *i as usize;
        Patch { p: ids.iter().map(|i| m.v[of(i)]).collect(), q: ids.iter().map(|i| q[of(i)]).collect(), locked: ids.iter().map(|i| home[of(i)] == u64::MAX).collect(), dead: vec![false; f.len()], f, at, ids }
    }

    fn ring(&self, v: u32, out: &mut Vec<u32>) {
        out.clear();
        for &t in &self.at[v as usize] { for &x in &self.f[t as usize] { if x != v && !out.contains(&x) { out.push(x); } } }
    }

    fn run(mut self, tol: f64) -> (Vec<[u32; 3]>, Vec<(u32, Quadric)>) {
        let (mut rv, mut ru) = (vec![], vec![]);
        for part in [0.02, 0.4, 1.0, 1.0] {              // the flattest places first
            let limit = (tol / 2.0 * part).powi(2);
            for v in 0..self.p.len() as u32 {
                let i = v as usize;
                if self.locked[i] || self.at[i].is_empty() { continue; }
                self.ring(v, &mut rv);
                if rv.len() != self.at[i].len() { continue; }       // not a simple fan of triangles
                let mut c: Vec<(f64, u32)> = rv.iter().filter_map(|&u| {
                    let (a, b) = (&self.q[i], &self.q[u as usize]);
                    let e = (a.at(sub(self.p[u as usize], self.p[i])) + b.c as f64) / (a.w + b.w).max(1e-30) as f64;
                    // very short edges have to go, even if that costs a little accuracy
                    let limit = if dist2(self.p[u as usize], self.p[i]) < 0.012 * 0.012 { limit.max(0.005 * 0.005) } else { limit };
                    (e <= limit).then_some((e, u))
                }).collect();
                c.sort_by(|a, b| a.0.total_cmp(&b.0));
                for (_, u) in c {
                    self.ring(u, &mut ru);
                    if !self.may_merge(v, u, &rv, &ru) { continue; }
                    self.merge(v, u);
                    break;
                }
            }
        }
        let f = self.f.iter().zip(&self.dead).filter(|x| !x.1).map(|x| x.0.map(|i| self.ids[i as usize])).collect();
        // faces elsewhere see a locked vertex too, but only this side changed it by what was merged into it: keeping
        // one of the two versions only makes the reducer a little less careful there
        (f, self.ids.iter().copied().zip(self.q).zip(&self.at).filter(|x| !x.1.is_empty()).map(|x| x.0).collect())
    }

    fn may_merge(&self, v: u32, u: u32, rv: &[u32], ru: &[u32]) -> bool {
        let shared = rv.iter().filter(|x| ru.contains(x)).count();
        if shared != 2 || rv.len() + ru.len() > 24 { return false; }        // else an edge would get more than two faces
        // an edge between two locked vertices may already exist outside this cube
        if self.locked[u as usize] && rv.iter().any(|&x| x != u && self.locked[x as usize] && !ru.contains(&x)) { return false; }
        let shape = |t: [V3; 3]| {
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            (n, norm(n) / dist2(t[0], t[1]).max(dist2(t[1], t[2])).max(dist2(t[2], t[0])).max(1e-30))
        };
        let (mut before, mut after) = (f64::INFINITY, f64::INFINITY);
        for &t in &self.at[v as usize] {
            let f = self.f[t as usize];
            let (n0, s0) = shape(f.map(|i| self.p[i as usize]));
            before = before.min(s0);
            if f.contains(&u) { continue; }
            let (n1, s1) = shape(f.map(|i| self.p[if i == v { u } else { i } as usize]));
            after = after.min(s1);
            if dot(n0, n1) < 0.8 * norm(n0) * norm(n1) || norm(n1) < 1e-9 { return false; }
        }
        after >= 0.05 || after >= before
    }

    fn merge(&mut self, v: u32, u: u32) {
        let (i, j) = (v as usize, u as usize);
        self.q[j] = self.q[j].plus(&self.q[i].moved(sub(self.p[j], self.p[i])));
        for t in std::mem::take(&mut self.at[i]) {
            let f = self.f[t as usize];
            if f.contains(&u) {
                self.dead[t as usize] = true;
                for x in f { if x != v { self.at[x as usize].retain(|&y| y != t); } }
            } else {
                self.f[t as usize] = f.map(|x| if x == v { u } else { x });
                self.at[j].push(t);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::shapes::*;

    #[test]
    fn overlapping_parts_become_one_closed_shell() {
        let a = Solid::new([-6.0; 3], [6.0; 3], 0.2).add(sphere([0.0; 3], 5.0)).mesh();
        let b = Solid::new([-3.0, -3.0, 0.0], [3.0, 3.0, 12.0], 0.2).add(cuboid([-2.0, -2.0, 1.0], [2.0, 2.0, 11.0])).mesh();
        let one = solid_union(&a.joined(&b), 0.1, 0.004);
        assert_eq!(open_edges(&one), 0);
        assert_eq!(one.shells().1, 1);
        assert!(crossings(&one).is_empty());
        assert!(!crossings(&a.joined(&b)).is_empty());
        assert!(one.f.iter().all(|&f| { let t = one.corners(f); (0..3).all(|k| dist(t[k], t[(k + 1) % 3]) > 0.01) }));
        let r = |z: f64| (25.0 - z * z).max(0.0).sqrt();       // ball + the part of the bar above it, by integration
        let n = 400;
        let over: f64 = (0..n * n).map(|i| {
            let (x, y) = ((i % n) as f64 / n as f64 * 4.0 - 2.0, (i / n) as f64 / n as f64 * 4.0 - 2.0);
            11.0 - r(x.hypot(y))
        }).sum::<f64>() * 16.0 / (n * n) as f64;
        let want = 4.0 / 3.0 * std::f64::consts::PI * 125.0 + over;
        assert!((one.volume_cm3() * 1000.0 - want).abs() < want * 0.005, "{} {want}", one.volume_cm3() * 1000.0);
        let full = Sdf::build(&a.joined(&b), 0.1, 1.5, [0.0; 3]).surface([0.0; 3]);
        assert!(one.f.len() * 3 < full.f.len(), "{} of {}", one.f.len(), full.f.len());
        let far = |a: &Mesh, b: &Mesh| { let s = Sdf::build(b, 0.05, 4.0, [0.0; 3]); a.v.iter().map(|p| { let q = p.map(|x| (x / 0.05).round() as i64); s.get(q[0], q[1], q[2]).abs() }).fold(0.0, f32::max) };
        assert!(far(&full, &one) < 0.055, "{}", far(&full, &one));      // half a diagonal of the measuring grid + the tolerance
    }
}
