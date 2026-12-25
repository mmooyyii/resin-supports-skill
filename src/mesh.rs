//! Triangle meshes and their files.
use crate::geom::*;
use rayon::prelude::*;
use serde_json::json;
use std::io::{self, BufWriter, Write};
use std::path::Path;

#[derive(Clone, Default)]
pub struct Mesh {
    /// Vertices in mm.
    pub v: Vec<V3>,
    pub f: Vec<[u32; 3]>,
}

fn bad(msg: String) -> io::Error { io::Error::new(io::ErrorKind::InvalidData, msg) }

/// Gives equal keys the same number, numbered in sorted order. Returns (first position of every key, number per key).
pub fn weld<K: Ord + Copy + Send + Sync>(keys: &[K]) -> (Vec<u32>, Vec<u32>) {
    let mut o: Vec<u32> = (0..keys.len() as u32).collect();
    o.par_sort_unstable_by_key(|&i| (keys[i as usize], i));
    let mut first: Vec<u32> = Vec::new();
    let mut id = vec![0u32; keys.len()];
    for &i in &o {
        if first.last().is_none_or(|&l| keys[l as usize] != keys[i as usize]) { first.push(i); }
        id[i as usize] = first.len() as u32 - 1;
    }
    (first, id)
}

impl Mesh {
    pub fn corners(&self, f: [u32; 3]) -> [V3; 3] { [self.v[f[0] as usize], self.v[f[1] as usize], self.v[f[2] as usize]] }

    pub fn bounds(&self) -> (V3, V3) {
        let (mut a, mut b) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in &self.v { for k in 0..3 { a[k] = a[k].min(p[k]); b[k] = b[k].max(p[k]); } }
        (a, b)
    }

    /// Six times the signed volume in mm3, summed per triangle.
    fn vol6(&self) -> f64 { self.f.iter().map(|&f| { let [a, b, c] = self.corners(f); dot(a, cross(b, c)) }).sum() }
    pub fn volume_cm3(&self) -> f64 { self.vol6().abs() / 6000.0 }

    /// Faces wound so that the normals point out of the solid (flips all of them if the volume is negative).
    pub fn outward(mut self) -> Mesh {
        if self.vol6() < 0.0 { for f in &mut self.f { f.swap(0, 2); } }
        self
    }

    /// Moved so that the lowest point is at z = lift.
    pub fn lifted(mut self, lift: f64) -> Mesh {
        let z = self.bounds().0[2] - lift;
        for p in &mut self.v { p[2] -= z; }
        self
    }

    pub fn joined(&self, o: &Mesh) -> Mesh {
        let n = self.v.len() as u32;
        let mut m = self.clone();
        m.v.extend_from_slice(&o.v);
        m.f.extend(o.f.iter().map(|f| f.map(|i| i + n)));
        m
    }

    /// Connected-shell id (0, 1, ...) per face and the number of shells.
    pub fn shells(&self) -> (Vec<u32>, usize) {
        let mut p: Vec<u32> = (0..self.v.len() as u32).collect();
        fn find(p: &mut [u32], mut a: u32) -> u32 {
            while p[a as usize] != a { p[a as usize] = p[p[a as usize] as usize]; a = p[a as usize]; }
            a
        }
        for f in &self.f {
            let a = find(&mut p, f[0]);
            for &k in &f[1..] {
                let (a, b) = (find(&mut p, a), find(&mut p, k));
                p[a.max(b) as usize] = a.min(b);
            }
        }
        let mut num = vec![u32::MAX; self.v.len()];
        let mut n = 0;
        let ids = self.f.iter().map(|f| {
            let r = find(&mut p, f[0]) as usize;
            if num[r] == u32::MAX { num[r] = n; n += 1; }
            num[r]
        }).collect();
        (ids, n as usize)
    }

    /// Volume in mm3 of every shell; negative for a cavity.
    pub fn shell_volumes(&self) -> Vec<f64> {
        let (id, n) = self.shells();
        let mut v = vec![0.0; n];
        for (f, i) in self.f.iter().zip(id) { let [a, b, c] = self.corners(*f); v[i as usize] += dot(a, cross(b, c)) / 6.0; }
        v
    }

    /// The faces chosen by `keep`, without unused vertices.
    pub fn select(&self, keep: impl Fn(usize) -> bool) -> Mesh {
        let mut num = vec![u32::MAX; self.v.len()];
        let mut m = Mesh::default();
        for (i, f) in self.f.iter().enumerate() {
            if !keep(i) { continue; }
            m.f.push(f.map(|k| {
                let e = &mut num[k as usize];
                if *e == u32::MAX { *e = m.v.len() as u32; m.v.push(self.v[k as usize]); }
                *e
            }));
        }
        m
    }

    /// (biggest shell by number of faces, everything else)
    pub fn largest_shell(&self) -> (Mesh, Mesh) {
        let (id, n) = self.shells();
        let mut cnt = vec![0usize; n];
        for &i in &id { cnt[i as usize] += 1; }
        let m = (0..n).max_by_key(|&i| (cnt[i], std::cmp::Reverse(i))).unwrap_or(0) as u32;
        (self.select(|i| id[i] == m), self.select(|i| id[i] != m))
    }

    /// Binary STL, equal corners welded.
    pub fn load_stl(path: impl AsRef<Path>) -> io::Result<Mesh> {
        let d = std::fs::read(&path)?;
        let n = if d.len() >= 84 { u32::from_le_bytes(d[80..84].try_into().unwrap()) as usize } else { usize::MAX / 100 };
        if d.len() != 84 + 50 * n { return Err(bad(format!("not a binary STL: {}", path.as_ref().display()))); }
        let p: Vec<[u32; 3]> = d[84..].par_chunks_exact(50).flat_map_iter(|t| (0..3).map(move |c| {
            // -0.0 and 0.0 are the same place
            [0, 1, 2].map(|k| { let o = 12 + 12 * c + 4 * k; (f32::from_le_bytes(t[o..o + 4].try_into().unwrap()) + 0.0).to_bits() })
        })).collect();
        let (first, id) = weld(&p);
        Ok(Mesh {
            v: first.iter().map(|&i| p[i as usize].map(|b| f32::from_bits(b) as f64)).collect(),
            f: id.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect(),
        })
    }

    pub fn write_stl(&self, path: impl AsRef<Path>) -> io::Result<()> {
        let mut o = Vec::with_capacity(84 + 50 * self.f.len());
        o.extend_from_slice(format!("{:<80}", "supportgen").as_bytes());
        o.extend_from_slice(&(self.f.len() as u32).to_le_bytes());
        for &f in &self.f {
            let t = self.corners(f).map(|p| p.map(|x| x as f32));
            let q = t.map(|p| p.map(f64::from));
            let n = cross(sub(q[1], q[0]), sub(q[2], q[0]));
            let l = norm(n);
            let n = if l > 0.0 { mul(n, 1.0 / l) } else { [0.0; 3] };
            for x in n.map(|x| x as f32).iter().chain(t.iter().flatten()) { o.extend_from_slice(&x.to_le_bytes()); }
            o.extend_from_slice(&[0, 0]);
        }
        std::fs::write(path, o)
    }
}

/// Named meshes in mm, written in metres with Y up, positions and indices only.
pub fn write_glb(path: impl AsRef<Path>, meshes: &[(&str, &Mesh)]) -> io::Result<()> {
    let (mut bin, mut views, mut accs, mut mj, mut nodes) = (Vec::<u8>::new(), vec![], vec![], vec![], vec![]);
    for (i, (name, m)) in meshes.iter().enumerate() {
        let (mut lo, mut hi) = ([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]);
        let o = bin.len();
        for p in &m.v {
            let q = [p[0], p[2], -p[1]].map(|x| (x * 0.001) as f32);
            for k in 0..3 { lo[k] = lo[k].min(q[k]); hi[k] = hi[k].max(q[k]); bin.extend_from_slice(&q[k].to_le_bytes()); }
        }
        views.push(json!({"buffer": 0, "byteOffset": o, "byteLength": bin.len() - o, "target": 34962}));
        let o = bin.len();
        for k in m.f.iter().flatten() { bin.extend_from_slice(&k.to_le_bytes()); }
        views.push(json!({"buffer": 0, "byteOffset": o, "byteLength": bin.len() - o, "target": 34963}));
        accs.push(json!({"bufferView": 2 * i, "componentType": 5126, "count": m.v.len(), "type": "VEC3", "min": lo, "max": hi}));
        accs.push(json!({"bufferView": 2 * i + 1, "componentType": 5125, "count": 3 * m.f.len(), "type": "SCALAR"}));
        mj.push(json!({"name": name, "primitives": [{"attributes": {"POSITION": 2 * i}, "indices": 2 * i + 1}]}));
        nodes.push(json!({"name": name, "mesh": i}));
    }
    let js = json!({"asset": {"version": "2.0"}, "scene": 0, "scenes": [{"nodes": (0..meshes.len()).collect::<Vec<_>>()}],
        "nodes": nodes, "meshes": mj, "accessors": accs, "bufferViews": views, "buffers": [{"byteLength": bin.len()}]});
    let mut j = js.to_string().into_bytes();
    while j.len() % 4 != 0 { j.push(b' '); }
    let mut w = BufWriter::new(std::fs::File::create(path)?);
    w.write_all(b"glTF")?;
    for x in [2, (28 + j.len() + bin.len()) as u32, j.len() as u32] { w.write_all(&x.to_le_bytes())?; }
    w.write_all(b"JSON")?;
    w.write_all(&j)?;
    w.write_all(&(bin.len() as u32).to_le_bytes())?;
    w.write_all(b"BIN\0")?;
    w.write_all(&bin)?;
    w.flush()
}
