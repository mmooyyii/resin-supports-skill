//! A model file (.glb, .gltf or .stl) made ready for supports: scaled, one watertight solid, turned, leaned back, lifted.
use crate::{geom::*, mesh::Mesh, sdf::Sdf, solid::reduce_clean};
use serde_json::Value;
use std::path::Path;

type M4 = [[f64; 4]; 4];
fn mul4(a: &M4, b: &M4) -> M4 { std::array::from_fn(|i| std::array::from_fn(|j| (0..4).map(|k| a[i][k] * b[k][j]).sum())) }

fn node_matrix(n: &Value) -> Option<M4> {
    let list = |k: &str| n.get(k).and_then(Value::as_array).map(|a| a.iter().filter_map(Value::as_f64).collect::<Vec<_>>());
    if let Some(m) = list("matrix") { return (m.len() == 16).then(|| std::array::from_fn(|i| std::array::from_fn(|j| m[j * 4 + i]))); }
    let s = list("scale").unwrap_or(vec![1.0; 3]);
    let r = list("rotation").unwrap_or(vec![0.0, 0.0, 0.0, 1.0]);
    let t = list("translation").unwrap_or(vec![0.0; 3]);
    if s.len() != 3 || r.len() != 4 || t.len() != 3 { return None; }
    let (x, y, z, w) = (r[0], r[1], r[2], r[3]);
    let m = [[1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w)],
             [2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w)],
             [2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y)]];
    Some(std::array::from_fn(|i| std::array::from_fn(|j| if i == 3 { (j == 3) as u8 as f64 } else if j == 3 { t[i] } else { m[i][j] * s[j] })))
}

fn base64(s: &str) -> Option<Vec<u8>> {
    let mut out = vec![];
    let (mut acc, mut bits) = (0u32, 0);
    for c in s.bytes().filter(|c| *c != b'=' && !c.is_ascii_whitespace()) {
        let v = match c { b'A'..=b'Z' => c - b'A', b'a'..=b'z' => c - b'a' + 26, b'0'..=b'9' => c - b'0' + 52, b'+' | b'-' => 62, b'/' | b'_' => 63, _ => return None };
        acc = acc << 6 | v as u32;
        bits += 6;
        if bits >= 8 { bits -= 8; out.push((acc >> bits) as u8); }
    }
    Some(out)
}

struct Gltf { js: Value, bufs: Vec<Vec<u8>> }
impl Gltf {
    fn open(path: &Path) -> Result<Gltf, String> {
        let raw = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let (mut text, mut chunk) = (&raw[..], vec![]);
        if raw.starts_with(b"glTF") {
            let mut off = 12;
            while off + 8 <= raw.len() {
                let n = u32::from_le_bytes(raw[off..off + 4].try_into().unwrap()) as usize;
                let body = raw.get(off + 8..off + 8 + n).ok_or("GLB file is cut off")?;
                match &raw[off + 4..off + 8] { b"JSON" => text = body, b"BIN\0" => chunk = body.to_vec(), _ => {} }
                off += 8 + n;
            }
        }
        let js: Value = serde_json::from_slice(text).map_err(|e| format!("{}: {e}", path.display()))?;
        let mut bufs = vec![];
        for b in js["buffers"].as_array().into_iter().flatten() {
            bufs.push(match b["uri"].as_str() {
                None => std::mem::take(&mut chunk),
                Some(u) if u.starts_with("data:") => u.split_once(',').and_then(|x| base64(x.1)).ok_or("bad data in a buffer")?,
                Some(u) => { let q = path.with_file_name(u); std::fs::read(&q).map_err(|e| format!("{}: {e}", q.display()))? }
            });
        }
        Ok(Gltf { js, bufs })
    }

    /// The numbers of an accessor, n per element.
    fn numbers(&self, i: &Value, n: usize) -> Option<Vec<f64>> {
        let a = self.js["accessors"].get(i.as_u64()? as usize)?;
        let v = self.js["bufferViews"].get(a["bufferView"].as_u64()? as usize)?;
        let kind = a["componentType"].as_u64()?;
        let size = match kind { 5120 | 5121 => 1, 5122 | 5123 => 2, 5125 | 5126 => 4, _ => return None };
        let int = |v: &Value, k: &str| v[k].as_u64().unwrap_or(0) as usize;
        let start = int(v, "byteOffset") + int(a, "byteOffset");
        let stride = match int(v, "byteStride") { 0 => size * n, s => s };
        let buf = self.bufs.get(int(v, "buffer"))?;
        let mut out = Vec::with_capacity(int(a, "count") * n);
        for e in 0..int(a, "count") { for k in 0..n {
            let o = start + e * stride + k * size;
            let b = buf.get(o..o + size)?;
            out.push(match kind {
                5120 => b[0] as i8 as f64,
                5121 => b[0] as f64,
                5122 => i16::from_le_bytes(b.try_into().ok()?) as f64,
                5123 => u16::from_le_bytes(b.try_into().ok()?) as f64,
                5125 => u32::from_le_bytes(b.try_into().ok()?) as f64,
                _ => f32::from_le_bytes(b.try_into().ok()?) as f64,
            });
        } }
        Some(out)
    }

    fn walk(&self, i: &Value, m: &M4, depth: usize, out: &mut Mesh) -> Option<()> {
        let n = self.js["nodes"].get(i.as_u64()? as usize)?;
        if depth > 100 { return None; }
        let m = mul4(m, &node_matrix(n)?);
        if let Some(k) = n["mesh"].as_u64() {
            for p in self.js["meshes"].get(k as usize)?["primitives"].as_array()? {
                if p["mode"].as_u64().unwrap_or(4) != 4 || p["attributes"]["POSITION"].is_null() { continue; }
                let v = self.numbers(&p["attributes"]["POSITION"], 3)?;
                let (first, count) = (out.v.len() as u32, v.len() as u32 / 3);
                out.v.extend(v.chunks_exact(3).map(|q| -> V3 { std::array::from_fn(|r| m[r][0] * q[0] + m[r][1] * q[1] + m[r][2] * q[2] + m[r][3]) }));
                let idx: Vec<u32> = if p["indices"].is_null() { (0..count).collect() } else { self.numbers(&p["indices"], 1)?.iter().map(|&x| x as u32).collect() };
                if idx.iter().any(|&x| x >= count) { return None; }
                out.f.extend(idx.chunks_exact(3).map(|t| [t[0] + first, t[1] + first, t[2] + first]));
            }
        }
        for c in n["children"].as_array().into_iter().flatten() { self.walk(c, &m, depth + 1, out)?; }
        Some(())
    }
}

/// Reads .stl, .glb or .gltf; z up, front towards -y (glTF files are y-up and face +z).
pub fn read_mesh(path: &Path) -> Result<Mesh, String> {
    let ext = path.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default();
    if ext == "stl" { return Mesh::load_stl(path).map_err(|e| format!("{}: {e}", path.display())); }
    let g = Gltf::open(path)?;
    let mut m = Mesh::default();
    let roots = match g.js["scenes"].get(g.js["scene"].as_u64().unwrap_or(0) as usize) {
        Some(s) => s["nodes"].as_array().cloned().unwrap_or_default(),
        None => (0..g.js["nodes"].as_array().map_or(0, Vec::len)).map(Value::from).collect(),
    };
    let one = std::array::from_fn(|i| std::array::from_fn(|j| (i == j) as u8 as f64));
    for r in &roots { g.walk(r, &one, 0, &mut m).ok_or_else(|| format!("{}: cannot read the triangles (compressed or damaged file?)", path.display()))?; }
    if m.f.is_empty() { return Err(format!("no triangles found in {}", path.display())); }
    for p in &mut m.v { *p = [p[0], -p[2], p[1]]; }
    Ok(m)
}

/// One watertight solid: signed distance on a grid, mesh of its zero surface, biggest piece only.
pub fn solidify(m: &Mesh, voxel: f64) -> Mesh { reduce_clean(Sdf::build(m, voxel, 1.5, [0.0; 3]).surface([0.0; 3]).largest_shell().0, 0.002, voxel * 48.0) }

/// Turns about z by `yaw`, leans back by `lean` degrees (the top moves to +y), centres in x and y, lowest point at z = lift.
/// Returns the mesh and the standing "up" direction in the new coordinates.
pub fn turn(mut m: Mesh, yaw: f64, lean: f64, lift: f64) -> (Mesh, V3) {
    let (s, c) = (-lean).to_radians().sin_cos();
    let r = mat_mul(&[[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]], &crate::orient::rot_z(yaw.to_radians()));
    for p in &mut m.v { *p = mat_vec(&r, *p); }
    let (a, b) = m.bounds();
    let mid = [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0, a[2] - lift];
    for p in &mut m.v { *p = sub(*p, mid); }
    (m, mat_vec(&r, [0.0, 0.0, 1.0]))
}
