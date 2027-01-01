//! Checks that do not depend on how the supports were placed: hollows of the model and islands in the result.
use crate::{geom::*, layer::*, mesh::Mesh, model::Model, params::Params, sdf::*};
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// A hollow that is shut off by the film while it is printed.
#[derive(Clone, Debug)]
pub struct Cup { pub area: f64, pub at: V2, pub z0: f64, pub z1: f64, pub layers: usize }

/// Hollows that make trouble whatever the supports are: (shut-off hollows, largest first; volumes in mm3 of cavities
/// with no opening at all, where liquid resin stays inside and which solid_union() fills).
///
/// The part hangs upside down from the build plate and the film is at the newest layer. A hollow that opens towards the
/// film (a bowl standing upright) and has no way out through the layers already printed is shut off by the film and sucks
/// on it at every layer. One that opens towards the plate (a cup upside down) is open and harmless.
pub fn find_hollows(model: &Model, p: &Params) -> (Vec<Cup>, Vec<f64>) {
    let h = p.load_voxel;
    let vox = model.layers(h);
    let (nx, ny) = (vox.nx, vox.ny);
    let mut set = vec![0usize];                         // union-find; set 0 = the outside
    fn find(p: &mut [usize], mut a: usize) -> usize { while p[a] != a { p[a] = p[p[a]]; a = p[a]; } a }
    let mut open: BTreeMap<usize, Cup> = BTreeMap::new();
    let mut done: Vec<Cup> = vec![];                    // found a way out later; until then they were shut
    let mut prev: Option<Vec<i32>> = None;
    vox.each_layer(|k, sd| {
        let zw = vox.z(k as f64);
        if zw < 0.0 { return; }
        let mut air: Vec<bool> = sd.iter().map(|&s| s >= 0.0).collect();
        let mut lab = vec![-1i32; nx * ny];
        let border = (0..nx).flat_map(|i| [i * ny, i * ny + ny - 1]).chain(0..ny).chain((nx - 1) * ny..nx * ny);
        for c in take_connected(&mut air, nx, ny, border) { lab[c] = 0; }
        let mut now = vec![];
        for s in 0..nx * ny {
            if !air[s] { continue; }
            let b = take_connected(&mut air, nx, ny, [s]);
            if b.len() < 4 { continue; }
            let n = set.len();
            set.push(n);
            for &c in &b { lab[c] = n as i32; }
            now.push((n, b));
        }
        if let Some(pl) = &prev {
            let meet: BTreeSet<(i32, i32)> = lab.iter().zip(pl).filter(|(&a, &b)| a >= 0 && b >= 0 && a + b > 0).map(|(&a, &b)| (a, b)).collect();
            for (a, b) in meet {
                let (a, b) = (find(&mut set, a as usize), find(&mut set, b as usize));
                if a == b { continue; }
                let (a, b) = (a.min(b), a.max(b));
                set[b] = a;
                let Some(q) = open.remove(&b) else { continue };
                if a == 0 { done.push(q); continue; }
                let e = match open.remove(&a) {
                    None => q,
                    Some(o) => {
                        let (z0, z1, layers) = (o.z0.min(q.z0), o.z1.max(q.z1), o.layers + q.layers);
                        Cup { z0, z1, layers, ..if o.area >= q.area { o } else { q } }
                    }
                };
                open.insert(a, e);
            }
        }
        let mut cells: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (n, b) in now { let r = find(&mut set, n); if r != 0 { cells.entry(r).or_default().extend(b); } }
        for (r, b) in cells {
            let n = b.len() as f64;
            let e = open.entry(r).or_insert(Cup { area: 0.0, at: [0.0; 2], z0: zw, z1: zw, layers: 0 });
            if n * h * h > e.area {
                e.area = n * h * h;
                e.at = [vox.x(b.iter().map(|c| (c / ny) as f64).sum::<f64>() / n), vox.y(b.iter().map(|c| (c % ny) as f64).sum::<f64>() / n)];
            }
            e.z1 = zw;
            e.layers += 1;
        }
        prev = Some(lab);
    });
    let mut cups: Vec<Cup> = open.into_values().chain(done).filter(|e| e.area >= p.suction_min && e.layers as f64 * h >= p.suction_min_h)
        .map(|e| Cup { area: e.area.round_ties_even(), at: e.at.map(|x| rnd(x, 1)), z0: rnd(e.z0, 1), z1: rnd(e.z1, 1), layers: e.layers }).collect();
    cups.sort_by(|a, b| b.area.total_cmp(&a.area));
    let mut closed: Vec<f64> = model.mesh.shell_volumes().into_iter().filter(|&v| v <= -p.cavity_min).map(|v| rnd(-v, 1)).collect();
    closed.sort_by(|a, b| b.total_cmp(a));
    (cups, closed)
}

#[derive(Clone, Debug)]
pub struct Island { /// Middle of its lowest layer.
    pub pos: V3, pub volume: f64, pub height: f64, pub area0: f64 }

/// What in this mesh (model + supports) would be printed in mid-air? Largest first.
///
/// The mesh is cut into layers. A piece of a layer is held if it touches held material of the layer below (the first
/// layer is held by the build plate). Everything else is an island: it starts in mid-air and stays unsupported until it
/// grows into held material. This uses none of the logic that places the supports.
pub fn find_islands(mesh: &Mesh, h: f64, plate_tol: f64) -> Vec<Island> {
    let vox = Vox::new(mesh, h, 2.0, 3, OFF_GRID);
    let (nx, ny) = (vox.nx, vox.ny);
    let mut held: Vec<usize> = vec![];
    let mut mask = vec![false; nx * ny];
    let mut loose: Vec<[i64; 3]> = vec![];
    vox.each_layer(|k, sd| {
        for (m, &s) in mask.iter_mut().zip(sd) { *m = s < 0.0; }
        if vox.z(k as f64) <= plate_tol {
            held = (0..nx * ny).filter(|&c| mask[c]).collect();
            return;
        }
        held = take_connected(&mut mask, nx, ny, held.iter().copied());
        loose.extend(mask.iter().enumerate().filter(|(_, &m)| m).map(|(c, _)| [(c / ny) as i64, (c % ny) as i64, k as i64]));
    });
    // voxels that touch (26 neighbours) belong together
    let mut index: HashMap<[i64; 3], usize> = loose.iter().enumerate().map(|(i, &q)| (q, i)).collect();
    let mut groups = vec![];
    for &s in &loose {
        if index.remove(&s).is_none() { continue; }
        let mut g = vec![s];
        let mut n = 0;
        while n < g.len() {
            let q = g[n];
            n += 1;
            for d in 0..27 { let e = [q[0] + d / 9 - 1, q[1] + d / 3 % 3 - 1, q[2] + d % 3 - 1]; if index.remove(&e).is_some() { g.push(e); } }
        }
        let (z0, z1) = g.iter().fold((i64::MAX, i64::MIN), |m, q| (m.0.min(q[2]), m.1.max(q[2])));
        let mut low: Vec<usize> = g.iter().filter(|q| q[2] == z0).map(|q| q[0] as usize * ny + q[1] as usize).collect();
        let m = middle_cell(&mut low, ny);
        groups.push(Island { pos: vox.world((m / ny) as i64, (m % ny) as i64, z0), volume: g.len() as f64 * h.powi(3), height: (z1 - z0 + 1) as f64 * h, area0: low.len() as f64 * h * h });
    }
    groups.sort_by(|a, b| b.volume.total_cmp(&a.volume));
    groups
}

/// Big enough to need a support? A flat patch that joins the layer above does not count.
pub fn island_counts(g: &Island, p: &Params) -> bool { g.volume >= p.island_min && g.height >= p.island_min_h - 1e-9 }

/// Lines about the islands that are too small or too flat to get a support. They join the rest after a layer or two, but
/// a slicer lists them as well: say where they are instead of hiding them. Specks of a few voxels are only counted.
pub fn small_island_lines(small: &[Island], voxel: f64) -> Vec<String> {
    let mut seen: Vec<&Island> = small.iter().filter(|g| g.area0 >= 4.5 * voxel * voxel || g.volume >= 4.5 * voxel.powi(3)).collect();
    seen.sort_by(|a, b| b.height.total_cmp(&a.height).then(b.volume.total_cmp(&a.volume)));
    let mut o = vec![format!("{} small one(s) ignored: no support needed, a slicer may list them ({} of them specks below {:.2} mm2)", small.len(), small.len() - seen.len(), 5.0 * voxel * voxel)];
    o.extend(seen.iter().take(12).map(|g| format!("at ({:.1}, {:.1}, {:.1}): starts with {:.2} mm2, joins after {:.1} mm", g.pos[0], g.pos[1], g.pos[2], g.area0, g.height)));
    if seen.len() > 12 { o.push(format!("... and {} more", seen.len() - 12)); }
    o
}
