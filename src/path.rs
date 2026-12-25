//! Paths for tips that nothing else reaches: down a 1 mm grid over the distance field, never sideways or up.
use crate::{geom::*, model::Collision};

type C3 = [i64; 3];

pub struct PathGrid {
    s: Vec<f32>,
    n: [i64; 3],
    /// World position of cell (0, 0, 0); cells are 1 mm apart.
    org: V3,
    /// Which trunk or path (index into axes, -1 = none) a path may join in this cell.
    owner: Vec<i32>,
    axes: Vec<Vec<V3>>,
}

impl PathGrid {
    pub fn new(col: &Collision) -> PathGrid {
        let v = &col.vox;
        let o = v.lo.map(|x| x.rem_euclid(2));
        let n = [(v.nx as i64 - o[0] + 1) / 2, (v.ny as i64 - o[1] + 1) / 2, (v.nz as i64 - o[2] + 1) / 2];
        let mut s = Vec::with_capacity((n[0] * n[1] * n[2]) as usize);
        for i in 0..n[0] { for j in 0..n[1] { for k in 0..n[2] { s.push(v.at(o[0] + 2 * i, o[1] + 2 * j, o[2] + 2 * k)); } } }
        PathGrid { owner: vec![-1; s.len()], s, n, org: [0, 1, 2].map(|k| (v.lo[k] + o[k]) as f64 * v.h), axes: vec![] }
    }
    fn at(&self, c: C3) -> usize { ((c[0] * self.n[1] + c[1]) * self.n[2] + c[2]) as usize }
    fn cell(&self, p: V3) -> C3 { [0, 1, 2].map(|k| ((p[k] - self.org[k]).round_ties_even() as i64).clamp(0, self.n[k] - 1)) }
    fn world(&self, c: C3) -> V3 { [0, 1, 2].map(|k| self.org[k] + c[k] as f64) }

    pub fn mark_column(&mut self, p: V2, z0: f64, z1: f64) {
        let (a, b) = (self.cell([p[0], p[1], z0]), self.cell([p[0], p[1], z1]));
        for k in a[2]..=b[2] { let c = self.at([a[0], a[1], k]); self.owner[c] = self.axes.len() as i32; }
        self.axes.push(vec![[p[0], p[1], z0], [p[0], p[1], z1]]);
    }

    pub fn mark_path(&mut self, path: &[V3]) {
        for w in path.windows(2) {
            for t in unit_steps(dist(w[0], w[1]) as usize + 2) { let c = self.at(self.cell(lerp(w[0], w[1], t))); self.owner[c] = self.axes.len() as i32; }
        }
        self.axes.push(path.to_vec());
    }

    /// From `head` down (45 deg or steeper, 35 deg on diagonals) until it meets a trunk, an earlier path or the plate.
    pub fn route(&self, head: V3, clr: f64) -> Option<Vec<V3>> {
        let free = |c: C3| self.s[self.at(c)] as f64 >= clr;
        let mut c = self.cell(head);
        if !free(c) {                                   // nearest free cell around the head
            let mut best: Option<(i64, C3)> = None;
            for dx in -1..=1 { for dy in -1..=1 { for dz in -1..=0 {
                let q = [c[0] + dx, c[1] + dy, c[2] + dz];
                let d = dx * dx + dy * dy + dz * dz;
                if (0..3).all(|k| q[k] >= 0 && q[k] < self.n[k]) && free(q) && best.is_none_or(|b| d < b.0) { best = Some((d, q)); }
            } } }
            c = best?.1;
        }
        let (nx, ny) = (self.n[0] as usize, self.n[1] as usize);
        let plate = self.cell([0.0, 0.0, 1.0])[2];
        // everything reachable, layer by layer; the reachable cells lie in a square that grows by one per layer
        let mut layers = vec![vec![false; nx * ny]];
        layers[0][c[0] as usize * ny + c[1] as usize] = true;
        let mut k = c[2];
        let d2 = |x: i64, y: i64| (x - c[0]).pow(2) + (y - c[1]).pow(2);
        let goal = loop {
            if k <= plate { return None; }
            k -= 1;
            let r = layers.last().unwrap();
            let w = layers.len() as i64;
            let mut new = vec![false; nx * ny];
            let (mut any, mut hit) = (None::<(i64, C3)>, None::<(i64, C3)>);
            for x in (c[0] - w).max(0)..(c[0] + w + 1).min(self.n[0]) { for y in (c[1] - w).max(0)..(c[1] + w + 1).min(self.n[1]) {
                let from = (x - 1).max(0)..=(x + 1).min(self.n[0] - 1);
                if !free([x, y, k]) || !from.into_iter().any(|a| ((y - 1).max(0)..=(y + 1).min(self.n[1] - 1)).any(|b| r[a as usize * ny + b as usize])) { continue; }
                new[x as usize * ny + y as usize] = true;
                let e = (d2(x, y), [x, y, k]);
                if any.is_none_or(|a| e.0 < a.0) { any = Some(e); }
                if self.owner[self.at(e.1)] >= 0 && hit.is_none_or(|a| e.0 < a.0) { hit = Some(e); }
            } }
            let any = any?;
            layers.push(new);
            if let Some(h) = hit { break h.1; }
            if k == plate { break any.1; }
        };
        let mut cells = vec![goal];
        let (mut cur, mut last) = (goal, (0, 0));
        for l in layers[..layers.len() - 1].iter().rev() {      // back up to the head
            let mut best: Option<(i64, bool, i64, i64)> = None;
            for dx in -1..=1 { for dy in -1..=1 {
                let (x, y) = (cur[0] + dx, cur[1] + dy);
                if x < 0 || y < 0 || x >= self.n[0] || y >= self.n[1] || !l[x as usize * ny + y as usize] { continue; }
                let o = (d2(x, y), (dx, dy) != last, dx, dy);
                if best.is_none_or(|b| o < b) { best = Some(o); }
            } }
            let (_, _, dx, dy) = best?;
            last = (dx, dy);
            cur = [cur[0] + dx, cur[1] + dy, cur[2] + 1];
            cells.push(cur);
        }
        let mut pts = vec![head];
        pts.extend(cells.iter().rev().map(|&c| self.world(c)));
        let mut out = vec![pts[0]];
        for i in 1..pts.len() - 1 {                     // drop points on a straight line
            if norm(cross(sub(pts[i], *out.last().unwrap()), sub(pts[i + 1], pts[i]))) > 1e-6 { out.push(pts[i]); }
        }
        out.push(*pts.last().unwrap());
        // Where the path meets a trunk or an earlier path it ends on the axis of that one, not in a cell beside it:
        // its end then lies inside the other and no rim of it is left hanging in the air
        let o = self.owner[self.at(goal)];
        if o >= 0 {
            let e = *out.last().unwrap();
            let on_axis = self.axes[o as usize].windows(2).map(|w| {
                let ab = sub(w[1], w[0]);
                let q = add(w[0], mul(ab, (dot(sub(e, w[0]), ab) / dot(ab, ab).max(1e-12)).clamp(0.0, 1.0)));
                (dist(q, e), q)
            }).min_by(|a, b| a.0.total_cmp(&b.0));
            if let Some((d, q)) = on_axis { if d <= 2.0 { *out.last_mut().unwrap() = q; } }
        }
        Some(out)
    }
}
