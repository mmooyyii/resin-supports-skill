//! Operations on one layer of the voxel grid (row major: index = i * ny + j).

pub const BIG: f32 = 1e6;

/// Rectangle of cells, upper ends excluded.
#[derive(Clone, Copy, Debug)]
pub struct Rect { pub x0: usize, pub x1: usize, pub y0: usize, pub y1: usize }

impl Rect {
    pub fn all(nx: usize, ny: usize) -> Rect { Rect { x0: 0, x1: nx, y0: 0, y1: ny } }
    pub fn grown(self, nx: usize, ny: usize) -> Rect {
        Rect { x0: self.x0.saturating_sub(1), x1: (self.x1 + 1).min(nx), y0: self.y0.saturating_sub(1), y1: (self.y1 + 1).min(ny) }
    }
}

/// Smallest rectangle around the set cells.
pub fn extent(l: &[bool], nx: usize, ny: usize) -> Option<Rect> {
    let mut r = Rect { x0: nx, x1: 0, y0: ny, y1: 0 };
    for i in 0..nx {
        let row = &l[i * ny..(i + 1) * ny];
        if let Some(a) = row.iter().position(|&b| b) {
            let b = row.iter().rposition(|&b| b).unwrap();
            r = Rect { x0: r.x0.min(i), x1: i + 1, y0: r.y0.min(a), y1: r.y1.max(b + 1) };
        }
    }
    (r.x1 > 0).then_some(r)
}

/// Distances within a layer that spread from cell to cell (8 neighbours) through the set cells.
///
/// Every sweep reads only the result of the previous one, and at most `iters` sweeps are made per call. A cell can
/// only change next to one that changed in the sweep before, so only the rectangle around those is visited.
pub struct Spread { pub u: Vec<f32>, next: Vec<f32>, dirty: Option<Rect> }

impl Spread {
    /// Cells outside the mask must be BIG.
    pub fn new(u: Vec<f32>, nx: usize, ny: usize) -> Spread { Spread { next: u.clone(), u, dirty: Some(Rect::all(nx, ny)) } }

    /// Sets one cell to a lower value.
    pub fn set(&mut self, i: usize, j: usize, ny: usize, v: f32) {
        self.u[i * ny + j] = v;
        self.next[i * ny + j] = v;
        let d = self.dirty.get_or_insert(Rect { x0: i, x1: i + 1, y0: j, y1: j + 1 });
        *d = Rect { x0: d.x0.min(i), x1: d.x1.max(i + 1), y0: d.y0.min(j), y1: d.y1.max(j + 1) };
    }

    pub fn run(&mut self, l: &[bool], nx: usize, ny: usize, h: f32, iters: usize) {
        let dd = (h as f64 * 1.41421356) as f32;
        for _ in 0..iters {
            let Some(d) = self.dirty else { return };
            let r = d.grown(nx, ny);
            let u = &self.u;
            let mut c = Rect { x0: nx, x1: 0, y0: ny, y1: 0 };
            for i in r.x0..r.x1 {
                for j in r.y0..r.y1 {
                    let k = i * ny + j;
                    if !l[k] { continue; }
                    let mut v = u[k];
                    let (a, b, e, g) = (i > 0, i + 1 < nx, j > 0, j + 1 < ny);
                    if a { v = v.min(u[k - ny] + h); }
                    if b { v = v.min(u[k + ny] + h); }
                    if e { v = v.min(u[k - 1] + h); }
                    if g { v = v.min(u[k + 1] + h); }
                    if a && e { v = v.min(u[k - ny - 1] + dd); }
                    if b && g { v = v.min(u[k + ny + 1] + dd); }
                    if a && g { v = v.min(u[k - ny + 1] + dd); }
                    if b && e { v = v.min(u[k + ny - 1] + dd); }
                    if v < u[k] {
                        self.next[k] = v;
                        c = Rect { x0: c.x0.min(i), x1: i + 1, y0: c.y0.min(j), y1: c.y1.max(j + 1) };
                    }
                }
            }
            self.dirty = (c.x1 > 0).then_some(c);
            for i in c.x0..c.x1 { let (a, b) = (i * ny + c.y0, i * ny + c.y1); self.u[a..b].copy_from_slice(&self.next[a..b]); }
        }
    }
}

/// The cells of `mask` connected (4 neighbours) to the start cells, which are taken out of `mask`.
pub fn take_connected(mask: &mut [bool], nx: usize, ny: usize, start: impl IntoIterator<Item = usize>) -> Vec<usize> {
    let mut out = vec![];
    for s in start { if std::mem::take(&mut mask[s]) { out.push(s); } }
    let mut n = 0;
    while n < out.len() {
        let k = out[n];
        n += 1;
        let (i, j) = (k / ny, k % ny);
        let mut go = |ok: bool, q: usize| if ok && std::mem::take(&mut mask[q]) { out.push(q); };
        go(i > 0, k.wrapping_sub(ny));
        go(i + 1 < nx, k + ny);
        go(j > 0, k.wrapping_sub(1));
        go(j + 1 < ny, k + 1);
    }
    out
}

/// The one of these cells nearest to their middle.
pub fn middle_cell(cells: &mut [usize], ny: usize) -> usize {
    cells.sort_unstable();
    let n = cells.len() as f64;
    let mx = cells.iter().map(|k| (k / ny) as f64).sum::<f64>() / n;
    let my = cells.iter().map(|k| (k % ny) as f64).sum::<f64>() / n;
    cells[crate::geom::argmin(cells.iter().map(|k| ((k / ny) as f64 - mx).powi(2) + ((k % ny) as f64 - my).powi(2))).unwrap()]
}
