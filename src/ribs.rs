//! Thin walls with a row of teeth instead of single tips, where many points sit close together on a downward face.
use crate::{contacts::*, geom::*, model::*, params::Params};
use std::collections::BTreeSet;

pub struct Wall { pub top: Vec<V3>, pub normal: Vec<V3>, pub bottom: Vec<V3> }

/// Is the point held by one of the teeth?
pub fn tooth_near(c: &Contact, walls: &[Wall], p: &Params) -> bool {
    let r = if c.kind == Kind::Island { 1.0 } else { p.radius };
    walls.iter().flat_map(|w| &w.top).any(|&t| dist(t, c.pos) <= r)
}

/// A group (points within 2 x radius of each other, at least rib_min_points) gets parallel walls, rib_spacing apart,
/// running along the way the face slopes down (along its longest extent if it is flat). Along every wall a tooth every
/// tooth_step touches the lowest model surface above it, where that surface faces down, lies within radius of a point of
/// the group and `allowed` says yes. Returns the walls and the points that a tooth now holds.
pub fn plan_ribs(model: &Model, contacts: &[Contact], p: &Params, allowed: &(dyn Fn(V3, V3) -> bool + Sync)) -> (Vec<Wall>, BTreeSet<usize>) {
    if contacts.is_empty() { return Default::default(); }
    let col = model.near(0.25);
    let low = col.free_height(0.0);                     // lowest model surface above every column
    let idx: Vec<usize> = (0..contacts.len()).filter(|&i| {
        let c = &contacts[i];
        !matches!(c.kind, Kind::Tooth | Kind::RibLeg) && c.normal[2] <= -p.rib_face && allowed(c.pos, c.normal)
    }).collect();
    let mut rest = idx.clone();
    let mut walls = vec![];
    let need = p.pad_h + 2.0 + p.tooth_len + p.rib_h;   // room below a tooth for the wall and a leg
    while let Some(s) = (!rest.is_empty()).then(|| rest.remove(0)) {
        let mut g = vec![s];
        let mut n = 0;
        while n < g.len() {
            let a = contacts[g[n]].pos;
            n += 1;
            rest.retain(|&b| { let near = dist(contacts[b].pos, a) <= 2.0 * p.radius; if near { g.push(b); } !near });
        }
        if g.len() < p.rib_min_points { continue; }
        let q: Vec<V3> = g.iter().map(|&i| contacts[i].pos).collect();
        let hz = g.iter().fold([0.0; 2], |a, &i| [a[0] + contacts[i].normal[0], a[1] + contacts[i].normal[1]]);
        let l = hz[0].hypot(hz[1]);
        let d = if l > 0.3 * g.len() as f64 { [hz[0] / l, hz[1] / l] } else { main_axis(&q.iter().map(|&q| xy(q)).collect::<Vec<_>>()) };
        let range = |a: V2| q.iter().map(|q| q[0] * a[0] + q[1] * a[1]).fold((f64::INFINITY, f64::NEG_INFINITY), |m, x| (m.0.min(x), m.1.max(x)));
        let e = [-d[1], d[0]];
        let ((u0, u1), (v0, v1)) = (range(d), range(e));
        let count = ((v1 - v0) / p.rib_spacing).floor() as usize + 1;
        let first = v0 + (v1 - v0 - (count - 1) as f64 * p.rib_spacing) / 2.0;
        for k in 0..count {
            let v = first + k as f64 * p.rib_spacing;
            // teeth: point on the surface, normal, height of the top edge of the wall there
            let t: Vec<Option<(V3, V3, f64)>> = arange(u0 - p.radius, u1 + p.radius + 1e-6, p.tooth_step).into_iter().map(|u| {
                let c = [u * d[0] + v * e[0], u * d[1] + v * e[1]];
                let z = low.at(c);
                let s = [c[0], c[1], z];
                if z >= 1000.0 || z < need || !q.iter().any(|&q| dist(q, s) <= p.radius) { return None; }
                let n = col.normal(s);
                // the top edge stays tooth_len away from the surface measured along its normal (more height on slopes)
                (n[2] <= -p.rib_face && allowed(s, n)).then(|| (s, n, z - p.tooth_len / (-n[2]).max(0.4)))
            }).collect();
            let joins = |i: usize| -> bool {
                let (Some(a), Some(b)) = (t[i], t[i + 1]) else { return false };
                if (a.0[2] - b.0[2]).abs() > 3.0 * p.tooth_step { return false; }
                (0..5).all(|f| {                        // the wall must not run into the model
                    let f = f as f64 / 4.0;
                    let q = lerp([a.0[0], a.0[1], a.2], [b.0[0], b.0[1], b.2], f);
                    [0.0, 0.5, 1.0].iter().all(|s| col.sdf([q[0], q[1], q[2] - s * p.rib_h]) >= p.rib_t / 2.0 + 0.25)
                })
            };
            let mut i = 0;
            while i + 1 < t.len() {
                let mut j = i;
                while j + 1 < t.len() && joins(j) { j += 1; }
                if (j - i) as f64 * p.tooth_step >= p.rib_min_len {
                    let r: Vec<_> = t[i..=j].iter().map(|x| x.unwrap()).collect();
                    walls.push(Wall { top: r.iter().map(|x| x.0).collect(), normal: r.iter().map(|x| x.1).collect(), bottom: r.iter().map(|x| [x.0[0], x.0[1], x.2 - p.rib_h]).collect() });
                }
                i = j.max(i + 1);
            }
        }
    }
    let covered = idx.into_iter().filter(|&i| tooth_near(&contacts[i], &walls, p)).collect();
    (walls, covered)
}
