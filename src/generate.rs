//! The whole run: contact points, structure, and the rounds of checking and adding.
use crate::{check::*, contacts::*, geom::*, load::*, model::*, params::Params, ribs::*, structure::*};
use std::f64::consts::PI;

pub struct Result {
    /// The points that have their own tip, the legs of the walls and the teeth; `st.fate` lines up with it.
    pub contacts: Vec<Contact>,
    pub st: Structure,
    pub layers: Layers,
    pub load: Load,
    pub n_islands: usize,
    /// Points added by the load check: for the pull, for a slender piece, for a piece that sticks out.
    pub added: [usize; 3],
    pub force_deficit: usize,
    pub cups: Vec<Cup>,
    pub closed: Vec<f64>,
    /// None until the check has run.
    pub islands_left: Option<Vec<Island>>,
    /// Islands below island_min / island_min_h: reported, not supported.
    pub islands_small: Vec<Island>,
    pub on_visible: Option<usize>,
    points: Vec<Contact>,
}

pub type Allowed<'a> = &'a (dyn Fn(V3, V3) -> bool + Sync);

/// Structure for the contact points; with Params::ribs, groups of points become walls with teeth.
fn build(model: &Model, points: &[Contact], p: &Params, allowed: Allowed, log: Log) -> (Vec<Contact>, Structure) {
    let (mut walls, mut covered) = if p.ribs { plan_ribs(model, points, p, allowed) } else { Default::default() };
    let mut tries = 0;
    let (mut contacts, mut st, n) = loop {
        let mut sc: Vec<Contact> = points.iter().enumerate().filter(|(i, _)| !covered.contains(i)).map(|(_, c)| c.clone()).collect();
        let n = sc.len();
        let step = ((p.rib_leg_step / p.tooth_step).round_ties_even() as usize).max(1);
        for (wall, w) in walls.iter().enumerate() {
            let last = w.top.len() - 1;
            for i in (0..last).step_by(step).chain([last]) { sc.push(Contact { tip_d: Some(p.rib_leg_d), wall, ..Contact::new(w.bottom[i], [0.0, 0.0, -1.0], Kind::RibLeg) }); }
        }
        let st = build_structure(model, &sc, p, log);
        let mut held = vec![false; walls.len()];
        for (c, f) in sc[n..].iter().zip(&st.fate[n..]) { held[c.wall] |= f.supported(); }
        tries += 1;
        if held.iter().all(|&h| h) || tries == 2 { break (sc, st, n); }
        log(&format!("  {} wall(s) could not be carried down, using single tips there", held.iter().filter(|h| !**h).count()));
        let mut h = held.iter();
        walls.retain(|_| *h.next().unwrap());
        covered.retain(|&i| tooth_near(&points[i], &walls, p));
    };
    let (mut teeth, mut len) = (0, 0.0);
    for w in &walls {
        for b in w.bottom.windows(2) { st.prims.push(Prim { p0: b[0], p1: b[1], r0: p.rib_h, r1: p.rib_h, part: Part::Rib }); len += dist(b[0], b[1]); }
        for ((&t, &n), &b) in w.top.iter().zip(&w.normal).zip(&w.bottom) {
            st.prims.push(Prim { p0: add(b, [0.0, 0.0, p.rib_h - 0.2]), p1: add(t, [0.0, 0.0, p.tip_sink]), r0: p.rib_t / 2.0, r1: p.tooth_d / 2.0, part: Part::Teeth });
            contacts.push(Contact::new(t, n, Kind::Tooth));
            st.fate.push(Fate::Tooth);
            teeth += 1;
        }
    }
    let tooth = PI * p.tooth_len / 3.0 * ((p.rib_t / 2.0).powi(2) + p.rib_t * p.tooth_d / 4.0 + (p.tooth_d / 2.0).powi(2));
    let s = &mut st.stats;
    s.volume.push(("walls", len * p.rib_h * p.rib_t + teeth as f64 * tooth));
    s.volume_cm3 = rnd(s.volume.iter().map(|v| v.1).sum::<f64>() / 1000.0, 2);
    (s.walls, s.teeth, s.replaced, s.contacts) = (walls.len(), teeth, covered.len(), n + teeth);
    (contacts, st)
}

fn lost(contacts: &[Contact], st: &Structure, kind: Kind) -> Vec<V3> {
    contacts.iter().zip(&st.fate).filter(|(c, f)| c.kind == kind && !f.supported()).map(|(c, _)| c.pos).collect()
}

/// Everything except the island check. Points for the peel force stay away from `avoid`; `allowed` says where walls may go.
fn generate_unchecked(model: &Model, p: &Params, avoid: &[V3], allowed: Allowed, log: Log) -> Result {
    let mut avoid = avoid.to_vec();
    let mut tries = 0;
    let (mut points, layers, mut contacts, mut st) = loop {
        let (points, l) = find_contacts(model, p, &avoid);
        log(&format!("  layers done: {} points ({} islands)", points.len(), l.n_islands));
        let (contacts, st) = build(model, &points, p, allowed, log);
        // a point that was added for the peel force but cannot get a support: place it somewhere else
        let gone = lost(&contacts, &st, Kind::Force);
        tries += 1;
        if gone.is_empty() || tries == 3 { break (points, l, contacts, st); }
        log(&format!("  {} point(s) for the peel force got no support: placing them elsewhere", gone.len()));
        avoid.extend(gone);
    };
    // the peel force pulls where the newest layer is, and a tip far away from it holds more
    for _ in 0..if p.load_fix { p.load_rounds } else { 0 } {
        let lc = load_check(model, &contacts, &st.fate, p, &avoid, true);
        if lc.new.is_empty() { break; }
        log(&format!("  load check: worst tip at {:.1} ({:.1} allowed for a part on {} tips), {} point(s) added", lc.max, lc.limit, lc.tips, lc.new.len()));
        points.extend(lc.new);
        (contacts, st) = build(model, &points, p, allowed, log);
        let gone = lost(&contacts, &st, Kind::Load);
        if !gone.is_empty() {                           // no support could be built there: drop them and try elsewhere
            points.retain(|c| c.kind != Kind::Load || gone.iter().all(|&g| dist(g, c.pos) > 1e-6));
            avoid.extend(gone);
            (contacts, st) = build(model, &points, p, allowed, log);
        }
    }
    let added = [Why::Pull, Why::Reach, Why::Limb].map(|w| points.iter().filter(|c| c.why == Some(w)).count());
    let (cups, closed) = find_hollows(model, p);
    let mut r = Result { n_islands: layers.n_islands, contacts, st, layers, load: Load::default(), added, force_deficit: 0, cups, closed, islands_left: None, islands_small: vec![], on_visible: None, points };
    r.judge(model, p);
    r
}

impl Result {
    /// The contacts that hold the model and have a support.
    pub fn touching(&self) -> impl Iterator<Item = &Contact> { self.contacts.iter().zip(&self.st.fate).filter(|(c, f)| c.kind != Kind::RibLeg && f.supported()).map(|x| x.0) }

    fn judge(&mut self, model: &Model, p: &Params) {
        let mut z: Vec<f64> = self.touching().map(|c| c.pos[2]).collect();
        self.force_deficit = force_deficit(&mut z, &self.layers, p);
        self.load = load_check(model, &self.contacts, &self.st.fate, p, &[], false);
    }

    /// Independent check of the result: anything still printed in mid-air gets a support of its own (features smaller than
    /// the analysis voxel can slip through the layer analysis).
    pub fn check_islands(&mut self, model: &Model, p: &Params, allowed: Allowed, log: Log) {
        let mut changed = false;
        for attempt in 0..3 {
            let all = model.mesh.joined(&prims_to_mesh(&self.st.prims, p));
            let (left, small): (Vec<Island>, Vec<Island>) = find_islands(&all, p.check_voxel, p.plate_tol).into_iter().partition(|g| island_counts(g, p));
            if !left.is_empty() && attempt < 2 {
                log(&format!("  check: {} island(s) left in model + supports, adding supports", left.len()));
                self.n_islands += left.len();
                self.points.extend(left.iter().map(|g| Contact::new(sub(g.pos, [0.0, 0.0, p.check_voxel / 2.0]), [0.0, 0.0, -1.0], Kind::Island)));
                (self.contacts, self.st) = build(model, &self.points, p, allowed, log);
                changed = true;
                continue;
            }
            self.islands_left = Some(left);
            self.islands_small = small;
            break;
        }
        if changed { self.judge(model, p); }
    }

    /// Smallest distance between the model and the structure (without what touches the model or lies on the plate), and which part it is.
    pub fn clearance(&self, model: &Model, p: &Params) -> (f64, Option<Part>) {
        let col = model.near(p.coarse);
        let mut worst = (9.0, None);
        for q in &self.st.prims {
            if matches!(q.part, Part::Tips | Part::Pads | Part::Raft | Part::Landed | Part::Teeth) { continue; }
            let l = dist(q.p0, q.p1);
            for t in unit_steps(60).filter(|t| if l > 2.0 { (1.0 - t) * l >= 1.5 } else { *t == 0.0 }) {
                let to_model = col.sdf(lerp(q.p0, q.p1, t));
                let d = to_model - (q.r0 + (q.r1 - q.r0) * t);
                if to_model < 3.9 && d < worst.0 { worst = (d, Some(q.part)); }      // distances are exact within 4 mm
            }
        }
        worst
    }

    /// Counts the contacts on visible surfaces; returns those that were added for the peel force or the lever.
    pub fn see(&mut self, vis: &Vis, p: &Params) -> Vec<V3> {
        let seen: Vec<(V3, bool)> = self.touching().filter(|c| vis(c.pos, c.normal) > p.visible_min).map(|c| (c.pos, matches!(c.kind, Kind::Force | Kind::Load))).collect();
        self.on_visible = Some(seen.len());
        seen.into_iter().filter(|s| s.1).map(|s| s.0).collect()
    }
}

/// Contact points and structure for a model in print orientation.
pub fn generate(model: &Model, p: &Params, log: Log) -> Result {
    let mut r = generate_unchecked(model, p, &[], &|_, _| true, log);
    r.check_islands(model, p, &|_, _| true, log);
    r
}

/// generate() that keeps marks off visible surfaces where that costs no holding; without the island check.
///
/// Points added for the peel force or the lever that land on a surface with vis > visible_min are placed elsewhere, as
/// long as the result holds as well; walls (with Params::ribs) are only built where vis <= hidden_max.
pub fn generate_hidden(model: &Model, p: &Params, vis: &Vis, log: Log) -> Result {
    let allowed = |c: V3, n: V3| vis(c, n) <= p.hidden_max;
    let mut avoid = vec![];
    let mut best: Option<((usize, f64, usize, usize), Result)> = None;
    for _ in 0..6 {
        let mut r = generate_unchecked(model, p, &avoid, &allowed, log);
        let bad = r.see(vis, p);
        let score = (r.force_deficit, rnd(r.load.excess, 1), r.load.limbs.len(), bad.len());
        if best.as_ref().is_none_or(|b| score < b.0) { best = Some((score, r)); }      // holding first, looks second
        if bad.is_empty() { break; }
        log(&format!("  {} point(s) for the peel force or the lever on visible surfaces: placing them elsewhere", bad.len()));
        avoid.extend(bad);
    }
    best.unwrap().1
}
