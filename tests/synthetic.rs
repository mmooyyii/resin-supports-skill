//! Synthetic models with known answers: simple shapes added and cut on a 0.2 mm grid.
//!     cargo test --release -- --nocapture        prints a line per model
use supportgen::{check::*, contacts::*, generate::*, geom::*, layer::take_connected, load::load_limit, mesh::Mesh, model::*, params::Params, report::report, sdf::*, shapes::*, structure::*};

struct Run { model: Model, r: supportgen::generate::Result, p: Params, bad: Vec<String> }

macro_rules! expect { ($r:expr, $cond:expr, $($msg:tt)*) => { if !$cond { $r.bad.push(format!($($msg)*)); } } }

/// Lowest point of every region that starts in mid-air (a separate, simple implementation): all its cells.
fn islands(m: &Mesh, plate_tol: f64) -> Vec<Vec<V3>> {
    let v = Vox::new(m, 0.25, 3.0, 3, OFF_GRID);
    let (mut below, mut out) = (vec![false; v.nx * v.ny], vec![]);
    v.each_layer(|k, sd| {
        let l: Vec<bool> = sd.iter().map(|&s| s < 0.0).collect();
        if v.z(k as f64) > plate_tol {
            let mut rest = l.clone();
            take_connected(&mut rest, v.nx, v.ny, (0..l.len()).filter(|&c| l[c] && below[c]));
            for c in 0..l.len() {
                if !rest[c] { continue; }
                out.push(take_connected(&mut rest, v.nx, v.ny, [c]).iter().map(|c| v.world((c / v.ny) as i64, (c % v.ny) as i64, k as i64)).collect());
            }
        }
        below = l;
    });
    out
}

impl Run {
    fn new(m: Mesh, lift: f64) -> Run { Run::with(m, lift, Params::default()) }
    /// Generates supports and checks what must hold for every model.
    fn with(m: Mesh, lift: f64, p: Params) -> Run {
        let model = Model::new(m.lifted(lift));
        let r = generate(&model, &p, &|_| {});
        let mut s = Run { model, r, p, bad: vec![] };
        s.common();
        s
    }
    /// Contacts on the model (without the legs of walls).
    fn on(&self) -> Vec<&Contact> { self.r.contacts.iter().filter(|c| c.kind != Kind::RibLeg).collect() }
    fn n(&self) -> usize { self.on().len() }
    fn count(&self, k: Kind) -> usize { self.on().iter().filter(|c| c.kind == k).count() }
    fn parts(&self, k: Part) -> Vec<Prim> { self.r.st.prims.iter().filter(|q| q.part == k).copied().collect() }

    fn common(&mut self) {
        let col = Collision::new(&self.model.mesh, self.p.coarse, 4.0);
        let pos: Vec<V3> = self.on().iter().map(|c| c.pos).collect();
        expect!(self, self.r.force_deficit == 0, "peel force: {} points missing", self.r.force_deficit);
        expect!(self, self.r.st.stats.unrouted == 0, "{} contacts without a route", self.r.st.stats.unrouted);
        let off = pos.iter().map(|&q| col.sdf(q).abs()).fold(0.0, f64::max);
        expect!(self, off <= 0.5, "a contact is {off:.2} mm away from the surface");
        for q in self.r.st.prims.clone() { expect!(self, q.p0[2].min(q.p1[2]) >= -1e-6, "{:?} goes below the plate", q.part); }
        let (worst, part) = self.r.clearance(&self.model, &self.p);
        expect!(self, worst >= 0.2, "structure ({part:?}) comes within {worst:.2} mm of the model");
        for q in [self.parts(Part::Branches), self.parts(Part::Braces)].concat() {
            let l = dist(q.p0, q.p1);
            let a = ((q.p1[2] - q.p0[2]).abs() / l).asin().to_degrees();
            expect!(self, l <= 1.0 || a >= 44.0, "a branch or brace is only {a:.0} deg from horizontal");
        }
        for cells in islands(&self.model.mesh, self.p.plate_tol) {
            let near = cells.iter().any(|&c| pos.iter().any(|&q| dist(q, c) <= 2.0));
            expect!(self, near, "island at {:?} has no contact within 2 mm", cells[0]);
        }
        for (i, &a) in pos.iter().enumerate() { for &b in &pos[..i] { expect!(self, dist(a, b) >= 0.3, "two contacts only {:.2} mm apart", dist(a, b)); } }
        expect!(self, self.r.islands_left.as_ref().is_some_and(|i| i.is_empty()), "islands left: {:?}", self.r.islands_left);
        let sup = prims_to_mesh(&self.r.st.prims, &self.p);
        let v = sup.shell_volumes();
        expect!(self, v.iter().all(|&v| v > 0.0) && supportgen::solid::open_edges(&sup) == 0, "a part of the supports is not a closed solid");
    }

    fn done(self, name: &str, note: String) {
        let s = &self.r.st.stats;
        println!("{name:<22} {} contacts, {} trunks, {} pillars, on model {}, left out {}, {:.2} cm3  {note}", self.n(), s.trunks, s.pillars, s.landed, s.left_out(), s.volume_cm3);
        assert!(self.bad.is_empty(), "{name}:\n  - {}", self.bad.join("\n  - "));
    }
}

fn solid(lo: V3, hi: V3) -> Solid { Solid::new(lo, hi, 0.2) }

/// A cube standing on the plate needs nothing.
#[test]
fn cube_on_plate() {
    let mut r = Run::new(solid([-12., -12., -1.], [12., 12., 22.]).add(cuboid([-10., -10., 0.], [10., 10., 20.])).mesh(), 0.0);
    expect!(r, r.n() == 0, "expected 0 contacts, got {}", r.n());
    r.done("cube_on_plate", String::new());
}

/// Flat 20 x 20 underside: evenly covered, enough points for the peel force, all standing on the plate.
#[test]
fn cube_lifted() {
    let mut r = Run::new(solid([-12., -12., -2.], [12., 12., 22.]).add(cuboid([-10., -10., 0.], [10., 10., 20.])).mesh(), 5.0);
    expect!(r, (36..=90).contains(&r.n()), "expected 36..90 contacts, got {}", r.n());
    let far = (0..400).map(|i| {
        let g = [(i % 20) as f64 - 9.5, (i / 20) as f64 - 9.5];
        r.on().iter().map(|c| dxy(xy(c.pos), g)).fold(99.0, f64::min)
    }).fold(0.0, f64::max);
    expect!(r, far <= r.p.radius + 0.6, "a spot on the underside is {far:.1} mm from the nearest contact");
    expect!(r, r.r.st.stats.landed == 0 && r.r.st.stats.left_out() == 0, "nothing should land on the model or be left out");
    r.done("cube_lifted", String::new());
}

/// One island at the bottom; the peel-force rule decides the rest (largest layer 314 mm2 -> 29 points).
#[test]
fn sphere_lifted() {
    let mut r = Run::new(solid([-12.; 3], [12.; 3]).add(sphere([0.; 3], 10.)).mesh(), 5.0);
    expect!(r, r.count(Kind::Island) == 1, "expected 1 island, got {}", r.count(Kind::Island));
    expect!(r, (29..=60).contains(&r.n()), "expected 29..60 contacts, got {}", r.n());
    expect!(r, r.on().iter().all(|c| c.pos[2] <= 15.5), "no contact should sit above the equator");
    r.done("sphere_lifted", String::new());
}

/// Walls at 60 deg need no points of their own: 1 island, the rest only for the peel force.
#[test]
fn cone_tip_down() {
    let mut r = Run::new(solid([-14., -14., -1.], [14., 14., 22.]).add(cone_z([0.; 3], 30., 20.)).mesh(), 5.0);
    expect!(r, r.count(Kind::Island) == 1, "expected 1 island, got {}", r.count(Kind::Island));
    expect!(r, r.count(Kind::Overhang) == 0, "steep walls got {} overhang points", r.count(Kind::Overhang));
    r.done("cone_tip_down", String::new());
}

/// A 30 x 20 slab at different angles: the flatter, the more points on its underside; none at 65 deg.
/// (The narrow end face of the slab is a separate, flatter surface and may get its own points.)
#[test]
fn slopes() {
    let (mut tot, mut over, mut last) = (vec![], vec![], None);
    for ang in [5f64, 15., 25., 35., 50., 65.] {
        let (s, c) = ang.to_radians().sin_cos();
        let (a, b) = (half_space([-s, 0., c], 0.), half_space([c, 0., s], 0.));
        let m = solid([-22., -12., -22.], [22., 12., 22.]).add(Box::new(move |p| (a(p).abs() - 1.5).max(b(p).abs() - 15.).max(p[1].abs() - 10.))).mesh();
        let r = Run::new(m, 5.0);
        assert!(r.bad.is_empty(), "{ang} deg: {:?}", r.bad);
        // points on the big underside only; the lowest edge is a line in mid-air and gets its own points
        over.push(r.on().iter().filter(|q| q.kind == Kind::Overhang && dot(q.normal, [s, 0., -c]) > 0.8 && q.pos[2] > 6.5).count());
        tot.push(r.n());
        last = Some(r);
    }
    let mut r = last.unwrap();
    expect!(r, tot.windows(2).all(|w| w[0] >= w[1]), "contacts should not increase with the angle: {tot:?}");
    expect!(r, over[5] == 0, "no overhang points expected at 65 deg (steeper than the self-supporting angle): {over:?}");
    expect!(r, tot[0] >= 50, "a nearly flat 600 mm2 underside needs at least 50 points, got {}", tot[0]);
    r.done("slopes", format!("contacts {tot:?}, overhang points on the underside {over:?}"));
}

fn shelf(l: f64) -> Run {
    Run::new(solid([-8., -12., -1.], [8. + l, 12., 32.]).add(cuboid([-5., -10., 0.], [5., 10., 30.])).add(cuboid([5., -10., 15.], [5. + l, 10., 18.])).mesh(), 0.0)
}

/// A 1 mm ledge needs nothing; a 6 mm shelf gets a row of points under it, standing on the plate.
#[test]
fn shelf_short_and_long() {
    let mut r = shelf(1.0);
    expect!(r, r.n() == 0, "1 mm ledge: expected 0 contacts, got {}", r.n());
    r.done("shelf 1 mm", String::new());
    let mut r = shelf(6.0);
    expect!(r, (4..=30).contains(&r.n()), "expected 4..30 contacts, got {}", r.n());
    expect!(r, r.on().iter().all(|c| (c.pos[2] - 15.).abs() < 0.6), "all contacts should be on the underside (z = 15)");
    expect!(r, r.r.st.stats.landed == 0, "nothing should land on the model");
    r.done("shelf 6 mm", String::new());
}

/// Two posts and a 30 mm lintel on the plate: the underside of the lintel is supported from the plate.
#[test]
fn bridge() {
    let m = solid([-22., -7., -1.], [22., 7., 26.]).add(cuboid([-20., -5., 0.], [-15., 5., 20.])).add(cuboid([15., -5., 0.], [20., 5., 20.])).add(cuboid([-20., -5., 20.], [20., 5., 24.]));
    let mut r = Run::new(m.mesh(), 0.0);
    expect!(r, (8..=60).contains(&r.n()), "expected 8..60 contacts, got {}", r.n());
    expect!(r, r.on().iter().all(|c| (c.pos[2] - 20.).abs() < 0.6), "all contacts should be under the lintel (z = 20)");
    r.done("bridge", String::new());
}

/// A pin hanging from a lintel starts in mid-air: it must get a contact at its lowest point.
#[test]
fn hanging_island() {
    let m = solid([-22., -7., -1.], [22., 7., 34.]).add(cuboid([-20., -5., 0.], [-15., 5., 30.])).add(cuboid([15., -5., 0.], [20., 5., 30.])).add(cuboid([-20., -5., 30.], [20., 5., 33.]));
    let mut r = Run::new(m.add(cyl_z([0., 0.], 2., 18., 30.)).mesh(), 0.0);
    expect!(r, r.on().iter().any(|c| c.kind == Kind::Island && dist(c.pos, [0., 0., 18.]) < 1.5), "no island contact at the tip of the pin (0, 0, 18)");
    r.done("hanging_island", String::new());
}

/// A horizontal 2 mm rod, 20 mm long, fixed at one end: points along its underside.
#[test]
fn rod() {
    let mut r = Run::new(solid([-8., -8., -1.], [28., 8., 26.]).add(cuboid([-5., -5., 0.], [5., 5., 25.])).add(cyl_x([0., 20.], 1., 5., 25.)).mesh(), 0.0);
    expect!(r, (4..=12).contains(&r.n()), "expected 4..12 contacts, got {}", r.n());
    expect!(r, r.on().iter().all(|c| c.pos[0] > 4.), "contacts should be under the rod");
    r.done("rod", String::new());
}

/// Closed box with a small drain hole: the ceiling inside can only be held by struts standing on the floor inside.
#[test]
fn hollow_box() {
    let m = solid([-17., -17., -1.], [17., 17., 32.]).add(cuboid([-15., -15., 0.], [15., 15., 30.])).cut(cuboid([-12., -12., 3.], [12., 12., 27.])).cut(cyl_z([0., 0.], 2., -1., 4.));
    let mut r = Run::new(m.mesh(), 5.0);
    let inside = r.on().iter().filter(|c| (c.pos[2] - 32.).abs() < 0.8).count();
    expect!(r, inside >= 15, "the 24 x 24 ceiling inside needs at least 15 points, got {inside}");
    expect!(r, r.r.st.stats.landed >= 10, "expected struts standing on the floor inside, got {}", r.r.st.stats.landed);
    expect!(r, r.r.st.stats.left_out() == 0, "{} points left out; inside a closed box every landing spot is hidden", r.r.st.stats.left_out());
    r.done("hollow_box", String::new());
}

/// A wide cap above a base (like a cloak over a pedestal): the plate under the cap is blocked by the base.
#[test]
fn mushroom_over_base() {
    let m = solid([-22., -22., -1.], [22., 22., 30.]).add(cuboid([-20., -20., 0.], [20., 20., 5.])).add(cyl_z([0., 0.], 3., 5., 25.)).add(cyl_z([0., 0.], 18., 25., 28.));
    let mut r = Run::new(m.mesh(), 5.0);
    let under = r.on().iter().filter(|c| (c.pos[2] - 30.).abs() < 0.8).count();
    expect!(r, under >= 25, "the underside of the cap (about 990 mm2) needs at least 25 points, got {under}");
    r.done("mushroom_over_base", format!("under the cap {under}"));
}

/// A shallow dimple in a wall (like an eye socket) needs nothing; a deep flat-roofed recess does.
#[test]
fn recesses() {
    let block = || solid([-12., -7., -1.], [12., 7., 32.]).add(cuboid([-10., -5., 0.], [10., 5., 30.]));
    let mut r = Run::new(block().cut(sphere([0., -5., 15.], 1.5)).mesh(), 0.0);
    expect!(r, r.n() == 0, "dimple: expected 0 contacts, got {}", r.n());
    r.done("dimple", String::new());
    let mut r = Run::new(block().cut(cuboid([-4., -6., 12.], [4., 1., 18.])).mesh(), 0.0);
    expect!(r, r.n() >= 2, "8 x 6 flat ceiling: expected at least 2 contacts, got {}", r.n());
    r.done("recess", String::new());
}

/// A round base, hollow from below, printed at 40 deg: its rim is a narrow overhang along a steep wall. Every spot of the
/// rim and of the ceiling needs a point nearby (a print tore open where the rim had none for 30 mm).
#[test]
fn tilted_base() {
    let (s, c) = 40f64.to_radians().sin_cos();
    let world = move |q: V3| [q[0], c * q[1] - s * q[2], s * q[1] + c * q[2]];
    let local = move |p: V3| [p[0], c * p[1] + s * p[2], -s * p[1] + c * p[2]];
    let (body, hole) = (cyl_z([0.; 2], 54., 0., 12.), cyl_z([0.; 2], 51.5, -5., 9.8));
    let m = solid([-56., -52., -37.], [56., 44., 46.]).add(Box::new(move |p| body(local(p)).max(-hole(local(p))))).mesh();
    let low = m.bounds().0[2];
    let run = |p: Params| {
        let r = Run::with(m.clone(), 5.0, p);
        let tips: Vec<V3> = r.r.touching().map(|c| c.pos).collect();
        let far = |ring: f64, z: f64| (0..72).map(|i| {
            let (y, x) = (i as f64 * 5.).to_radians().sin_cos();
            let q = add(world([ring * x, ring * y, z]), [0., 0., 5. - low]);
            tips.iter().map(|&t| dist(t, q)).fold(99.0, f64::min)
        }).fold(0.0, f64::max);
        let f = (far(52.75, 0.), far(30., 9.8));
        (r, f.0, f.1)
    };
    let (r0, rim0, roof0) = run(Params { tip_reach: 1e3, ..Default::default() });
    r0.done("tilted_base, no reach", format!("rim {rim0:.1}, ceiling {roof0:.1}"));
    let (mut r, rim, roof) = run(Params::default());
    let lim = r.p.tip_reach + 1.5;
    expect!(r, rim0 > 1.5 * lim && roof0 > 1.5 * lim, "without the rule nothing is missing, the test shows nothing: rim {rim0:.1}, ceiling {roof0:.1}");
    expect!(r, rim <= lim, "a spot on the rim is {rim:.1} mm from the nearest point");
    expect!(r, roof <= lim, "a spot on the ceiling is {roof:.1} mm from the nearest point");
    r.done("tilted_base", format!("rim {rim:.1}, ceiling {roof:.1}"));
}

/// A plate standing at 60 deg grows away from the points at its lower edge: the load check must see the lever, and with
/// load_fix it must add points on the underside until no tip is overloaded. A flat plate has no lever.
#[test]
fn lever() {
    let (s, c) = 60f64.to_radians().sin_cos();
    let (n, t) = ([0., -s, c], [0., c, s]);             // normal of the upper face; up the slope
    let m = solid([-22., -6., -3.], [22., 22., 30.]).add(cuboid([-20., -40., -40.], [20., 40., 40.]))
        .keep(half_space(n, 1.5)).keep(half_space(mul(n, -1.), 1.5)).keep(half_space(t, 30.)).keep(half_space(mul(t, -1.), 0.)).mesh();
    let mut r0 = Run::with(m.clone(), 5.0, Params { load_fix: false, ..Default::default() });
    let u0 = r0.r.load.max;
    expect!(r0, u0 > 1.5, "held at its lower edge: expected a lever (load > 1.5), got {u0:.2}");
    expect!(r0, r0.r.added == [0; 3], "report only: no points may be added");
    r0.done("lever, report only", format!("load {u0:.2}"));
    let mut r1 = Run::with(m.clone(), 5.0, Params { load_limit: 1.0, load_limit_many: 1.0, ..Default::default() });
    let u1 = r1.r.load.max;
    // the first millimetre above the lower edge has nothing below it to put a point on, so it can stay a bit over
    expect!(r1, u1 <= 2.0 && u1 < u0 / 4., "worst tip still at {u1:.2} (was {u0:.2})");
    let under: Vec<V3> = r1.on().iter().filter(|c| c.kind == Kind::Load).map(|c| c.normal).collect();
    expect!(r1, !under.is_empty(), "expected points added for the load");
    expect!(r1, under.iter().all(|q| q[2] <= -r1.p.load_facing + 1e-6), "points added for the load must face down");
    expect!(r1, under.iter().filter(|&&q| dot(q, n) < -0.8).count() * 5 >= under.len() * 4, "most points added for the load must sit on the underside");
    r1.done("lever, limit 1", format!("load {u1:.2}, {} points added", under.len()));
    let mut rd = Run::new(m, 5.0);
    let l = rd.r.load.clone();
    expect!(rd, l.max <= l.limit * 1.05, "worst tip at {:.2}, limit {:.2} for a part on {} tips", l.max, l.limit, l.tips);
    rd.done("lever, default", format!("load {:.2}", l.max));
    let mut rf = Run::new(solid([-12., -12., -2.], [12., 12., 4.]).add(cuboid([-10., -10., 0.], [10., 10., 2.])).mesh(), 5.0);
    expect!(rf, rf.r.load.max <= 1.2, "flat plate: expected no lever (load <= 1.2), got {:.2}", rf.r.load.max);
    rf.done("flat plate", String::new());
}

/// A thin blade that leans and starts at a sharp point, joined to the body only at its upper end (the nail of a figure
/// printed leaning back). The point is thinner than the voxel of the load check and every layer sits a voxel beside the
/// one below: the check must still follow the blade from its tip, and put points along it.
#[test]
fn blade() {
    let mut r = Run::new(solid([-8., -8., -1.], [36., 8., 48.]).add(cuboid([-5., -5., 0.], [5., 5., 45.])).add(capsule([30., 0., 8.], [4., 0., 40.], 0.25, 1.6)).mesh(), 0.0);
    expect!(r, r.r.load.blind.is_empty(), "the load check lost a part: {:?}", r.r.load.blind);
    let on: Vec<f64> = r.on().iter().filter(|c| c.pos[0] > 7. && c.pos[2] > 6.).map(|c| c.pos[2]).collect();
    expect!(r, on.len() >= 3, "expected at least 3 contacts along the blade, got {}", on.len());
    let span = on.iter().copied().fold(0.0, f64::max) - on.iter().copied().fold(99.0, f64::min);
    expect!(r, span > 12., "contacts should be spread along the blade, not only at its tip");
    r.done("blade", format!("{} along the blade", on.len()));
}

/// A small piece with a flat underside that hangs in the air and joins the body only at its upper end (a strand of a
/// cloak on a figure that leans back): the layers grow fast while only a few tips hold it. A part on few tips has its
/// own, lower limit, and where the piece is too small to keep `radius` between the points, points for the load may sit
/// closer together.
#[test]
fn strand() {
    let g = || solid([-8., -8., -1.], [22., 8., 48.]);
    let (s, c) = 3f64.to_radians().sin_cos();
    let n = [-s, 0., -c];                               // the flat underside rises towards the column
    // a hull, pointed at the low end, round and wide at the other, with a flat keel
    let hull = g().add(capsule([19., 0., 20.], [8., 0., 23.5], 0.5, 4.5)).keep(half_space(n, dot(n, [19., 0., 19.6])));
    let m = g().add(cuboid([-5., -5., 0.], [5., 5., 45.])).with(&hull).add(capsule([8., 0., 23.5], [4., 0., 34.], 3., 3.)).mesh();
    // few points to begin with, and a strict limit: the piece is so small that no spot on it is `radius` away from a tip
    let far = Params { radius: 4.0, load_limit: 1.0, load_limit_many: 1.0, load_spacing: 4.0, ..Default::default() };
    let mut r = Run::with(m.clone(), 0.0, far.clone());
    expect!(r, r.r.load.excess > 0.2, "expected the piece to stay overloaded when points must keep `radius` from the tips, got {:.2}", r.r.load.max);
    r.done("strand, apart", String::new());
    for (name, p) in [("strand, closer", Params { load_spacing: 1.5, ..far }), ("strand, default", Params::default())] {
        let mut r = Run::with(m.clone(), 0.0, p);
        let l = r.r.load.clone();
        expect!(r, l.excess <= 0.1, "worst tip at {:.2}, {:.2} allowed for a part on {} tips", l.max, l.limit, l.tips);
        r.done(name, format!("load {:.2} on {} tips", l.max, l.tips));
    }
    let p = Params::default();
    let mid = load_limit((p.load_few + p.load_many) / 2, &p);
    assert!(load_limit(p.load_few, &p) == p.load_limit && load_limit(p.load_many, &p) == p.load_limit_many && p.load_limit < mid && mid < p.load_limit_many);
}

/// A wide top on a thin stem, 40 mm above the plate: tall trunks with branches. A long branch must be thicker where it
/// leaves the trunk, and a trunk must be tied to a neighbour by a brace or stand on legs.
#[test]
fn frame() {
    let mut r = Run::new(solid([-20., -20., -1.], [20., 20., 46.]).add(cyl_z([0., 0.], 5., 0., 3.)).add(cyl_z([0., 0.], 2.5, 0., 42.)).add(cyl_z([0., 0.], 17., 40., 43.)).mesh(), 0.0);
    let p = r.p.clone();
    let br: Vec<(f64, f64)> = r.parts(Part::Branches).iter().map(|q| (dist(q.p0, q.p1), 2. * q.r0)).collect();
    expect!(r, br.iter().all(|b| b.1 >= p.branch_d - 1e-6), "a branch is thinner than branch_d");
    let long: Vec<_> = br.iter().filter(|b| b.0 > 12.).collect();
    let thick = long.iter().filter(|b| b.1 >= (b.0 / p.branch_slender).min(p.branch_d_max) - 0.26).count();
    expect!(r, thick * 5 >= long.len() * 4, "only {thick} of {} branches over 12 mm are thick at the trunk", long.len());
    let ends: Vec<V2> = r.parts(Part::Braces).iter().flat_map(|q| [xy(q.p0), xy(q.p1)]).collect();
    let tall: Vec<V2> = r.r.st.trunks.iter().filter(|t| t.height >= p.brace_min_h.max(p.leg_min_h)).map(|t| t.xy).collect();
    let loose = tall.iter().filter(|t| ends.iter().all(|e| dxy(*e, **t) > 1e-6)).count();
    expect!(r, !tall.is_empty(), "expected tall trunks under the top");
    expect!(r, loose == 0, "{loose} of {} tall trunks have neither a brace nor a leg", tall.len());
    let over = br.iter().filter(|b| b.0 > p.branch_slender * p.branch_d_max).count();
    let props = r.r.st.stats.props;
    expect!(r, props * 5 >= over * 4, "only {props} props for {over} branches too long to be thick enough");
    r.done("frame", format!("{} branches, {} over 12 mm, {} tall trunks", br.len(), long.len(), tall.len()));
}

/// With ribs on, a lifted flat plate gets walls with teeth instead of single tips: teeth on the surface, walls clear of
/// the model, nothing left in mid-air, every layer still held.
#[test]
fn walls() {
    let mut r = Run::with(solid([-17., -12., -2.], [17., 12., 4.]).add(cuboid([-15., -10., 0.], [15., 10., 2.])).mesh(), 8.0, Params { ribs: true, ..Default::default() });
    expect!(r, r.r.st.stats.walls >= 3, "expected walls under a 30 x 20 plate, got {}", r.r.st.stats.walls);
    let col = Collision::new(&r.model.mesh, 0.1, 1.5);
    let teeth: Vec<V3> = r.on().iter().filter(|c| c.kind == Kind::Tooth).map(|c| c.pos).collect();
    expect!(r, !teeth.is_empty() && teeth.iter().all(|&t| col.sdf(t).abs() <= 0.3), "a tooth is off the surface");
    let mut worst = 9.0f64;
    for q in r.parts(Part::Rib) { for f in unit_steps(5) { for h in unit_steps(4) { worst = worst.min(col.sdf(add(lerp(q.p0, q.p1, f), [0., 0., h * q.r0]))); } } }
    expect!(r, worst >= r.p.rib_t / 2. + 0.1, "a wall comes within {worst:.2} mm of the model");
    r.done("walls", format!("{} teeth", teeth.len()));
}

/// A block, or a block on two feet that are printed first and then grow together; with a stick growing out of it.
fn stands(feet: usize, end: V3, r: f64) -> Mesh {
    let s = solid([-14., -12., -1.], [48., 12., 64.]);
    if feet == 2 {
        s.add(cuboid([-10., -10., 0.], [-4., 10., 8.])).add(cuboid([4., -10., 0.], [10., 10., 8.])).add(cuboid([-10., -10., 4.], [10., 10., 8.]))
    } else { s.add(cuboid([-10., -10., 0.], [10., 10., 8.])) }.add(capsule([0., 0., 7.], end, r, r)).mesh()
}
fn leaning(ang: f64) -> V3 { let (s, c) = ang.to_radians().sin_cos(); [50. * c, 0., 7. + 50. * s] }

/// A thin rod that grows out of a body at 65 and 58 deg: too steep to need points as an overhang, but it bends. It needs
/// points along it whether the body started as one piece or two, hangs on supports or stands on the plate.
#[test]
fn limb() {
    for (ang, feet, lift) in [(58., 1, 5.), (58., 2, 5.), (65., 2, 5.), (58., 1, 0.)] {
        let mut r = Run::new(stands(feet, leaning(ang), 0.6), lift);
        let on = r.on().iter().filter(|c| c.pos[2] > lift + 9.).count();
        expect!(r, (3..=10).contains(&on), "expected 3..10 points along the rod, got {on}");
        expect!(r, r.r.load.limbs.is_empty(), "still over the limit: {:?}", r.r.load.limbs);
        r.done(&format!("limb {ang} {feet} {lift}"), format!("{on} on the rod"));
    }
}

/// A short stub, a thick arm and an upright rod need no points.
#[test]
fn limb_not_needed() {
    for (name, end, rad) in [("upright rod", [0., 0., 50.], 0.6), ("short stub", [3., 0., 13.], 0.6), ("thick arm", [14., 0., 35.], 4.)] {
        let mut r = Run::new(stands(1, end, rad), 0.0);
        expect!(r, r.n() == 0, "expected no points, got {}", r.n());
        r.done(name, String::new());
    }
}

/// With nowhere to put a point the rod must be reported, not passed over in silence.
#[test]
fn limb_no_room() {
    let mut r = Run::with(stands(2, leaning(65.), 0.6), 5.0, Params { load_facing: 1.1, limb_facing: 1.1, ..Default::default() });
    r.bad.clear();
    expect!(r, !r.r.load.limbs.is_empty(), "the bent rod is not listed");
    expect!(r, report(&r.r, &r.p).contains("may bend"), "the report has no warning");
    r.done("limb_no_room", String::new());
}

/// An upright bowl sucks on the film, the same bowl with a hole at its lowest point or upside down does not; a cavity
/// with no opening is reported as closed.
#[test]
fn suction() {
    let p = Params::default();
    let area = std::f64::consts::PI * 100.;
    for (name, z, hole, cup, closed) in [("bowl", (2., 20.), false, 1, 0), ("bowl with hole", (2., 20.), true, 0, 0), ("upside down", (-5., 14.), false, 0, 0), ("closed", (2., 14.), false, 0, 1), ("closed with hole", (2., 14.), true, 0, 0)] {
        let mut s = solid([-14., -14., -1.], [14., 14., 18.]).add(cyl_z([0., 0.], 12., 0., 16.)).cut(cyl_z([0., 0.], 10., z.0, z.1));
        if hole { s = s.cut(cyl_z([0., 0.], 1.5, -2., 5.)); }
        let (c, v) = find_hollows(&Model::new(s.mesh().lifted(5.0)), &p);
        assert_eq!((c.len(), v.len()), (cup, closed), "{name}: {c:?} {v:?}");
        assert!(c.iter().all(|c| (c.area - area).abs() < 0.1 * area) && v.iter().all(|v| (v - area * 12.).abs() < 0.1 * area * 12.), "{name}: {c:?} {v:?}");
    }
    let r = Run::new(solid([-7., -7., -1.], [7., 7., 12.]).add(cyl_z([0., 0.], 5., 0., 10.)).cut(cyl_z([0., 0.], 4.2, 2., 12.)).mesh(), 0.0);
    assert!(report(&r.r, &p).contains("WARNING suction cup"), "the report has no suction warning");
}

/// Points on a shelf right beside a wall: a tip must not touch the wall as well.
#[test]
fn tip_in_corner() {
    let mut r = Run::new(solid([-6., -10., -1.], [14., 10., 30.]).add(cuboid([-5., -8., 0.], [0., 8., 28.])).add(cuboid([-5., -8., 20.], [10., 8., 28.])).mesh(), 0.0);
    let col = Collision::new(&r.model.mesh, 0.25, 4.0);
    let worst = r.parts(Part::Tips).iter().flat_map(|q| {
        let l = dist(q.p0, q.p1);
        arange(1.3, l, 0.1).into_iter().map(|t| col.sdf(lerp(q.p0, q.p1, t / l)) - q.r0 - (q.r1 - q.r0) * t / l).collect::<Vec<_>>()
    }).fold(9.0, f64::min);
    expect!(r, worst > 0., "a tip runs {:.2} mm into the model", -worst);
    r.done("tip_in_corner", format!("tips stay {worst:.2} mm away beyond their first 1.3 mm"));
}

/// Two thin strands close above each other: no support for the upper one may go through the lower one.
#[test]
fn strand_below_strand() {
    let mut r = Run::new(solid([-14., -8., -1.], [14., 8., 24.]).add(cuboid([-12., -1., 12.], [12., 1., 13.])).add(cuboid([-12., -1.6, 14.2], [12., 1.6, 15.4])).add(cuboid([-13., -3., 0.], [-11., 3., 22.])).mesh(), 0.0);
    let col = Collision::new(&r.model.mesh, 0.1, 1.5);
    let worst = r.r.st.prims.iter().map(|q| {
        let l = dist(q.p0, q.p1);
        arange(0., l, 0.05).into_iter().filter(|t| col.sdf(lerp(q.p0, q.p1, t / l)) < 0.).count() as f64 * 0.05
    }).fold(0.0, f64::max);
    expect!(r, worst <= 0.45, "a support runs {worst:.2} mm inside the model");
    r.done("strand_below_strand", format!("deepest support axis inside the model {worst:.2} mm"));
}

/// Same input, same output.
#[test]
fn repeatable() {
    let m = shelf(6.0).model.mesh;
    let run = || { let r = Run::new(m.clone(), 5.0); (r.r.contacts.iter().map(|c| c.pos).collect::<Vec<_>>(), prims_to_mesh(&r.r.st.prims, &r.p).v) };
    assert!(run() == run());
}

/// The search must not leave a flat plate lying flat above the plate, and points on a visible front are avoided.
#[test]
fn orientation() {
    use supportgen::orient::*;
    let p = Params::default();
    let m = Model::new(solid([-17., -12., -2.], [17., 12., 4.]).add(cuboid([-15., -10., 0.], [15., 10., 2.])).mesh());
    let vis = visibility(&m, &p, [0., 0., 1.], [0., -1., 0.]);
    let dirs = search(&m.mesh, &vis, &Search { directions: 400, ..Default::default() }, &p, &|_| {}).unwrap();
    assert!(!dirs.is_empty() && dirs[0][2].abs() < 0.9, "{dirs:?}");
    let c = Placed::new(&m.mesh, dirs[0], 5.0);
    assert!((c.mesh.bounds().0[2] - 5.0).abs() < 1e-9);
    let back = tmat_vec(&c.rot, sub(c.mesh.v[7], [0., 0., c.up]));
    assert!(dist(back, m.mesh.v[7]) < 1e-9);
}

/// Islands below the limits are ignored, but the report says where they are.
#[test]
fn small_islands_are_listed() {
    // a nub of 0.5 x 0.5 mm that hangs 0.2 mm below the underside of a slab standing on two legs
    let m = solid([-8., -4., -1.], [8., 4., 7.]).add(cuboid([-6., -2., 4.], [6., 2., 6.])).add(cuboid([-6., -2., 0.], [-4., 2., 5.])).add(cuboid([4., -2., 0.], [6., 2., 5.])).add(cuboid([-0.25, -0.25, 3.8], [0.25, 0.25, 5.])).mesh();
    let p = Params { island_min: 1e3, ..Default::default() };
    let (big, small): (Vec<_>, Vec<_>) = find_islands(&m, p.check_voxel, p.plate_tol).into_iter().partition(|g| island_counts(g, &p));
    assert!(big.is_empty() && !small.is_empty());
    let l = small_island_lines(&small, p.check_voxel);
    assert!(l[0].contains("ignored") && l.len() > 1, "{l:?}");
}
