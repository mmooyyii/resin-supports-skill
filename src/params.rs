//! Every setting of the generator. The defaults are experimental, see the notes.
use serde_json::{json, Value};

pub trait Setting: Sized {
    fn parse(s: &str) -> Option<Self>;
    fn json(&self) -> Value;
}
impl Setting for f64 {
    fn parse(s: &str) -> Option<f64> { s.parse().ok().filter(|x: &f64| x.is_finite()) }
    fn json(&self) -> Value { json!(self) }
}
impl Setting for usize {
    fn parse(s: &str) -> Option<usize> { s.parse().ok() }
    fn json(&self) -> Value { json!(self) }
}
impl Setting for bool {
    fn parse(s: &str) -> Option<bool> { match s { "1" | "true" => Some(true), "0" | "false" => Some(false), _ => None } }
    fn json(&self) -> Value { json!(*self as u8) }
}
impl Setting for Vec<(f64, f64)> {
    fn parse(s: &str) -> Option<Self> {
        s.split(',').filter(|x| !x.is_empty()).map(|x| { let (a, b) = x.split_once(':')?; Some((f64::parse(a)?, f64::parse(b)?)) }).collect()
    }
    fn json(&self) -> Value { json!(self) }
}

macro_rules! params {
    ($($(#[$doc:meta])* $name:ident: $t:ty = $v:expr,)*) => {
        #[derive(Clone, Debug)]
        pub struct Params { $($(#[$doc])* pub $name: $t,)* }
        impl Default for Params { fn default() -> Self { Params { $($name: $v,)* } } }
        impl Params {
            /// Sets one parameter from text, e.g. ("radius", "2.5").
            pub fn set(&mut self, name: &str, value: &str) -> Result<(), String> {
                match name {
                    $(stringify!($name) => self.$name = Setting::parse(value).ok_or_else(|| format!("bad value for {name}: {value}"))?,)*
                    _ => return Err(format!("unknown parameter: {name}")),
                }
                Ok(())
            }
            pub fn json(&self) -> Value {
                let mut m = serde_json::Map::new();
                $(m.insert(stringify!($name).into(), self.$name.json());)*
                Value::Object(m)
            }
        }
    };
}

params! {
    /// mm, analysis voxel (also the analysis layer height)
    voxel: f64 = 0.25,
    /// mm, model layers this close to z = 0 are held by the build plate
    plate_tol: f64 = 0.3,
    /// deg from horizontal; steeper surfaces need no points of their own
    /// (PrusaSlicer treats 55 deg and steeper as safe; not measured on this printer)
    self_angle: f64 = 55.0,
    /// mm2 of layer area one contact point can hold against the peel force
    /// (value used by PrusaSlicer for 0.4 mm tips; not measured on this printer)
    area_per_point: f64 = 11.1,
    /// mm, points added for the peel force keep at least this distance
    min_spacing: f64 = 1.0,
    /// mm, a contact point holds the surface within this distance; also the limit for
    /// unsupported distance that builds up over several layers on a slope
    radius: f64 = 2.8,
    /// mm, how far a single layer may stick out past the layer below without a point
    /// (the first print with this tool used these two values: what went wrong on it was
    /// the load on a piece held by few tips and the thin structure, not the spacing.
    /// For a day they were 2.4 and 1.0, which put a third more points on the same figure)
    cantilever: f64 = 1.2,
    /// mm: a face flatter than self_angle has a point within this distance, even where the wall next
    /// to it is steep enough to need none. Without this rule the narrow rim of a tilted disc went
    /// 30 mm without a point, and the print tore open there (the value itself is not measured)
    tip_reach: f64 = 8.0,
    /// mm, diameter where the tip touches the model
    tip_d: f64 = 0.4,
    /// mm, the same for the point that holds an island: a whole piece of the model starts on
    /// it, and if it lets go that piece is lost (not measured)
    island_tip_d: f64 = 0.6,
    /// mm, tip length
    tip_len: f64 = 2.5,
    /// mm, tip diameter at the branch end
    tip_base_d: f64 = 1.0,
    /// mm, how far the tip goes into the model
    tip_sink: f64 = 0.15,
    /// mm, branch diameter at the tip end
    branch_d: f64 = 1.0,
    /// where a branch leaves the trunk it is at least its length / branch_slender thick (it is a
    /// beam held at one end: it bends most at the trunk, and a branch twice as long and
    /// just as thin gives way eight times as much). On the first print with this tool all
    /// branches were 1 mm thick, half of them over 14 mm long, and a piece was lost
    branch_slender: f64 = 10.0,
    /// mm, limit for that
    branch_d_max: f64 = 2.0,
    /// deg from horizontal, minimum steepness of a branch
    branch_angle: f64 = 45.0,
    /// mm, max horizontal distance trunk -> tip
    branch_reach: f64 = 20.0,
    /// mm, trunk diameter at the bottom (minimum)
    trunk_d: f64 = 3.0,
    /// mm, trunk diameter at the top: trunks taper, the load is smaller higher up
    trunk_top_d: f64 = 2.0,
    /// mm
    trunk_d_max: f64 = 5.0,
    /// trunks and tall pillars are at least height / slender thick
    slender: f64 = 30.0,
    /// (reach mm, angle deg) for tips the first pass could not reach: they may also
    /// drop straight down first. No strut is flatter than 45 deg (these were 35 and 30 deg
    /// with up to 55 mm reach at first: long, flat and springy), and the longer reach only
    /// leads to trunks that stand anyway: a new trunk is never further than branch_reach
    /// from the tips it is put up for
    /// On the command line: `--set relax=30:45,40:45`.
    relax: Vec<(f64, f64)> = vec![(30.0, 45.0), (40.0, 45.0)],
    /// mm, branches of the relaxed passes are longer and flatter, so thicker
    relax_branch_d: f64 = 1.5,
    /// mm, trunk foot diameter
    foot_d: f64 = 6.0,
    /// mm, trunk foot height
    foot_h: f64 = 4.0,
    /// mm, thickness of the pads and of the bars between them
    pad_h: f64 = 0.8,
    /// mm, pads and bars are this much narrower at the plate: a lip for the scraper
    pad_lip: f64 = 0.4,
    /// mm, single vertical pillar for low or lonely tips
    pillar_d: f64 = 1.2,
    /// mm, tips lower than this get their own pillar
    low_z: f64 = 8.0,
    /// mm, distance kept between structure and model
    clearance: f64 = 0.6,
    /// mm, diagonal braces between neighbouring trunks
    brace_d: f64 = 1.5,
    /// deg from horizontal
    brace_angle: f64 = 45.0,
    /// mm, only trunks at least this tall are braced (40 until the first print: a trunk is a
    /// pole that stands on one foot, the branches pull at it from the side, and only
    /// triangles keep it from swaying)
    brace_min_h: f64 = 15.0,
    /// mm, max distance between braced trunks
    brace_span: f64 = 30.0,
    /// mm, height of the first brace
    brace_first: f64 = 8.0,
    /// mm, vertical spacing of braces
    brace_step: f64 = 20.0,
    /// deg from horizontal: a trunk with no neighbour to lean on gets two legs at this angle;
    /// a branch too long to be made thick enough (over branch_slender x branch_d_max) gets
    /// a prop at this angle from lower down on its trunk
    leg_angle: f64 = 60.0,
    /// mm, from this trunk height on
    leg_min_h: f64 = 25.0,
    /// mm, width of the flat bars that tie the feet together
    raft_w: f64 = 4.0,
    /// besides the spanning tree, every foot is tied to this many nearest feet
    raft_links: usize = 2,
    /// mm, a strut that lands on the model is at most this long
    land_reach: f64 = 40.0,
    /// deg from horizontal, minimum steepness of such a strut
    land_angle: f64 = 30.0,
    /// mm, strut diameter
    land_d: f64 = 1.0,
    /// mm, diameter where the strut stands on the model
    land_tip_d: f64 = 0.5,
    /// a strut may only stand where at most this share of the outward directions is open
    land_exposure_max: f64 = 0.25,
    /// a tip from which at most this share of all directions is open counts as inside a cavity
    enclosed_max: f64 = 0.03,
    /// a strut may only stand on the model where at least this share of all directions around its
    land_open_min: f64 = 0.10,
    /// head is free for this many mm, so that a cutter can reach it (an island is held regardless)
    land_open_reach: f64 = 8.0,
    /// mm, in a gap narrower than this a support could not be cut out again:
    /// only islands get a pin there, other points are left out and reported
    gap_min: f64 = 4.0,
    /// peel force per mm2 of layer area, relative to the force behind area_per_point
    /// (a tilting vat peels more gently; lower this once it is measured)
    peel_factor: f64 = 1.0,
    /// mm, voxel of the load check
    load_voxel: f64 = 0.5,
    /// 1 = add points where the load check finds a tip pulled with more than load_limit; 0 = only report
    load_fix: bool = true,
    /// accepted pull on the worst tip of a part that hangs on few tips (up to load_few), in
    /// units of area_per_point of layer area. On the first print with this tool (limit 3.0
    /// everywhere) a strand of a cloak that hung on 2..4 tips at 2.0..2.5 was lost, strands
    /// on 1..4 tips at up to 1.4 came out well
    load_limit: f64 = 1.5,
    /// the same for a part that hangs on many tips (load_many or more; in between the limit
    /// rises evenly). If one of many tips lets go its neighbours take over, and the part is
    /// not as rigid as the check takes it to be. On that first print the base and the body
    /// hung on dozens of tips at up to 2.9 and came out well. ELEGOO SatelLite's default
    /// supports reach 0.8 / 3.5 / 11.1 in the same check on three test models
    load_limit_many: f64 = 2.5,
    load_few: usize = 6,
    load_many: usize = 20,
    /// mm: where a point for the load check finds no room at `radius` from the tips that hold
    /// the part (a small piece), it may sit this close to them
    load_spacing: f64 = 1.5,
    /// rounds of adding points where a tip would carry more than it can hold
    load_rounds: usize = 6,
    /// a point added for the load check sits where the surface normal points down at least this much
    load_facing: f64 = 0.4,
    /// a piece that hangs on its own tips (a blade, a strand printed from its point) may reach
    /// sideways past its nearest tip by at most this many times its thickness there, or it
    /// gets another point. Not measured: bending grows with (reach / thickness)^3, and with
    /// guessed values for the peel pressure and the stiffness of fresh resin 5..8 keeps the
    /// sag at a few percent of the thickness
    slender_reach: f64 = 6.0,
    /// the same for a piece that grows out of the rest of the part (a finger, a strand of hair, a
    /// sword held in a hand): the peel force on its newest layer bends every section below it,
    /// down to the last tip. Compared with slender_reach on a rod it comes out the same
    limb_reach: f64 = 6.0,
    /// a point for that may sit on a steeper surface than load_facing allows
    limb_facing: f64 = 0.2,
    /// mm2, layers of a piece smaller than this are not judged (3 voxels of the load check)
    limb_min_area: f64 = 0.75,
    /// mm2: a hollow that is shut off from the outside while it is printed and at least this big in
    /// one layer is reported: it sticks to the film like a suction cup. Not measured
    suction_min: f64 = 50.0,
    /// mm, and over at least this height
    suction_min_h: f64 = 1.0,
    /// mm3: closed cavities from this size on are reported
    cavity_min: f64 = 5.0,
    /// mm: a part that grows this high while the load check finds no tip holding it is reported
    load_blind_h: f64 = 1.5,
    /// 1 = where many points sit close together on a downward face, use thin walls with a row of
    /// teeth instead of single tips (generate() can limit this to some spots with rib_mask)
    ribs: bool = false,
    /// mm between neighbouring walls
    rib_spacing: f64 = 4.0,
    /// mm between teeth along a wall
    tooth_step: f64 = 1.6,
    /// mm, height of a tooth
    tooth_len: f64 = 1.0,
    /// mm, where a tooth touches the model
    tooth_d: f64 = 0.4,
    /// mm, wall thickness
    rib_t: f64 = 0.8,
    /// mm, wall height below the teeth
    rib_h: f64 = 2.5,
    /// mm between the legs that carry a wall
    rib_leg_step: f64 = 8.0,
    /// mm, where a leg leaves the wall
    rib_leg_d: f64 = 1.0,
    /// a group needs at least this many points close together to get walls
    rib_min_points: usize = 8,
    /// mm, shorter walls are not built
    rib_min_len: f64 = 5.0,
    /// walls only under surfaces whose normal points down at least this much
    rib_face: f64 = 0.45,
    /// how visible a surface facing straight down counts (underside of a skirt, an arm)
    under_weight: f64 = 0.5,
    /// mm: downward faces this close to the lowest point of the standing model are its bottom
    bottom_band: f64 = 3.0,
    /// mm, build volume (ELEGOO Saturn 4 Ultra 16K as I remember it; check your printer)
    plate_x: f64 = 211.68,
    plate_y: f64 = 118.37,
    plate_z: f64 = 220.0,
    /// how visible a surface facing straight back counts, compared with one facing the front
    back_weight: f64 = 0.15,
    /// visibility (see visibility()) up to which a surface counts as hidden: walls may go there
    hidden_max: f64 = 0.05,
    /// orientation search: skip directions whose largest layer is over this x the smallest possible
    layer_cap: f64 = 2.0,
    /// visibility above which a point added for the peel force or the lever is moved elsewhere
    visible_min: f64 = 0.25,
    /// mm, voxel of the independent check of the result (model + supports cut into layers)
    check_voxel: f64 = 0.1,
    /// mm3 and
    island_min: f64 = 0.1,
    /// mm: an island left in the result gets a support if it is at least this big and stays
    /// unsupported over at least this height (a flat patch that joins the layer above does not count)
    island_min_h: f64 = 0.3,
    /// mm, voxel of the collision grid
    coarse: f64 = 0.5,
    /// mm, voxel of the grid that keeps tips from going through thin strands
    fine: f64 = 0.2,
    /// mm, spacing of candidate trunk positions
    grid_step: f64 = 2.5,
}
