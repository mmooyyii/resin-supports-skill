//! The command line.
use clap::{Args, Parser, Subcommand};
use rayon::prelude::*;
use std::path::{Path, PathBuf};
use std::time::Instant;
use supportgen::{check::*, generate::*, geom::*, mesh::Mesh, model::*, orient::*, params::Params, prepare::*, report::*, shapes, solid::*, structure::*};

type Res<T = ()> = std::result::Result<T, String>;

/// Supports for resin (MSLA) prints: fewer contact points, a structure that is easy to cut away.
///
/// Experimental: the default parameters are not validated. Look at the result before you print it.
#[derive(Parser)]
#[command(version, max_term_width = 110)]
struct Cli { #[command(subcommand)] cmd: Cmd }

#[derive(Subcommand)]
enum Cmd {
    /// Generate supports for an oriented STL (mm, build plate at z = 0)
    Generate(Generate),
    /// Turn a .glb, .gltf or .stl into an STL that is ready for `generate`: scale, make it one solid, lean back, lift
    Prepare(Prepare),
    /// Search the print orientation and compare the best ones with the model standing straight up
    Orient(Orient),
    /// Contacts and volume for a grid of orientations
    Sweep(Sweep),
    /// List everything in a model + supports STL that would be printed in mid-air (exit code 1 if there is something)
    Check(Check),
    /// Compare with the automatic supports of ELEGOO SatelLite: an STL with model and supports exported from there
    Compare(Compare),
    /// One summary line per model
    Models {
        /// name=path[:lift]; lift in mm, default 3; 0 = leave it on the plate
        #[arg(required = true)] models: Vec<String>,
    },
    /// Write a made-up figure to try things on
    Example { #[arg(default_value = "figure.stl")] out: PathBuf },
}

#[derive(Args)]
struct Settings {
    /// Override a parameter, e.g. --set self_angle=50 (see src/params.rs)
    #[arg(long = "set", value_name = "NAME=VALUE")] set: Vec<String>,
}
impl Settings {
    fn params(&self, ribs: bool) -> Res<Params> {
        let mut p = Params { ribs, ..Default::default() };
        for s in &self.set { let (k, v) = s.split_once('=').ok_or(format!("expected NAME=VALUE: {s}"))?; p.set(k, v)?; }
        Ok(p)
    }
}

fn vec3(s: &str) -> Res<V3> {
    let v: Vec<f64> = s.split(',').map(|x| x.trim().parse().map_err(|_| format!("not a number: {x}"))).collect::<Res<_>>()?;
    let v: V3 = v.try_into().map_err(|_| "expected x,y,z".to_string())?;
    if norm(v) > 0.0 { Ok(unit(v)) } else { Err("a direction cannot be 0,0,0".into()) }
}

#[derive(Args)]
struct Generate {
    /// Binary STL, already in print orientation
    model: PathBuf,
    /// Supports only
    #[arg(short, long, default_value = "supports.stl")] out: PathBuf,
    /// Also write model + supports as ONE closed shell (re-meshed at 0.06 mm): the file for the slicer
    #[arg(long)] solid: Option<PathBuf>,
    /// Also write model + supports into one STL. The supports stay separate sticks that cross each other: a slicer may
    /// want to repair this file, prefer --solid
    #[arg(long)] merged: Option<PathBuf>,
    /// Move the model so that its lowest point is this many mm above the plate (0 = stand it on the plate; default: leave it)
    #[arg(long)] lift: Option<f64>,
    /// Write PREFIX.glb and PREFIX.json for viewer.html
    #[arg(long, value_name = "PREFIX")] view: Option<String>,
    /// The "up" direction of the standing model in the coordinates of the input
    #[arg(long, default_value = "0,0,1", value_parser = vec3, allow_hyphen_values = true)] up: V3,
    /// The direction the standing model faces (in the coordinates of the input). With it, points are kept off visible
    /// surfaces and walls are used on hidden ones
    #[arg(long, value_parser = vec3, allow_hyphen_values = true)] front: Option<V3>,
    /// Search the print orientation first; the input may then stand in any pose
    #[arg(long, requires = "front")] orient: bool,
    /// Write the statistics as JSON
    #[arg(long)] report: Option<PathBuf>,
    #[command(flatten)] settings: Settings,
    #[arg(short, long)] quiet: bool,
}

#[derive(Args)]
struct Prepare {
    src: PathBuf,
    out: PathBuf,
    /// Scale the standing model to this height in mm
    #[arg(long, conflicts_with = "scale")] height: Option<f64>,
    #[arg(long, default_value_t = 1.0)] scale: f64,
    /// Re-meshing resolution in mm
    #[arg(long, default_value_t = 0.15)] voxel: f64,
    /// Do not re-mesh (the input must already be one closed solid)
    #[arg(long)] keep_mesh: bool,
    /// Turn about the vertical axis first, degrees (the model should face -y)
    #[arg(long, default_value_t = 0.0, allow_hyphen_values = true)] yaw: f64,
    /// Lean back by this many degrees (the front turns up)
    #[arg(long, default_value_t = 0.0, allow_hyphen_values = true)] lean: f64,
    /// Mm between the plate and the lowest point
    #[arg(long, default_value_t = 4.0)] lift: f64,
}

#[derive(Args)]
struct Orient {
    stl: PathBuf,
    /// Up direction of the standing model
    #[arg(long, value_parser = vec3, allow_hyphen_values = true)] up: V3,
    /// Direction the standing model faces
    #[arg(long, value_parser = vec3, allow_hyphen_values = true)] front: V3,
    #[arg(long, default_value_t = 5.0)] lift: f64,
    /// How many orientations get the full run
    #[arg(long, default_value_t = 3)] top: usize,
    /// Write the best orientation (lifted) as STL
    #[arg(long)] out: Option<PathBuf>,
    /// Weights, e.g. visible=3,support=1 (others: volume, islands, layer, height)
    #[arg(long, value_name = "NAME=VALUE,...")] w: Option<String>,
}

#[derive(Args)]
struct Sweep {
    /// A model, or an export with model and supports (the biggest shell is taken)
    stl: PathBuf,
    #[arg(long, default_value = "0,0,1", value_parser = vec3, allow_hyphen_values = true)] up: V3,
    #[arg(long, default_value_t = 3.0)] lift: f64,
    #[arg(long, value_delimiter = ',', default_value = "10,20,30,40,50", allow_hyphen_values = true)] tilts: Vec<f64>,
    #[arg(long, value_delimiter = ',', default_value = "-60,-30,0,30,60", allow_hyphen_values = true)] yaws: Vec<f64>,
}

#[derive(Args)]
struct Check {
    stl: PathBuf,
    /// Mm
    #[arg(long, default_value_t = 0.1)] voxel: f64,
    /// Mm3
    #[arg(long, default_value_t = Params::default().island_min)] min_volume: f64,
    /// Mm; an island is listed if it is at least this big and stays unsupported over at least this height (a flat patch
    /// that joins the layer above does not count)
    #[arg(long, default_value_t = Params::default().island_min_h)] min_height: f64,
}

#[derive(Args)]
struct Compare {
    stl: PathBuf,
    /// The standing "up" direction in print coordinates
    #[arg(long, default_value = "0,0,1", value_parser = vec3, allow_hyphen_values = true)] up: V3,
    /// Write our supports as STL
    #[arg(long)] out: Option<PathBuf>,
    #[arg(long, value_name = "PREFIX")] view: Option<String>,
}

fn load(p: &Path) -> Res<Mesh> { Mesh::load_stl(p).map_err(|e| format!("{}: {e}", p.display())) }
fn save(m: &Mesh, p: &Path) -> Res { m.write_stl(p).map_err(|e| format!("{}: {e}", p.display())) }
fn degrees_between(a: V3, b: V3) -> f64 { dot(a, b).clamp(-1.0, 1.0).acos().to_degrees() }
fn silent(_: &str) {}

fn main() -> std::process::ExitCode {
    let r = match Cli::parse().cmd {
        Cmd::Generate(a) => run_generate(a),
        Cmd::Prepare(a) => run_prepare(a),
        Cmd::Orient(a) => run_orient(a),
        Cmd::Sweep(a) => run_sweep(a),
        Cmd::Check(a) => match run_check(a) { Ok(true) => return 1.into(), r => r.map(|_| ()) },
        Cmd::Compare(a) => run_compare(a),
        Cmd::Models { models } => models.iter().enumerate().try_for_each(|(i, m)| run_model(m, i == 0)),
        Cmd::Example { out } => run_example(&out),
    };
    if let Err(e) = r { eprintln!("error: {e}"); return 2.into(); }
    0.into()
}

fn run_generate(a: Generate) -> Res {
    let p = a.settings.params(a.front.is_some())?;
    let t0 = Instant::now();
    let quiet = a.quiet;
    let log = move |s: &str| if !quiet { println!("{s}  [{:.1}s]", t0.elapsed().as_secs_f64()) };
    let input = load(&a.model)?.outward();
    if input.f.is_empty() { return Err("the model has no triangles".into()); }
    let mut written = vec![a.out.display().to_string()];
    let mut up = a.up;
    let (model, r) = if let Some(front) = a.front {
        let standing = Model::new(input);
        let vis = visibility(&standing, &p, a.up, front);
        let lift = a.lift.unwrap_or(5.0);
        let mut cands: Vec<Placed> = if a.orient {
            search(&standing.mesh, &vis, &Search { lift, ..Default::default() }, &p, &log)?.into_iter().map(|d| Placed::new(&standing.mesh, d, lift)).collect()
        } else {
            let z = a.lift.map_or(0.0, |l| l - standing.mesh.bounds().0[2]);
            let mut mesh = standing.mesh.clone();
            for q in &mut mesh.v { q[2] += z; }
            vec![Placed { mesh, rot: IDENTITY, up: z }]
        };
        // the quick score of the search knows nothing of the lever: run the real thing for every candidate
        let hush = cands.len() > 1;
        let mut runs: Vec<(Model, Result)> = cands.par_iter_mut().map(|c| {
            let m = Model::new(std::mem::take(&mut c.mesh));
            let r = generate_hidden(&m, &p, &c.vis(&vis), if hush { &silent } else { &log });
            (m, r)
        }).collect();
        let mut k = 0;
        if a.orient {
            for (c, (_, r)) in cands.iter().zip(&runs) {
                println!("  candidate lean {:.0} deg: {} contacts, {} on visible surfaces, {:.1} cm3, largest layer {:.0} mm2, load {:.1}", degrees_between(c.rot[2], a.up),
                    r.st.stats.contacts, r.on_visible.unwrap_or(0), r.st.stats.volume_cm3, r.layers.max_area, r.load.max);
            }
            let rows: Vec<Row> = runs.iter().map(|(_, r)| Row { visible: r.on_visible.unwrap_or(0) as f64, contacts: r.st.stats.contacts as f64, volume: r.st.stats.volume_cm3, layer: r.layers.max_area, over: r.load.excess }).collect();
            k = argmin(full_rank(&rows, &WEIGHTS, &p)).unwrap();
            println!("  orientation: lean {:.0} deg from standing", degrees_between(cands[k].rot[2], a.up));
        }
        let (m, mut r) = runs.swap_remove(k);
        let c = &cands[k];
        up = mat_vec(&c.rot, a.up);
        if a.orient && a.merged.is_none() {
            let f = a.out.with_file_name(format!("{}-model.stl", a.out.file_stem().unwrap_or_default().to_string_lossy()));
            save(&m.mesh, &f)?;
            written.push(f.display().to_string());
        }
        let vis = c.vis(&vis);
        log("island check ...");
        r.check_islands(&m, &p, &|c, n| vis(c, n) <= p.hidden_max, &log);
        r.see(&vis, &p);
        (m, r)
    } else {
        let m = Model::new(match a.lift { Some(l) => input.lifted(l), None => input });
        let r = generate(&m, &p, &log);
        (m, r)
    };
    let supports = prims_to_mesh(&r.st.prims, &p);
    save(&supports, &a.out)?;
    if a.merged.is_some() || a.solid.is_some() {
        let all = model.mesh.joined(&supports);
        if let Some(f) = &a.merged { save(&all, f)?; written.push(f.display().to_string()); }
        if let Some(f) = &a.solid {
            log("one closed shell ...");
            let one = solid_union(&all, 0.06, 0.004);
            save(&one, f)?;
            written.push(f.display().to_string());
            let open = open_edges(&load(f)?);           // of the file as it was written, in the precision of an STL
            println!("one closed shell    {} triangles, {:.1} cm3 (model {:.1} + supports {:.1}){}", one.f.len(), one.volume_cm3(), model.mesh.volume_cm3(), r.st.stats.volume_cm3,
                if open == 0 { String::new() } else { format!("; {open} edge(s) without exactly two faces: the slicer may ask to repair it") });
        }
    }
    if let Some(v) = &a.view { write_view(v, &model.mesh, &r, up, None, &p).map_err(|e| format!("{v}: {e}"))?; written.push(format!("{v}.glb/.json")); }
    if let Some(f) = &a.report { std::fs::write(f, format!("{:#}\n", report_json(&r))).map_err(|e| format!("{}: {e}", f.display()))?; }
    println!("{}\nwritten {}  [{:.1}s]", report(&r, &p), written.join(", "), t0.elapsed().as_secs_f64());
    Ok(())
}

fn print_up(up: V3) { println!("standing \"up\" in print coordinates (for --up): {:.4},{:.4},{:.4}", up[0], up[1], up[2]); }

fn run_prepare(a: Prepare) -> Res {
    let mut m = read_mesh(&a.src)?;
    let (lo, hi) = m.bounds();
    let k = a.height.map_or(a.scale, |h| h / (hi[2] - lo[2]));
    for p in &mut m.v { *p = mul(*p, k); }
    let n = m.f.len();
    if !a.keep_mesh { m = solidify(&m, a.voxel); }
    let (m, up) = turn(m, a.yaw, a.lean, a.lift);
    let (lo, hi) = m.bounds();
    println!("source {n} triangles -> {} triangles, {:.1} cm3, {:.0} x {:.0} x {:.0} mm (x, y, z incl. lift)", m.f.len(), m.volume_cm3(), hi[0] - lo[0], hi[1] - lo[1], hi[2]);
    save(&m, &a.out)?;
    println!("written {}", a.out.display());
    print_up(up);
    Ok(())
}

fn run_example(out: &Path) -> Res {
    let (m, up) = turn(shapes::figure(), 0.0, 25.0, 4.0);
    save(&m, out)?;
    println!("written {}  ({} triangles, {:.1} cm3, {:.0} mm tall)", out.display(), m.f.len(), m.volume_cm3(), m.bounds().1[2]);
    print_up(up);
    Ok(())
}

fn run_orient(a: Orient) -> Res {
    let p = Params::default();
    let mut w = WEIGHTS;
    for kv in a.w.iter().flat_map(|s| s.split(',')).filter(|s| !s.is_empty()) {
        let (k, v) = kv.split_once('=').ok_or(format!("expected NAME=VALUE: {kv}"))?;
        let i = MEASURES.iter().position(|m| *m == k).ok_or(format!("unknown weight: {k}"))?;
        w[i] = v.parse().map_err(|_| format!("not a number: {v}"))?;
    }
    let model = Model::new(load(&a.stl)?.outward());
    let vis = visibility(&model, &p, a.up, a.front);
    let mut dirs = search(&model.mesh, &vis, &Search { weights: w, top: a.top, lift: a.lift, ..Default::default() }, &p, &|s| println!("{s}"))?;
    dirs.push(a.up);                                    // standing straight up, for comparison
    let runs: Vec<(Row, Result, V3, Placed)> = dirs.par_iter().map(|&d| {
        let c = Placed::new(&model.mesh, d, a.lift);
        let m = Model::new(c.mesh.clone());
        let r = generate(&m, &p, &silent);
        let v = c.vis(&vis);
        let visible = r.touching().map(|x| v(x.pos, x.normal)).sum();
        let row = Row { visible, contacts: r.st.stats.contacts as f64, volume: r.st.stats.volume_cm3, layer: r.layers.max_area, over: r.load.excess };
        (row, r, d, c.clone())
    }).collect();
    let rows: Vec<Row> = runs.iter().map(|r| Row { ..r.0 }).collect();
    let score = full_rank(&rows, &w, &p);
    let mut order: Vec<usize> = (0..runs.len()).collect();
    order.sort_by(|&a, &b| score[a].total_cmp(&score[b]));
    println!("rank  lean   up direction            | contacts (on visible faces) | supports | load | left out | height, footprint");
    for (n, &k) in order.iter().enumerate() {
        let (row, r, d, c) = &runs[k];
        let (lo, hi) = c.mesh.bounds();
        println!("{:4}  {:4.0}   {:<22} | {:4} ({:5.1}) | {:5.1} cm3 | {:4.1} | {} | {:.0} mm, {:.0} x {:.0} mm{}", n + 1, degrees_between(*d, a.up), format!("{:.3},{:.3},{:.3}", d[0], d[1], d[2]),
            r.st.stats.contacts, row.visible, row.volume, r.load.max, r.st.stats.left_out(), hi[2], hi[0] - lo[0], hi[1] - lo[1], if k + 1 == runs.len() { "   (standing straight up)" } else { "" });
    }
    if let Some(f) = &a.out {
        let b = &runs[order[0]];
        save(&b.3.mesh, f)?;
        println!("written {} (lean {:.0} deg)", f.display(), degrees_between(b.2, a.up));
        print_up(mat_vec(&b.3.rot, a.up));
    }
    Ok(())
}

fn run_sweep(a: Sweep) -> Res {
    let p = Params::default();
    let m = load(&a.stl)?.largest_shell().0.outward();
    let r0 = rot_to_z(a.up);
    println!("yaw tilt | contacts side/up unrouted | supports cm3 | height mm | footprint mm | max layer mm2");
    for &yaw in &a.yaws { for &tilt in &a.tilts {
        let (s, c) = tilt.to_radians().sin_cos();
        let r = mat_mul(&[[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]], &rot_z(yaw.to_radians()));
        let turned = mat_mul(&r, &r0);
        let model = Model::new(Mesh { v: m.v.iter().map(|&q| mat_vec(&turned, q)).collect(), f: m.f.clone() }.lifted(a.lift));
        let g = generate(&model, &p, &silent);
        let up = mat_vec(&r, [0.0, 0.0, 1.0]);
        let at: Vec<(V3, V3)> = g.contacts.iter().map(|c| (c.pos, c.normal)).collect();
        let side = places(&model.mesh, &at, up).iter().filter(|w| matches!(**w, "side" | "up")).count();
        let (mut lo, mut hi) = model.mesh.bounds();
        for q in g.st.prims.iter().flat_map(|q| [q.p0, q.p1]) { for k in 0..2 { lo[k] = lo[k].min(q[k]); hi[k] = hi[k].max(q[k]); } }
        println!("{yaw:4.0} {tilt:4.0} | {:4} {side:3} {:2} | {:5.1} | {:5.1} | {:5.1} x {:5.1} | {:4.0}", g.st.stats.contacts, g.st.stats.unrouted, g.st.stats.volume_cm3, hi[2], hi[0] - lo[0], hi[1] - lo[1], g.layers.max_area);
    } }
    Ok(())
}

/// Returns whether something would be printed in mid-air.
fn run_check(a: Check) -> Res<bool> {
    let p = Params { island_min: a.min_volume, island_min_h: a.min_height, ..Default::default() };
    let (big, rest): (Vec<_>, Vec<_>) = find_islands(&load(&a.stl)?, a.voxel, p.plate_tol).into_iter().partition(|g| island_counts(g, &p));
    println!("{} island(s); {} smaller or flat ones (total {:.3} mm3, largest {:.3} mm3)", big.len(), rest.len(), rest.iter().map(|g| g.volume).sum::<f64>(), rest.iter().map(|g| g.volume).fold(0.0, f64::max));
    for g in &big { println!("  at ({:.1}, {:.1}, {:.1}): {:.3} mm3, starts with {:.2} mm2, unsupported over {:.1} mm of height", g.pos[0], g.pos[1], g.pos[2], g.volume, g.area0, g.height); }
    if !rest.is_empty() { for l in small_island_lines(&rest, a.voxel) { println!("  {l}"); } }
    Ok(!big.is_empty())
}

/// Number of values below 15, 30, 45 and above.
fn by_slope(v: impl Iterator<Item = f64>) -> [usize; 4] { v.fold([0; 4], |mut h, a| { h[if a < 15.0 { 0 } else if a < 30.0 { 1 } else if a < 45.0 { 2 } else { 3 }] += 1; h }) }

fn run_compare(a: Compare) -> Res {
    const BALL: usize = 1984;       // every contact point of SatelLite is a separate ball of 0.5 mm diameter with this many triangles
    let p = Params::default();
    let all = load(&a.stl)?;
    let (m, sup) = all.largest_shell();
    let model = Model::new(m.outward());
    let m = &model.mesh;
    let (id, n) = sup.shells();
    let mut faces = vec![vec![]; n];
    for (f, i) in sup.f.iter().zip(id) { faces[i as usize].push(*f); }
    let balls: Vec<V3> = faces.iter().filter(|f| f.len() == BALL).map(|f| {
        let mut v: Vec<u32> = f.iter().flatten().copied().collect();
        v.sort_unstable();
        v.dedup();
        mul(v.iter().fold([0.0; 3], |s, &i| add(s, sup.v[i as usize])), 1.0 / v.len() as f64)
    }).collect();
    println!("model {:.1} cm3 | SatelLite: {} contacts, supports {:.1} cm3", m.volume_cm3(), balls.len(), sup.volume_cm3());
    let r = generate(&model, &p, &silent);
    println!("{}", report(&r, &p));
    // centre, normal, area of the model triangles; the surface normal at a SatelLite contact is that of the nearest one
    let tri: Vec<(V3, V3, f64)> = m.f.iter().map(|&f| { let t = m.corners(f); let c = cross(sub(t[1], t[0]), sub(t[2], t[0])); (mul(add(add(t[0], t[1]), t[2]), 1.0 / 3.0), mul(c, 1.0 / norm(c).max(1e-30)), norm(c) / 2.0) }).collect();
    let sat: Vec<(V3, V3)> = balls.par_iter().map(|&q| (q, tri[argmin(tri.iter().map(|t| dist2(t.0, q))).unwrap()].1)).collect();
    let ours: Vec<(V3, V3)> = r.touching().map(|c| (c.pos, c.normal)).collect();
    let both = [("ours", &ours), ("SatelLite", &sat)];
    println!("\ncontacts by slope of the surface (deg from horizontal): 0-15 / 15-30 / 30-45 / 45+");
    for (name, c) in both { println!("  {name:<9} {:?}", by_slope(c.iter().map(|c| slope(c.1)))); }
    println!("distance from a point on a downward surface to the nearest contact (mm): median / 90% / 99%");
    for (lo, hi) in [(0.0, 15.0), (15.0, 30.0), (30.0, 45.0)] {
        let mut sum = 0.0;
        let cum: Vec<(f64, V3)> = tri.iter().filter(|t| (lo..hi).contains(&slope(t.1))).map(|t| { sum += t.2; (sum, t.0) }).collect();
        if cum.is_empty() { continue; }
        let mut rng = Rng(0);
        let pick: Vec<V3> = (0..20000).map(|_| { let x = rng.next() * sum; cum[cum.partition_point(|c| c.0 < x).min(cum.len() - 1)].1 }).collect();
        for (name, c) in both {
            if c.is_empty() { continue; }
            let d: Vec<f64> = pick.par_iter().map(|&q| c.iter().map(|c| dist2(c.0, q)).fold(f64::INFINITY, f64::min).sqrt()).collect();
            println!("  slope {lo:2.0}-{hi:2.0} {name:<9} {:.2} / {:.2} / {:.2}", median(&d), quantile(&d, 0.9), quantile(&d, 0.99));
        }
    }
    println!("where the contacts sit on the standing model: bottom rim / facing down / sideways / up");
    for (name, c) in both {
        let w = places(m, c, a.up);
        let n = |k: &str| w.iter().filter(|x| **x == k).count();
        println!("  {name:<9} {} / {} / {} / {}", n("rim"), n("down"), n("side"), n("up"));
    }
    let disc = |n: usize, d: f64| n as f64 * std::f64::consts::PI * (d / 2.0).powi(2);
    println!("total contact area: ours {:.1} mm2, SatelLite {:.1} mm2", disc(ours.len(), p.tip_d), disc(sat.len(), 0.49));
    if let Some(f) = &a.out { save(&prims_to_mesh(&r.st.prims, &p), f)?; println!("written {}", f.display()); }
    if let Some(v) = &a.view {
        write_view(v, m, &r, a.up, Some(Other { name: "SatelLite", mesh: &sup, contacts: &sat }), &p).map_err(|e| format!("{v}: {e}"))?;
        println!("written {v}.glb / .json");
    }
    Ok(())
}

fn run_model(arg: &str, head: bool) -> Res {
    if head { println!("model | tris | vol cm3 | height | max layer mm2 | still missing | contacts (islands, added for peel force) | by slope <15/15-30/30-45/45+ | on model / left out / unrouted | trunks/pillars | supports cm3 (% of model) | min clearance | sec"); }
    let (name, rest) = arg.split_once('=').ok_or(format!("expected name=path[:lift]: {arg}"))?;
    let (path, lift) = rest.rsplit_once(':').and_then(|(a, l)| Some((a, l.parse::<f64>().ok()?))).unwrap_or((rest, 3.0));
    let t0 = Instant::now();
    let p = Params::default();
    let m = Model::new(load(Path::new(path))?.largest_shell().0.outward().lifted(lift));
    let r = generate(&m, &p, &silent);
    let s = &r.st.stats;
    let vol = m.mesh.volume_cm3();
    let (worst, part) = r.clearance(&m, &p);
    println!("{name} | {} | {vol:.1} | {:.0} | {:.0} | {} | {} ({}, {}) | {:?} | {} / {} / {} | {}/{} | {:.1} ({:.0}%) | {worst:.2} {} | {:.1}",
        m.mesh.f.len(), m.mesh.bounds().1[2], r.layers.max_area, r.force_deficit, s.contacts, r.n_islands, r.layers.n_force,
        by_slope(r.touching().map(|c| slope(c.normal))), s.landed, s.left_out(), s.unrouted, s.trunks, s.pillars, s.volume_cm3, 100.0 * s.volume_cm3 / vol,
        part.map_or("-".into(), |p| format!("{p:?}").to_lowercase()), t0.elapsed().as_secs_f64());
    Ok(())
}
