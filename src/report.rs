//! The result in words, as JSON and for viewer.html.
use crate::{check::small_island_lines, contacts::*, generate::Result, geom::*, mesh::*, params::Params, structure::*};
use serde_json::{json, Value};

pub fn report(r: &Result, p: &Params) -> String {
    let (s, l) = (&r.st.stats, &r.load);
    let at = |a: Option<V3>| a.map_or(String::new(), |a| format!(" at {a:?}"));
    let mut o = vec![format!("contact points      {}  (islands {}, added for the peel force {})", s.contacts, r.n_islands, r.layers.n_force)];
    if let Some(n) = r.on_visible { o.push(format!("on visible surfaces {n} of them")); }
    let walls = if s.walls > 0 { format!(", {} walls with {} teeth (instead of {} single points)", s.walls, s.teeth, s.replaced) } else { String::new() };
    o.push(format!("structure           {} trunks, {} single pillars, {} braces, {} legs, {} props under long branches{walls}", s.trunks, s.pillars, s.braces, s.legs, s.props));
    o.push(format!("standing on model   {}", s.landed));
    o.push(format!("left out            {}  (gap too narrow {}, deep in a hole {}, only visible landing spots {})", s.left_out(), s.left_narrow, s.left_hole, s.left_visible));
    o.push(format!("without a route     {}", s.unrouted));
    let vol: Vec<String> = s.volume.iter().filter(|v| v.1 != 0.0).map(|v| format!("{} {:.1}", v.0, v.1 / 1000.0)).collect();
    o.push(format!("support volume      {:.1} cm3  ({})", s.volume_cm3, vol.join(", ")));
    o.push(format!("largest layer       {:.0} mm2,  points missing for the peel force: {}", r.layers.max_area, r.force_deficit));
    o.push(format!("load check          worst tip pulled with {:.1} x area_per_point{} ({:.1} allowed for a part on {} tips), {} layer(s) over the limit, {} point(s) added{}",
        l.max, at(l.at), l.limit, l.tips, l.layers_over, r.added.iter().sum::<usize>(), if p.load_fix { "" } else { " (report only)" }));
    if l.reach_max > 0.0 {
        o.push(format!("slender pieces      reach past the nearest tip up to {:.1} x the allowed {:.0} x thickness{}, {} point(s) added for it",
            l.reach_max, p.slender_reach, if l.reach_max > 1.0 { at(l.reach_at) } else { String::new() }, r.added[1]));
    }
    o.push(format!("pieces that stick out  bent up to {:.1} x the limit, {} point(s) added for it, {} piece(s) still over the limit", l.limb_max, r.added[2], l.limbs.len()));
    for g in l.limbs.iter().take(8) {
        o.push(format!("                    WARNING at ({:.1}, {:.1}, {:.1}): {:.1} x the limit, layer area {:.1} mm2: may bend, support it by hand or turn the model", g.at[0], g.at[1], g.at[2], g.ratio, g.area));
    }
    if s.tip_touch > 0 { o.push(format!("tips                {} run close along the model and will be harder to remove", s.tip_touch)); }
    if !l.blind.is_empty() {
        o.push(format!("                    {} part(s) not checked: no tip was found holding them", l.blind.len()));
        for g in l.blind.iter().take(8) { o.push(format!("                    from ({:.1}, {:.1}, {:.1}) over {:.1} mm of height, layer area up to {:.0} mm2", g.at[0], g.at[1], g.at[2], g.height, g.area)); }
    }
    match &r.islands_left {
        None => o.push("check of the result not run".into()),
        Some(i) => {
            o.push(format!("check of the result {} island(s) left in model + supports", i.len()));
            for g in i { o.push(format!("                    at ({:.1}, {:.1}, {:.1}): {:.2} mm3, unsupported over {:.1} mm of height", g.pos[0], g.pos[1], g.pos[2], g.volume, g.height)); }
            if !r.islands_small.is_empty() { o.extend(small_island_lines(&r.islands_small, p.check_voxel).into_iter().map(|l| format!("                    {l}"))); }
        }
    }
    for g in r.cups.iter().take(8) {
        o.push(format!("WARNING suction cup  {:.0} mm2 shut off at ({:.1}, {:.1}), z {:.1} to {:.1}: needs a hole at its lowest point (near z {:.1})", g.area, g.at[0], g.at[1], g.z0, g.z1, g.z0));
    }
    if !r.closed.is_empty() {
        let v: Vec<String> = r.closed.iter().take(8).map(|v| format!("{v:.0}")).collect();
        o.push(format!("WARNING closed cavity  {} mm3, no opening: liquid resin would stay inside; --solid fills it", v.join(", ")));
    }
    o.join("\n")
}

fn stats(r: &Result) -> Value {
    let s = &r.st.stats;
    let vol: serde_json::Map<String, Value> = s.volume.iter().map(|v| (v.0.into(), json!(v.1))).collect();
    let t = &r.st.trunks;
    json!({"n_contacts": s.contacts, "n_trunks": s.trunks, "n_pillars": s.pillars, "n_unrouted": s.unrouted, "n_left_out": s.left_out(),
        "n_left_out_visible": s.left_visible, "n_left_out_narrow": s.left_narrow, "n_left_out_hole": s.left_hole, "n_landed": s.landed,
        "n_pins": s.pins, "n_enclosed": s.enclosed, "n_bent": s.bent, "n_path": s.paths, "n_braces": s.braces, "n_legs": s.legs, "n_props": s.props,
        "n_tip_fallback": s.tip_fallback, "n_tip_touch": s.tip_touch, "n_tip_blocked": s.tip_blocked, "volume_mm3": vol, "volume_total_cm3": s.volume_cm3,
        "trunk_heights": t.iter().map(|t| rnd(t.height, 1)).collect::<Vec<_>>(), "trunk_d": t.iter().map(|t| rnd(t.d, 1)).collect::<Vec<_>>(),
        "tips_per_trunk": t.iter().map(|t| t.tips).collect::<Vec<_>>(), "path_d": s.path_d, "n_walls": s.walls, "n_teeth": s.teeth, "n_replaced": s.replaced})
}

/// The statistics for --report.
pub fn report_json(r: &Result) -> Value {
    json!({"stats": stats(r), "n_islands": r.n_islands, "n_force": r.layers.n_force, "max_layer_area": r.layers.max_area, "force_deficit": r.force_deficit,
        "load": {"max": r.load.max, "limit": r.load.limit, "excess": r.load.excess, "layers_over": r.load.layers_over},
        "cups": r.cups.iter().map(|c| json!({"area": c.area, "at": c.at, "z0": c.z0, "z1": c.z1, "layers": c.layers})).collect::<Vec<_>>(), "closed": r.closed,
        "limbs": r.load.limbs.iter().map(|b| json!({"at": b.at, "ratio": rnd(b.ratio, 2), "area": rnd(b.area, 1)})).collect::<Vec<_>>(),
        "islands_small": r.islands_small.iter().map(|g| json!({"pos": rnd3(g.pos, 2), "area0": rnd(g.area0, 3), "height": rnd(g.height, 2)})).collect::<Vec<_>>(),
        "islands_left": r.islands_left.iter().flatten().map(|g| json!({"pos": rnd3(g.pos, 2), "volume": rnd(g.volume, 3), "height": rnd(g.height, 2)})).collect::<Vec<_>>()})
}

/// Slope of a surface with this normal, degrees from horizontal.
pub fn slope(n: V3) -> f64 { (-n[2]).clamp(-1.0, 1.0).acos().to_degrees() }

/// Where contacts sit on the standing model: on its bottom rim, on a surface facing down, sideways or up.
pub fn places(m: &Mesh, c: &[(V3, V3)], up: V3) -> Vec<&'static str> {
    let up = unit(up);
    let base = m.v.iter().map(|&p| dot(p, up)).fold(f64::INFINITY, f64::min);
    c.iter().map(|&(p, n)| if dot(p, up) - base < 0.5 { "rim" } else { match dot(n, up) { d if d < -0.3 => "down", d if d <= 0.3 => "side", _ => "up" } }).collect()
}

/// Supports from another program, to show side by side.
pub struct Other<'a> { pub name: &'a str, pub mesh: &'a Mesh, pub contacts: &'a [(V3, V3)] }

/// Writes <prefix>.glb and <prefix>.json for viewer.html.
pub fn write_view(prefix: &str, m: &Mesh, r: &Result, up: V3, other: Option<Other>, p: &Params) -> std::io::Result<()> {
    let ours = prims_to_mesh(&r.st.prims, p);
    let mut meshes = vec![("model", m), ("ours", &ours)];
    if let Some(o) = &other { meshes.push(("other", o.mesh)); }
    write_glb(format!("{prefix}.glb"), &meshes)?;
    let rows = |c: &[(V3, V3)]| -> Vec<Value> {
        c.iter().zip(places(m, c, up)).map(|(c, w)| json!({"p": rnd3(c.0, 2), "slope": rnd(slope(c.1), 1), "where": w})).collect()
    };
    let shown: Vec<(&Contact, &Fate)> = r.contacts.iter().zip(&r.st.fate).filter(|(c, _)| c.kind != Kind::RibLeg).collect();
    let mut list = rows(&shown.iter().map(|(c, _)| (c.pos, c.normal)).collect::<Vec<_>>());
    for (row, (c, f)) in list.iter_mut().zip(&shown) {
        row["kind"] = json!(c.kind.name());
        row["state"] = json!(match f { Fate::Unrouted => "unrouted", Fate::Landed => "landed", f if !f.supported() => "left_out", _ => "ok" });
    }
    let (a, b) = m.bounds();
    let mut d = json!({"model_cm3": rnd(m.volume_cm3(), 1), "max_layer_area": r.layers.max_area.round(), "bbox": [rnd3(a, 1), rnd3(b, 1)],
        "ours": {"contacts": list, "stats": stats(r), "params": p.json()}});
    if let Some(o) = other { d["other"] = json!({"name": o.name, "volume_cm3": rnd(o.mesh.volume_cm3(), 1), "contacts": rows(o.contacts)}); }
    std::fs::write(format!("{prefix}.json"), d.to_string())
}
