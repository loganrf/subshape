//! The drawings of the analyses: "Subshape submerged state" and "Subshape buoyancy against depth"
//! (S1c), "Subshape drag" and "Subshape speed and endurance" (S2). Each is one A3 sheet with tables and charts from the
//! marinekit drawing kit.

use serde_json::{Value, json};

use crate::craft::plugin::types::PluginError;
use crate::water::Water;
use marinekit_host::draw::{self, Art, Rect, Series};

pub const HYDRO_DRAWING: &str = "Subshape submerged state";
pub const DEPTH_DRAWING: &str = "Subshape buoyancy against depth";
pub const PERF_DRAWING: &str = "Subshape speed and endurance";
pub const DRAG_DRAWING: &str = "Subshape drag";

fn n(v: &Value) -> f64 {
    v.as_f64().unwrap_or(f64::NAN)
}

fn fmt(x: f64, dp: usize) -> String {
    if x.is_finite() { format!("{:.dp$}", if x.abs() < 0.5 * 10f64.powi(-(dp as i32)) { 0.0 } else { x }) } else { "-".into() }
}

/// The rows (name, value, unit) of the summary table of the submerged state.
pub fn hydro_rows(w: &Water, depth: f64, s: &Value) -> Vec<(String, String, String)> {
    let b = &s["centre_of_buoyancy"];
    let g = &s["centre_of_gravity"];
    let a = &s["advice"];
    let mut rows = vec![
        ("Water".to_string(), w.name.clone(), String::new()),
        ("Salinity S".into(), fmt(w.salinity, 2), "g/kg".into()),
        ("Temperature T".into(), fmt(w.temperature, 1), "°C".into()),
        ("Depth".into(), fmt(depth, 1), "m".into()),
        ("Density".into(), fmt(n(&s["density"]), 3), "kg/m³".into()),
        ("Volume".into(), fmt(n(&s["volume"]) * 1e3, 3), "L".into()),
        ("B x, y, z".into(), format!("{}, {}, {}", fmt(n(&b[0]), 4), fmt(n(&b[1]), 4), fmt(n(&b[2]), 4)), "m".into()),
        ("Mass".into(), fmt(n(&s["mass"]), 3), "kg".into()),
        ("G x, y, z".into(), format!("{}, {}, {}", fmt(n(&g[0]), 4), fmt(n(&g[1]), 4), fmt(n(&g[2]), 4)), "m".into()),
        ("Buoyancy".into(), fmt(n(&s["buoyancy"]), 2), "N".into()),
        ("Net buoyancy".into(), format!("{} ({} kg)", fmt(n(&s["net"]), 2), fmt(n(&s["net_kg"]), 3)), "N".into()),
        ("Net, % of mass".into(), format!("{} (band {} to {})", fmt(n(&s["net_pct"]), 2), s["band"][0], s["band"][1]), "%".into()),
    ];
    if s["stable"].as_bool() == Some(true) {
        rows.push(("BG".into(), fmt(n(&s["bg"]) * 1e3, 1), "mm".into()));
        rows.push(("Heel at rest".into(), fmt(n(&s["heel"]), 2), "° (+ stbd down)".into()));
        rows.push(("Trim at rest".into(), fmt(n(&s["trim"]), 2), "° (+ bow down)".into()));
    } else {
        rows.push(("Stability".into(), "FAIL: G not below B".into(), String::new()));
    }
    let add = n(&a["ballast_kg"]);
    if let Some(at) = a["ballast_at"].as_array() {
        rows.push((if add >= 0.0 { "Advice: add" } else { "Advice: remove" }.into(),
                   format!("{} kg at x {}, y {}", fmt(add.abs(), 3), fmt(n(&at[0]), 3), fmt(n(&at[1]), 3)), "m".into()));
    }
    if n(&a["foam_volume"]) > 0.0 {
        rows.push(("Advice: foam".into(), fmt(n(&a["foam_volume"]) * 1e3, 3), "L".into()));
    }
    rows
}

fn table3(art: &mut Art, r: Rect, title: &str, rows: &[(String, String, String)]) {
    let cols = vec![
        ("Item".to_string(), rows.iter().map(|x| x.0.clone()).collect()),
        ("Value".to_string(), rows.iter().map(|x| x.1.clone()).collect()),
        ("Unit".to_string(), rows.iter().map(|x| x.2.clone()).collect()),
    ];
    draw::table(art, r, title, &cols);
}

/// The drawing of `sub-hydro`: the summary table, the righting moment from 0 to 180°, and a side
/// view of the extents with B and G.
pub fn hydro(w: &Water, depth: f64, s: &Value, design: &Value) -> Result<Value, PluginError> {
    let mut art = Art::default();
    let p = draw::panels(3);
    let mut it = p.into_iter();
    let (r_table, r_curve, r_side) = (it.next().unwrap(), it.next().unwrap(), it.next().unwrap());
    table3(&mut art, r_table, "Submerged state", &hydro_rows(w, depth, s));
    let curve: Vec<[f64; 2]> = s["curve"].as_array().into_iter().flatten().map(|c| [n(&c["angle"]), n(&c["moment"])]).collect();
    let _ = draw::chart(&mut art, r_curve, "Righting moment M = F_B·BG·sin α, in roll and in pitch (the same)", "Angle from rest (°)",
                "Moment (N·m)", &[Series { label: String::new(), points: curve, kind: "visible", label_at: None }],
                Some((0.0, 180.0)), None);
    // Side view (x, z): the box of the buoyant bodies, B and G.
    let ext = &design["extents"];
    let (x0, x1, z0, z1) = (n(&ext["x"][0]), n(&ext["x"][1]), n(&ext["z"][0]), n(&ext["z"][1]));
    let pad = 0.1 * (x1 - x0).max(z1 - z0);
    let bx = Series { label: String::new(), points: vec![[x0, z0], [x1, z0], [x1, z1], [x0, z1], [x0, z0]], kind: "hidden", label_at: None };
    let axis = Series { label: String::new(), points: vec![[x0, (z0 + z1) / 2.0], [x1, (z0 + z1) / 2.0]], kind: "centre", label_at: None };
    // The heights are drawn larger than the lengths, so that B and G are apart.
    let zpad = 0.6 * (z1 - z0).max(1e-6);
    let map = draw::chart(&mut art, r_side, "Side view (z not to scale): box of the buoyant bodies, hull axis, B and G",
                          "x from the aft end (m)", "z (m)", &[bx, axis], Some((x0 - pad, x1 + pad)), Some((z0 - zpad, z1 + zpad)));
    let b = &s["centre_of_buoyancy"];
    let g = &s["centre_of_gravity"];
    draw::callouts(&mut art, &map, &[("B".into(), n(&b[0]), n(&b[2])), ("G".into(), n(&g[0]), n(&g[2]))]);
    draw::publish(HYDRO_DRAWING, "Subshape: submerged state (UW-10 to UW-15)", art)
}

/// The drawing of `sub-depth`: net buoyancy and trim against depth, one curve per water case,
/// and the table.
pub fn depth(rows: &[Value], rated: f64) -> Result<Value, PluginError> {
    let mut art = Art::default();
    let mut waters: Vec<String> = vec![];
    for r in rows {
        let w = r["water"].as_str().unwrap_or("").to_string();
        if !waters.contains(&w) {
            waters.push(w);
        }
    }
    let curve = |key: &str| -> Vec<Series> {
        waters.iter().map(|w| Series {
            label: w.clone(),
            points: rows.iter().filter(|r| r["water"] == w.as_str()).map(|r| [n(&r["depth"]), n(&r[key])]).filter(|p| p[1].is_finite()).collect(),
            kind: "visible", label_at: None,
        }).collect()
    };
    let p = draw::panels(3);
    let mut it = p.into_iter();
    let (r_net, r_table, r_trim) = (it.next().unwrap(), it.next().unwrap(), it.next().unwrap());
    // Room on the right of the charts for the labels at the ends of the curves.
    let narrow = |r: Rect| Rect { w: r.w - 22.0, ..r };
    let (r_net, r_trim) = (narrow(r_net), narrow(r_trim));
    let _ = draw::chart(&mut art, r_net, "Net buoyancy against depth", "Depth (m)", "Net buoyancy (kg)", &curve("net_kg"), None, None);
    let _ = draw::chart(&mut art, r_trim, "Trim at rest against depth (+ bow down)", "Depth (m)", "Trim (°)", &curve("trim"), None, None);
    let cols = vec![
        ("Water".to_string(), rows.iter().map(|r| r["water"].as_str().unwrap_or("").to_string()).collect()),
        ("Depth m".to_string(), draw::col(rows, "depth", 1)),
        ("ρ kg/m³".to_string(), draw::col(rows, "density", 3)),
        ("Uptake kg".to_string(), draw::col(rows, "uptake", 4)),
        ("Net kg".to_string(), draw::col(rows, "net_kg", 3)),
        ("Net %".to_string(), draw::col(rows, "net_pct", 2)),
        ("Trim °".to_string(), draw::col(rows, "trim", 2)),
    ];
    draw::table(&mut art, r_table, &format!("Buoyancy budget (foam uptake to the rated depth {rated:.0} m)"), &cols);
    draw::publish(DEPTH_DRAWING, "Subshape: buoyancy against depth (UW-20 to UW-24)", art)
}

fn series(rows: &[Value], label: &str, key: &str) -> Series {
    Series { label: label.into(), kind: "visible", label_at: None,
             points: rows.iter().map(|x| [n(&x["speed"]), n(&x[key])]).filter(|p| p[1].is_finite()).collect() }
}

fn speed_range(rows: &[Value]) -> Option<(f64, f64)> {
    let top = rows.iter().map(|x| n(&x["speed"])).fold(f64::NEG_INFINITY, f64::max);
    if top > 0.0 { Some((0.0, top)) } else { None }
}

/// The drawing of `sub-drag` (UW-87): the drag of the hull, the fins and the total against speed,
/// and the table.
pub fn drag(r: &Value) -> Result<Value, PluginError> {
    let mut art = Art::default();
    let rows: Vec<Value> = r["rows"].as_array().cloned().unwrap_or_default();
    let p = draw::panels(2);
    let r_chart = Rect { w: p[0].w - 22.0, ..p[0] };
    let mut s = vec![series(&rows, "total", "total"), series(&rows, "hull", "hull")];
    if rows.iter().any(|x| n(&x["fins"]) > 0.0) {
        s.push(series(&rows, "fins", "fins"));
    }
    let _ = draw::chart(&mut art, r_chart, "Drag against speed", "Speed (m/s)", "Drag (N)", &s, speed_range(&rows), None);
    let cols = vec![
        ("m/s".to_string(), draw::col(&rows, "speed", 2)),
        ("Re".to_string(), rows.iter().map(|x| format!("{:.3e}", n(&x["re"]))).collect()),
        ("Hull N".to_string(), draw::col(&rows, "hull", 3)),
        ("Fins N".to_string(), draw::col(&rows, "fins", 3)),
        ("Total N".to_string(), draw::col(&rows, "total", 3)),
        ("PE W".to_string(), draw::col(&rows, "power", 2)),
        ("C_D Af".to_string(), draw::col(&rows, "cd_frontal", 4)),
    ];
    let m = &r["model"];
    let title = format!("Drag (L {} m, D {} m, S {} m², margin {} %)", fmt(n(&m["hull"]["length"]), 3),
                        fmt(n(&m["hull"]["diameter"]), 3), fmt(n(&m["hull"]["area"]), 4), fmt(n(&m["margin_pct"]), 1));
    draw::table(&mut art, p[1], &title, &cols);
    draw::publish(DRAG_DRAWING, "Subshape: drag (UW-30 to UW-34, UW-87)", art)
}

/// The drawing of `sub-performance` (UW-87): power and endurance against speed, and the table.
pub fn performance(r: &Value) -> Result<Value, PluginError> {
    let mut art = Art::default();
    let rows: Vec<Value> = r["rows"].as_array().cloned().unwrap_or_default();
    let p = draw::panels(3);
    let narrow = |r: Rect| Rect { w: r.w - 22.0, ..r };
    let (r_power, r_table, r_end) = (narrow(p[0]), p[1], narrow(p[2]));
    let xr = speed_range(&rows);
    let _ = draw::chart(&mut art, r_power, "Power against speed", "Speed (m/s)", "Power (W)",
                        &[series(&rows, "thrusters", "p_elec"), series(&rows, "battery", "p_draw")], xr, None);
    let _ = draw::chart(&mut art, r_end, "Endurance against speed", "Speed (m/s)", "Endurance (h)",
                        &[series(&rows, "", "endurance_h")], xr, None);
    let cols = vec![
        ("m/s".to_string(), draw::col(&rows, "speed", 2)),
        ("R N".to_string(), draw::col(&rows, "drag", 2)),
        ("P thr W".to_string(), draw::col(&rows, "p_elec", 1)),
        ("P bat W".to_string(), draw::col(&rows, "p_draw", 1)),
        ("h".to_string(), draw::col(&rows, "endurance_h", 2)),
        ("km".to_string(), draw::col(&rows, "range_km", 1)),
        ("Wh/km".to_string(), draw::col(&rows, "wh_per_km", 1)),
    ];
    let title = match r["best"].as_object() {
        Some(b) => format!("Speed and endurance (least energy per km at {} m/s, range {} km)",
                           fmt(n(&b["speed"]), 2), fmt(n(&b["range_km"]), 1)),
        None => "Speed and endurance".to_string(),
    };
    draw::table(&mut art, r_table, &title, &cols);
    draw::publish(PERF_DRAWING, "Subshape: speed and endurance (UW-40 to UW-45, UW-87)", art)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn rows_of_an_unstable_craft() {
        let s = json!({"centre_of_buoyancy": [0.5, 0.0, 0.1], "centre_of_gravity": [0.5, 0.0, 0.12], "density": 1025.0,
                       "volume": 0.03, "mass": 30.0, "buoyancy": 300.0, "net": 6.0, "net_kg": 0.6, "net_pct": 2.0,
                       "band": [0.0, 2.0], "stable": false, "advice": {"ballast_kg": 0.0, "ballast_at": null, "foam_volume": 0.0}});
        let rows = hydro_rows(&Water::seawater(), 0.0, &s);
        assert!(rows.iter().any(|r| r.1.starts_with("FAIL")));
        assert!(!rows.iter().any(|r| r.0 == "BG"));
    }
}

pub const ALLOC_DRAWING: &str = "Subshape thruster layout";

/// One view of the thrusters: the box of the craft, each thruster with an arrow along its axis
/// (forward thrust) and its number. `a`, `b`: the ship axes across and up the view (0 x, 1 y, 2 z).
fn thruster_view(art: &mut Art, r: Rect, title: &str, units: &[Value], lo: [f64; 3], hi: [f64; 3], a: usize, b: usize,
                 flip_b: bool) {
    let mut lo2 = [lo[a], lo[b]];
    let mut hi2 = [hi[a], hi[b]];
    for u in units {
        let p = &u["position"];
        lo2 = [lo2[0].min(n(&p[a])), lo2[1].min(n(&p[b]))];
        hi2 = [hi2[0].max(n(&p[a])), hi2[1].max(n(&p[b]))];
    }
    let span = (hi2[0] - lo2[0]).max(hi2[1] - lo2[1]).max(1e-6);
    let arrow = 0.18 * span;
    let pad = arrow * 1.2;
    let (w, h) = (hi2[0] - lo2[0] + 2.0 * pad, hi2[1] - lo2[1] + 2.0 * pad);
    let inner = Rect { x: r.x + 4.0, y: r.y + 4.0, w: r.w - 8.0, h: r.h - 14.0 };
    let k = (inner.w / w).min(inner.h / h);
    let x0 = inner.x + 0.5 * (inner.w - k * w);
    let y0 = inner.y + 0.5 * (inner.h - k * h);
    let map = |u: f64, v: f64| -> [f64; 2] {
        let vv = if flip_b { hi2[1] + lo2[1] - v } else { v };
        [x0 + k * (u - lo2[0] + pad), y0 + k * (vv - lo2[1] + pad)]
    };
    art.text([r.x + r.w / 2.0, r.y + r.h - 4.0], title, draw::CAP, "centre");
    let c = [map(lo[a], lo[b]), map(hi[a], lo[b]), map(hi[a], hi[b]), map(lo[a], hi[b]), map(lo[a], lo[b])];
    art.line(&c, "thin");
    for u in units {
        let p = &u["position"];
        let d = &u["axis"];
        let (pu, pv) = (n(&p[a]), n(&p[b]));
        let (du, dv) = (n(&d[a]), if flip_b { -n(&d[b]) } else { n(&d[b]) });
        let s0 = map(pu, pv);
        let m = (du * du + dv * dv).sqrt();
        let q = 1.2;
        art.line(&[[s0[0] - q, s0[1] - q], [s0[0] + q, s0[1] - q], [s0[0] + q, s0[1] + q], [s0[0] - q, s0[1] + q], [s0[0] - q, s0[1] - q]], "visible");
        if m > 0.05 {
            let e = map(pu + arrow * du, pv + arrow * dv);
            art.line(&[s0, e], "visible");
            let (ex, ey) = ((e[0] - s0[0]) / (k * arrow * m), (e[1] - s0[1]) / (k * arrow * m));
            let hl = 2.5;
            art.line(&[[e[0] - hl * ex + 0.5 * hl * ey, e[1] - hl * ey - 0.5 * hl * ex], e,
                       [e[0] - hl * ex - 0.5 * hl * ey, e[1] - hl * ey + 0.5 * hl * ex]], "visible");
        } else {
            art.line(&[[s0[0] - 2.0, s0[1] - 2.0], [s0[0] + 2.0, s0[1] + 2.0]], "visible");
            art.line(&[[s0[0] - 2.0, s0[1] + 2.0], [s0[0] + 2.0, s0[1] - 2.0]], "visible");
        }
    }
    // One label for the thrusters at the same place in the view ("2, 4").
    let mut labels: Vec<([f64; 2], String)> = vec![];
    for (i, u) in units.iter().enumerate() {
        let s0 = map(n(&u["position"][a]), n(&u["position"][b]));
        match labels.iter_mut().find(|(q, _)| (q[0] - s0[0]).abs() < 2.0 && (q[1] - s0[1]).abs() < 2.0) {
            Some((_, l)) => l.push_str(&format!(", {}", i + 1)),
            None => labels.push((s0, format!("{}", i + 1))),
        }
    }
    for (s0, l) in labels {
        art.text([s0[0] + 2.5, s0[1] - 4.0], &l, draw::CAP_SMALL, "left");
    }
}

/// The drawing of `thrust-allocation` (UW-88): plan and side views of the thrusters, the force
/// and moment in each direction, and the thrusters.
pub fn allocation(r: &Value) -> Result<Value, PluginError> {
    let mut art = Art::default();
    let units: Vec<Value> = r["units"].as_array().cloned().unwrap_or_default();
    let lo = [0, 1, 2].map(|i| n(&r["extents"]["lo"][i]));
    let hi = [0, 1, 2].map(|i| n(&r["extents"]["hi"][i]));
    let p = draw::panels(2);
    let half = p[0].h / 2.0;
    thruster_view(&mut art, Rect { y: p[0].y + half, h: half, ..p[0] }, "Plan (x forward to the right, port up)", &units, lo, hi, 0, 1, false);
    thruster_view(&mut art, Rect { h: half, ..p[0] }, "Side (x forward to the right, up)", &units, lo, hi, 0, 2, false);
    let lim = r["limits"].as_array().cloned().unwrap_or_default();
    let get = |d: &str, sg: i64| lim.iter().find(|x| x["dof"] == d && x["sign"] == sg).map(|x| n(&x["value"])).unwrap_or(f64::NAN);
    let names = ["X surge", "Y sway", "Z heave", "K roll", "M pitch", "N yaw"];
    let cols = vec![
        ("Direction".to_string(), names.iter().map(|s| s.to_string()).collect()),
        ("+".to_string(), crate::alloc::DOF.iter().map(|d| fmt(get(d, 1), 3)).collect()),
        ("−".to_string(), crate::alloc::DOF.iter().map(|d| fmt(get(d, -1), 3)).collect()),
        ("Unit".to_string(), vec!["N".into(), "N".into(), "N".into(), "N·m".into(), "N·m".into(), "N·m".into()]),
    ];
    let right = p[1];
    let t1 = Rect { h: right.h * 0.32, y: right.y + right.h * 0.68, ..right };
    let origin = r["origin"].as_str().unwrap_or("cg").to_uppercase();
    let mode = if r["dofs"] == 4 { "roll, pitch free" } else { "all pure" };
    draw::table_up_to(&mut art, t1, &format!("Pure force and moment (body frame, about {origin}; {mode})"), &cols, 3.0);
    let speeds: Vec<Value> = r["speeds"].as_array().cloned().unwrap_or_default();
    if !speeds.is_empty() {
        let t2 = Rect { h: right.h * 0.2, y: right.y + right.h * 0.46, ..right };
        let sp = |d: &str, sg: i64| speeds.iter().find(|x| x["direction"] == d && x["sign"] == sg).map(|x| fmt(n(&x["speed"]), 2)).unwrap_or("-".into());
        let cols = vec![
            ("Direction".to_string(), vec!["surge".into(), "sway".into(), "heave (down +)".into()]),
            ("+ m/s".to_string(), crate::alloc::DIRS.iter().map(|d| sp(d, 1)).collect()),
            ("− m/s".to_string(), crate::alloc::DIRS.iter().map(|d| sp(d, -1)).collect()),
        ];
        draw::table_up_to(&mut art, t2, "Speed in each direction", &cols, 3.0);
    }
    let t3 = Rect { h: right.h * 0.44, ..right };
    let rows: Vec<Value> = units.iter().enumerate().map(|(i, u)| json!({
        "i": i + 1, "name": u["name"], "x": n(&u["position"][0]), "y": n(&u["position"][1]), "z": n(&u["position"][2]),
        "axis": format!("{:.2}, {:.2}, {:.2}", n(&u["axis"][0]), n(&u["axis"][1]), n(&u["axis"][2])),
        "f": n(&u["forward"]), "r": n(&u["reverse"])})).collect();
    let cols = vec![
        ("#".to_string(), rows.iter().map(|x| x["i"].to_string()).collect()),
        ("Body".to_string(), rows.iter().map(|x| x["name"].as_str().unwrap_or("").chars().take(14).collect()).collect()),
        ("x m".to_string(), draw::col(&rows, "x", 3)),
        ("y m".to_string(), draw::col(&rows, "y", 3)),
        ("z m".to_string(), draw::col(&rows, "z", 3)),
        ("Axis (ship)".to_string(), rows.iter().map(|x| x["axis"].as_str().unwrap_or("").to_string()).collect()),
        ("Fwd N".to_string(), draw::col(&rows, "f", 1)),
        ("Rev N".to_string(), draw::col(&rows, "r", 1)),
    ];
    draw::table_up_to(&mut art, t3, "Thrusters (ship frame: x forward, y port, z up)", &cols, 3.0);
    draw::publish(ALLOC_DRAWING, "Subshape: thruster layout (UW-44, UW-88)", art)
}

pub const POLYGON_DRAWING: &str = "Subshape equilibrium polygon";
pub const DIVING_DRAWING: &str = "Subshape diving";

/// The drawing of `equilibrium-polygon` (UW-88): the polygon of the trim and compensating tanks
/// with each condition's point, and the table of the conditions.
pub fn polygon(r: &Value) -> Result<Value, PluginError> {
    let mut art = Art::default();
    let poly = &r["polygon"];
    let mut corners: Vec<[f64; 2]> = poly["corners"].as_array().into_iter().flatten().map(|c| [n(&c[0]), n(&c[1])]).collect();
    if let Some(first) = corners.first().copied() {
        corners.push(first);
    }
    let pts: Vec<Value> = poly["points"].as_array().cloned().unwrap_or_default();
    let mut series = vec![Series { label: "tanks".into(), points: corners, kind: "visible", label_at: Some(0.0) }];
    // A zero-length series keeps each point inside the chart's range.
    for p in &pts {
        series.push(Series { label: String::new(), points: vec![[n(&p["ballast"]), n(&p["moment"])]], kind: "thin", label_at: None });
    }
    let p = draw::panels(2);
    let r_chart = Rect { w: p[0].w - 22.0, ..p[0] };
    let map = draw::chart(&mut art, r_chart, &format!("Equilibrium polygon (moments about x = {} m)", fmt(n(&poly["x_ref"]), 3)),
                          "Ballast to add (kg)", "Moment (kg·m, + bow down)", &series, None, None);
    let marks: Vec<(String, f64, f64)> = pts.iter().map(|q| (q["name"].as_str().unwrap_or("").to_string(), n(&q["ballast"]), n(&q["moment"]))).collect();
    draw::callouts(&mut art, &map, &marks);
    let states: Vec<Value> = r["states"].as_array().cloned().unwrap_or_default();
    let cols = vec![
        ("Condition".to_string(), pts.iter().map(|q| q["name"].as_str().unwrap_or("").to_string()).collect()),
        ("Ballast kg".to_string(), draw::col(&pts, "ballast", 2)),
        ("Moment kg·m".to_string(), draw::col(&pts, "moment", 2)),
        ("Balanced".to_string(), pts.iter().map(|q| if q["inside"] == true { "yes".to_string() } else { "NO".to_string() }).collect()),
        ("Mass kg".to_string(), draw::col(&states, "mass", 2)),
        ("BG roll mm".to_string(), states.iter().map(|s| fmt(n(&s["gb_roll"]) * 1e3, 1)).collect()),
        ("BG pitch mm".to_string(), states.iter().map(|s| fmt(n(&s["gb_pitch"]) * 1e3, 1)).collect()),
    ];
    draw::table(&mut art, p[1], "Conditions (trim and compensating tanks empty; main tanks full)", &cols);
    draw::publish(POLYGON_DRAWING, "Subshape: equilibrium polygon (UW-71, UW-88)", art)
}

/// The drawing of `diving` (UW-72): GM (or BG under water) against the main tank fill.
pub fn diving(r: &Value) -> Result<Value, PluginError> {
    let mut art = Art::default();
    let rows: Vec<Value> = r["rows"].as_array().cloned().unwrap_or_default().into_iter().filter(|x| x["gm"].is_number()).collect();
    let p = draw::panels(2);
    let r_chart = Rect { w: p[0].w - 22.0, ..p[0] };
    let s = vec![
        Series { label: "GM with free surface".into(), kind: "visible", label_at: None,
                 points: rows.iter().map(|x| [n(&x["main_pct"]), n(&x["gm"])]).collect() },
        Series { label: "GM solid".into(), kind: "hidden", label_at: None,
                 points: rows.iter().map(|x| [n(&x["main_pct"]), n(&x["gm_solid"])]).collect() },
    ];
    let _ = draw::chart(&mut art, r_chart, &format!("Diving: GM against main tank fill ({})", r["name"].as_str().unwrap_or("")),
                        "Main ballast tanks (%)", "GM, or BG under water (m)", &s, Some((0.0, 100.0)), None);
    let cols = vec![
        ("Main %".to_string(), draw::col(&rows, "main_pct", 0)),
        ("Mass kg".to_string(), draw::col(&rows, "mass", 2)),
        ("GM m".to_string(), draw::col(&rows, "gm", 4)),
        ("GM solid m".to_string(), draw::col(&rows, "gm_solid", 4)),
        ("Draft m".to_string(), draw::col(&rows, "draft", 3)),
        ("Trim °".to_string(), draw::col(&rows, "trim_angle", 2)),
        ("Under".to_string(), rows.iter().map(|x| if x["submerged"] == true { "yes".to_string() } else { "".to_string() }).collect()),
    ];
    draw::table(&mut art, p[1], "Diving and surfacing (free surface of the tanks counted)", &cols);
    draw::publish(DIVING_DRAWING, "Subshape: diving (UW-72)", art)
}
