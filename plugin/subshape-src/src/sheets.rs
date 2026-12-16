//! The drawings of the analyses (S1c): "Subshape submerged state" and "Subshape buoyancy against
//! depth". Each is one A3 sheet with tables and charts from the marinekit drawing kit.

use serde_json::Value;

use crate::craft::plugin::types::PluginError;
use crate::water::Water;
use marinekit_host::draw::{self, Art, Rect, Series};

pub const HYDRO_DRAWING: &str = "Subshape submerged state";
pub const DEPTH_DRAWING: &str = "Subshape buoyancy against depth";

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
