//! The Subshape plugin for SolidCraft: naval architecture of submerged craft (AUVs, ROVs,
//! submarines). See the Subshape specification and README.md.
//!
//! The WIT bindings and the host layer come from marinekit (crate `marinekit-host`).
//!
//! Entries:
//! - `about`: a design note with the Subshape and marinekit versions;
//! - `myring-hull`, `fins`: the hull generator and the fins (UW-01 to UW-03);
//! - `sub-role`: the role and the Subshape properties of a component;
//! - `water`: the water case of the design (UW-21);
//! - `sub-hydro`: the submerged state (UW-10 to UW-15);
//! - `sub-depth`: net buoyancy, heel and trim against depth (UW-20 to UW-24);
//! - `battery`, `thruster`: the battery and the thrusters of the design, kept in storage (S2);
//! - `sub-drag`: drag against speed, sway and heave drag (UW-30 to UW-34);
//! - `sub-performance`: speed, power, endurance and range (UW-40 to UW-45);
//! - `thrust-allocation`: the thrust allocation matrix, the force in each direction and the speeds (UW-44, UW-88);
//! - `housing`: pressure housing checks, classical formulas (UW-80 to UW-84);
//! - `tether`: the tether drag and the current that the craft holds (UW-35);
//! - `dof-model`: the 6-DOF model in the Fossen form, as JSON and YAML files (UW-60 to UW-64);
//! - `weight-item`, `tank`, `condition`, `compartment`, `hatch`: the loading data (UW-70), kept in
//!   the design as the marinekit loading document;
//! - `equilibrium-polygon`, `diving`, `emergency`: ballast, diving and emergency (UW-71 to UW-76).
//!
//! `sub-hydro`, `sub-depth` and `sub-performance` also make a drawing each (`sheets`).
//!
//! The Python package (`subshape`) has the same methods; the tests compare the two.

pub use marinekit_host::{craft, exports};
pub use marinekit_host::{frame, host, invalid, note, units};

pub mod alloc;
pub mod ballast;
pub mod design;
pub mod cfd;
pub mod dof;
pub mod drag;
pub mod housing;
pub mod hull;
pub mod hydro;
pub mod panel;
pub mod perf;
pub mod report;
pub mod sheets;
pub mod water;
pub mod water_table;

use craft::plugin::types::PluginError;
use exports::craft::plugin::entry::Guest;
use serde_json::{Value, json};

use crate::host::{call, num};
use crate::water::Water;

/// The first words of the note of `about`.
pub const ABOUT: &str = "Subshape: about";
/// The first words of the notes of the analyses.
pub const HYDRO: &str = "Subshape: submerged state";
pub const DEPTH: &str = "Subshape: buoyancy against depth";
pub const DRAG: &str = "Subshape: drag";
pub const PERF: &str = "Subshape: speed and endurance";
pub const DOF: &str = "Subshape: 6-DOF model";
pub const CFD: &str = "Subshape: OpenFOAM";
pub const ALLOC: &str = "Subshape: thrust allocation";
pub const TETHER: &str = "Subshape: tether";
pub const HOUSING: &str = "Subshape: pressure housings";
pub const POLYGON: &str = "Subshape: equilibrium polygon";
pub const DIVING: &str = "Subshape: diving";
pub const EMERGENCY: &str = "Subshape: emergency";
pub const REPORT_NOTE: &str = "Subshape: report";
/// The folder grant of the manifest for the exported files.
pub const GRANT: &str = "exports";

struct Plugin;

impl Guest for Plugin {
    fn execute(entry: String, params: String) -> Result<String, PluginError> {
        let p: Value = serde_json::from_str(&params).map_err(|e| invalid("params", e))?;
        let result = match entry.as_str() {
            "about" => about(&p)?,
            "myring-hull" => myring_hull(&p)?,
            "fins" => fins(&p)?,
            "sub-role" => sub_role(&p)?,
            "water" => water_entry(&p)?,
            "sub-hydro" => sub_hydro(&p)?,
            "sub-depth" => sub_depth(&p)?,
            "battery" => battery_entry(&p)?,
            "thruster" => thruster_entry(&p)?,
            "sub-drag" => sub_drag(&p)?,
            "sub-performance" => sub_performance(&p)?,
            "dof-model" => dof_model(&p)?,
            "sub-cfd" => sub_cfd(&p)?,
            "thrust-allocation" => thrust_allocation(&p)?,
            "tether" => tether_entry(&p)?,
            "housing" => housing_entry(&p)?,
            "weight-item" => weight_item(&p)?,
            "tank" => tank_entry(&p)?,
            "condition" => condition_entry(&p)?,
            "compartment" => compartment_entry(&p)?,
            "hatch" => hatch_entry(&p)?,
            "equilibrium-polygon" => polygon_entry(&p)?,
            "diving" => diving_entry(&p)?,
            "emergency" => emergency_entry(&p)?,
            "sub-report" => report::make(&p)?,
            _ => return Err(invalid("entry", format!("no entry `{entry}`"))),
        };
        Ok(result.to_string())
    }
}

impl exports::craft::plugin::dialog_provider::Guest for Plugin {
    fn update_fields(_entry: String, _values: String) -> Result<String, PluginError> {
        Ok("{}".into())
    }
}

marinekit_host::export!(Plugin with_types_in marinekit_host);

fn f(p: &Value, key: &str, default: f64) -> Result<f64, PluginError> {
    match &p[key] {
        Value::Null => Ok(default),
        v => v.as_f64().filter(|x| x.is_finite()).ok_or_else(|| invalid(key, "give a number")),
    }
}

fn s<'a>(p: &'a Value, key: &str, default: &'a str) -> &'a str {
    p[key].as_str().filter(|t| !t.trim().is_empty()).unwrap_or(default)
}

/// The text of the `about` note.
pub fn about_text() -> String {
    format!("{ABOUT}\nSubshape {} (plugin for submerged craft)\nShared code: marinekit (host layer)\n\
             Entries: hull and fins, hydrostatics, depth, drag, endurance, 6-DOF model, thrusters, housings, ballast, diving, emergency.\n\
             See the README of loganrf/subshape.",
            env!("CARGO_PKG_VERSION"))
}

fn about(p: &Value) -> Result<Value, PluginError> {
    let text = about_text();
    if p["note"].as_bool().unwrap_or(true) {
        let notes = call("note.list", json!({}))?;
        let old = notes["notes"].as_array().into_iter().flatten()
            .find(|n| n["text"].as_str().is_some_and(|t| t.starts_with(ABOUT)))
            .map(|n| n["id"].clone());
        match old {
            Some(id) => call("note.update", json!({"note": id, "text": text, "hidden": false}))?,
            None => call("note.add", json!({"anchor": [0.0, 0.0, 0.0], "text": text}))?,
        };
    }
    Ok(json!({"version": env!("CARGO_PKG_VERSION"), "text": text}))
}

// -- hull and fins ----------------------------------------------------------------------------

fn myring_hull(p: &Value) -> Result<Value, PluginError> {
    let h = hull::Myring {
        a: f(p, "a", 191.0)?, b: f(p, "b", 654.0)?, c: f(p, "c", 541.0)?, d: f(p, "d", 191.0)?,
        n: f(p, "n", 2.0)?, theta: f(p, "theta", 25.0)?.to_radians(),
    };
    h.check().map_err(|e| invalid("theta", e))?;
    hull::make_hull(&h, s(p, "name", "Hull"), s(p, "component", "Hull"))
}

fn fins(p: &Value) -> Result<Value, PluginError> {
    let fs = hull::Fins {
        span: f(p, "span", 80.0)?, root_chord: f(p, "root_chord", 100.0)?, tip_chord: f(p, "tip_chord", 60.0)?,
        x: f(p, "x", 150.0)?, sweep: f(p, "sweep", 0.0)?, thickness: f(p, "thickness", 0.12)?,
        layout: s(p, "layout", "cruciform").to_lowercase(),
    };
    let hull = s(p, "hull", "Hull");
    // A Myring hull gives the radius at the fins; other hulls use their bounding box.
    let myring = if p["myring"].as_bool().unwrap_or(true) { hull::from_design()? } else { None };
    hull::make_fins(&fs, hull, myring, s(p, "name", "Fin"), s(p, "component", "Fins"))
}

// -- roles --------------------------------------------------------------------------------------

fn opt_text(p: &Value, key: &str) -> Option<String> {
    match &p[key] {
        Value::Null => None,
        Value::String(t) => Some(t.clone()),
        v => Some(v.to_string()),
    }
}

fn sub_role(p: &Value) -> Result<Value, PluginError> {
    let component = p["component"].as_str().filter(|c| !c.trim().is_empty()).ok_or_else(|| invalid("component", "name a component"))?;
    let role = p["role"].as_str().unwrap_or("");
    if let Some(cg) = opt_text(p, "cg_mm").filter(|c| !c.trim().is_empty()) {
        if cg.split(',').filter_map(|v| v.trim().parse::<f64>().ok()).count() != 3 {
            return Err(invalid("cg_mm", "give x,y,z in mm"));
        }
    }
    design::set_role(component, role, &[
        (design::FOAM_K_KEY, opt_text(p, "foam_bulk_modulus_mpa")),
        (design::FOAM_UPTAKE_KEY, opt_text(p, "foam_uptake_pct")),
        (design::HOUSING_KEY, opt_text(p, "housing_mm3_per_mpa")),
        (design::MASS_KEY, opt_text(p, "mass_kg")),
        (design::CG_KEY, opt_text(p, "cg_mm")),
        (design::CD_AREA_KEY, opt_text(p, "cd_area_m2")),
    ])
}

// -- water ------------------------------------------------------------------------------------

fn stored() -> Result<Value, PluginError> {
    let r = call("storage.get", json!({}))?;
    Ok(if r["document"].is_object() { r["document"].clone() } else { json!({}) })
}

/// The water case of the design (entry `water`), or seawater.
fn design_water() -> Result<Water, PluginError> {
    let doc = stored()?;
    if doc["water"].is_object() {
        Water::from_json(&doc["water"]).map_err(|e| invalid("water", e))
    } else {
        Ok(Water::seawater())
    }
}

/// `water` in an analysis: "design" (the entry Water), "fresh", "seawater".
fn pick_water(text: &str) -> Result<Water, PluginError> {
    match text {
        "design" | "" => design_water(),
        t => Water::preset(t).ok_or_else(|| invalid("water", format!("unknown water {t:?}"))),
    }
}

fn water_entry(p: &Value) -> Result<Value, PluginError> {
    let w = match s(p, "preset", "seawater") {
        "custom" => Water::new(s(p, "name", "water"), f(p, "salinity", water::SA_STANDARD)?, f(p, "temperature", 15.0)?)
            .map_err(|e| invalid("salinity", e))?,
        t => Water::preset(t).ok_or_else(|| invalid("preset", format!("unknown preset {t:?}")))?,
    };
    let mut doc = stored()?;
    doc["water"] = w.to_json();
    call("storage.set", json!({"document": doc}))?;
    let rows: Vec<Value> = [0.0, 100.0, 1000.0].iter().map(|&h| {
        let (pr, rho) = w.at_depth(h);
        json!({"depth": h, "pressure": pr, "density": rho})
    }).collect();
    Ok(json!({"water": w.to_json(), "rows": rows}))
}

// -- analyses ---------------------------------------------------------------------------------

fn band(p: &Value) -> Result<(f64, f64), PluginError> {
    let b = (f(p, "band_low", 0.0)?, f(p, "band_high", 2.0)?);
    if b.0 > b.1 {
        return Err(invalid("band_high", "the top of the band must not be below its bottom"));
    }
    Ok(b)
}

/// The hydrostatics note: one line per value, SI units.
pub fn hydro_text(w: &Water, depth: f64, s: &Value, axis_z: f64, warnings: &[String]) -> String {
    let n = |k: &str| s[k].as_f64().unwrap_or(f64::NAN);
    let v3 = |k: &str| -> String {
        let a: Vec<String> = (0..3).map(|i| format!("{:.4}", s[k][i].as_f64().unwrap_or(f64::NAN))).collect();
        a.join(", ")
    };
    let mut t = format!("{HYDRO}\nWater: {} (S {:.2} g/kg, T {:.1} °C), ρ {:.3} kg/m³ at {:.1} m\n",
                        w.name, w.salinity, w.temperature, n("density"), depth);
    t.push_str(&format!("Volume ∇: {:.3} L\nB (x, y, z): {} m\nMass: {:.3} kg\nG (x, y, z): {} m\n",
                        n("volume") * 1e3, v3("centre_of_buoyancy"), n("mass"), v3("centre_of_gravity")));
    t.push_str(&format!("Net buoyancy: {:+.2} N = {:+.3} kg = {:+.2} % (band {} to {} %)\n",
                        n("net"), n("net_kg"), n("net_pct"), s["band"][0], s["band"][1]));
    if s["stable"].as_bool() == Some(true) {
        t.push_str(&format!("BG: {:.1} mm (G below B)\nAt rest: heel {:+.2}°, trim {:+.2}° (+ = starboard down, bow down)\n\
                             Righting moment: {:.3} N·m at 90°\n",
                            n("bg") * 1e3, n("heel"), n("trim"), n("righting")));
    } else {
        t.push_str("FAIL: G is not below B. The craft turns over under water.\n");
    }
    let a = &s["advice"];
    if let Some(at) = a["ballast_at"].as_array() {
        t.push_str(&format!("Advice: {} {:.3} kg at x {:.3} m, y {:.3} m for {:.1} % and no heel or trim\n",
                            if a["ballast_kg"].as_f64().unwrap_or(0.0) >= 0.0 { "add" } else { "remove" },
                            a["ballast_kg"].as_f64().unwrap_or(0.0).abs(), at[0].as_f64().unwrap_or(f64::NAN),
                            at[1].as_f64().unwrap_or(f64::NAN), a["target_pct"].as_f64().unwrap_or(0.0)));
    }
    if a["foam_volume"].as_f64().unwrap_or(0.0) > 0.0 {
        t.push_str(&format!("Or add {:.3} L of foam ({} kg/m³)\n", a["foam_volume"].as_f64().unwrap_or(0.0) * 1e3, a["foam_density"]));
    }
    t.push_str(&format!("Hull axis height (middle of the buoyant bodies): {:.4} m\n", axis_z));
    for wn in warnings.iter().take(6) {
        t.push_str(&format!("Warning: {wn}\n"));
    }
    if warnings.len() > 6 {
        t.push_str(&format!("({} more warnings in the result)\n", warnings.len() - 6));
    }
    t
}

fn sub_hydro(p: &Value) -> Result<Value, PluginError> {
    let w = pick_water(s(p, "water", "design"))?;
    let depth = f(p, "depth", 0.0)?;
    if !(0.0..=water::MAX_DEPTH).contains(&depth) {
        return Err(invalid("depth", format!("the depth must be from 0 to {} m", water::MAX_DEPTH)));
    }
    let d = design::read(None)?;
    let (_, rho) = w.at_depth(depth);
    let sm = hydro::submerged(&d.volumes, &d.masses, rho, band(p)?, f(p, "foam_density", 400.0)?)
        .map_err(|e| invalid("design", e))?;
    let mut out = sm.to_json();
    let mut warnings = d.warnings.clone();
    warnings.extend(sm.warnings.iter().cloned());
    out["warnings"] = json!(warnings);
    out["water"] = w.to_json();
    out["depth"] = json!(depth);
    out["axis_z"] = json!(d.axis_z());
    out["design"] = d.to_json();
    if p["note"].as_bool().unwrap_or(true) {
        note::show(HYDRO, &hydro_text(&w, depth, &out, d.axis_z(), &warnings), d.model_lo, d.model_hi)?;
    }
    if p["draw"].as_bool().unwrap_or(true) {
        out["drawing"] = sheets::hydro(&w, depth, &out, &out["design"])?;
    }
    Ok(out)
}

/// `a:b:step` (inclusive) or `a,b,c`.
pub fn range(text: &str) -> Result<Vec<f64>, String> {
    let bad = || format!("{text:?}: give a:b:step or a,b,c");
    let out: Vec<f64> = if text.contains(':') {
        let v: Vec<f64> = text.split(':').map(|x| x.trim().parse::<f64>()).collect::<Result<_, _>>().map_err(|_| bad())?;
        if v.len() != 3 || v[2] <= 0.0 || v[1] < v[0] {
            return Err(bad());
        }
        let n = ((v[1] - v[0]) / v[2]).round() as usize;
        if n > 500 {
            return Err(format!("{text:?}: more than 500 depths"));
        }
        (0..=n).map(|i| ((v[0] + i as f64 * v[2]) * 1e9).round() / 1e9).collect()
    } else {
        text.split(',').filter(|x| !x.trim().is_empty()).map(|x| x.trim().parse::<f64>()).collect::<Result<_, _>>().map_err(|_| bad())?
    };
    if out.is_empty() {
        return Err(bad());
    }
    Ok(out)
}

pub fn depth_text(rows: &[Value], rated: f64, warnings: &[String]) -> String {
    let mut t = format!("{DEPTH}\nFoam uptake to its value at the rated depth {rated:.0} m\n\
                         Water | depth m | ρ kg/m³ | ∇ L | uptake kg | net kg | net % | trim °\n");
    for r in rows {
        let n = |k: &str| r[k].as_f64().unwrap_or(f64::NAN);
        t.push_str(&format!("{} | {:.1} | {:.3} | {:.3} | {:.4} | {:+.3} | {:+.2} | {:+.2}\n",
                            r["water"].as_str().unwrap_or(""), n("depth"), n("density"), n("volume") * 1e3,
                            n("uptake"), n("net_kg"), n("net_pct"), n("trim")));
    }
    for wn in warnings.iter().take(4) {
        t.push_str(&format!("Warning: {wn}\n"));
    }
    t
}

fn sub_depth(p: &Value) -> Result<Value, PluginError> {
    let depths = range(s(p, "depths", "0:100:10")).map_err(|e| invalid("depths", e))?;
    if depths.iter().any(|h| !(0.0..=water::MAX_DEPTH).contains(h)) {
        return Err(invalid("depths", format!("each depth must be from 0 to {} m", water::MAX_DEPTH)));
    }
    let deepest = depths.iter().cloned().fold(0.0, f64::max);
    let rated = match &p["rated_depth"] { Value::Null => deepest, v => v.as_f64().unwrap_or(deepest) };
    if !(0.0..=water::MAX_DEPTH).contains(&rated) {
        return Err(invalid("rated_depth", format!("the rated depth must be from 0 to {} m", water::MAX_DEPTH)));
    }
    let waters = match s(p, "water", "both") {
        "both" => vec![Water::fresh(), Water::seawater()],
        t => vec![pick_water(t)?],
    };
    let d = design::read(None)?;
    let mut rows = vec![];
    for w in &waters {
        rows.extend(hydro::depth_budget(&d.volumes, &d.masses, w, &depths, rated).map_err(|e| invalid("design", e))?);
    }
    if p["note"].as_bool().unwrap_or(true) {
        note::show(DEPTH, &depth_text(&rows, rated, &d.warnings), d.model_lo, d.model_hi)?;
    }
    let drawing = if p["draw"].as_bool().unwrap_or(true) { sheets::depth(&rows, rated)? } else { Value::Null };
    Ok(json!({"rows": rows, "rated_depth": rated, "warnings": d.warnings, "drawing": drawing}))
}

// -- S2: battery, thrusters, drag, performance ---------------------------------------------------

fn opt_num(p: &Value, key: &str) -> Result<Option<f64>, PluginError> {
    match &p[key] {
        Value::Null => Ok(None),
        Value::String(t) if t.trim().is_empty() => Ok(None),
        Value::String(t) => t.trim().parse::<f64>().map(Some).map_err(|_| invalid(key, "give a number")),
        v => v.as_f64().filter(|x| x.is_finite()).map(Some).ok_or_else(|| invalid(key, "give a number")),
    }
}

fn store(key: &str, value: Value) -> Result<(), PluginError> {
    let mut doc = stored()?;
    doc[key] = value;
    call("storage.set", json!({"document": doc}))?;
    Ok(())
}

fn battery_entry(p: &Value) -> Result<Value, PluginError> {
    let mut s = json!({"chemistry": s(p, "chemistry", "nmc")});
    for k in ["energy", "voltage", "dod", "soh", "temp_factor", "eta_bus", "c_rate", "peukert", "rated_hours", "reserve"] {
        let key = if k == "energy" { "energy_kwh" } else { k };
        if let Some(v) = opt_num(p, key)? {
            s[k] = json!(v);
        }
    }
    if s["energy"].is_null() {
        return Err(invalid("energy_kwh", "give the battery energy (kWh)"));
    }
    let b = perf::battery(&s).map_err(|e| invalid("battery", e))?;
    store("battery", s)?;
    Ok(json!({"battery": b.to_json()}))
}

fn thruster_entry(p: &Value) -> Result<Value, PluginError> {
    let src = s(p, "source", "t200-16");
    let mut st = json!({"source": src, "count": f(p, "count", 1.0)?.round()});
    if let Some(v) = opt_num(p, "v_max")? {
        st["v_max"] = json!(v);
    }
    if src == "csv" {
        let text = s(p, "csv", "");
        if text.trim().is_empty() {
            return Err(invalid("csv", "paste the thruster table (CSV with a header row)"));
        }
        // A one-line field: rows may be separated by `;`.
        let text = if text.contains('\n') { text.to_string() } else { text.replace(';', "\n") };
        st["csv"] = json!(text);
        if let Some(v) = opt_num(p, "voltage")? {
            st["voltage"] = json!(v);
        }
    }
    let th = perf::thruster(&st).map_err(|e| invalid("thruster", e))?;
    store("thruster", st)?;
    Ok(json!({"thruster": th.to_json(), "max_power": th.max_power(), "max_thrust": th.max_thrust()}))
}

/// The drag model of the design, with the margin and the cross-flow coefficients of the entry, or
/// those that `sub-drag` kept.
fn drag_model(p: &Value, d: &design::Design) -> Result<drag::DragModel, PluginError> {
    let kept = stored()?["drag"].clone();
    let pick = |k: &str, default: f64| -> Result<f64, PluginError> {
        Ok(opt_num(p, k)?.or(kept[k].as_f64()).unwrap_or(default))
    };
    let mut m = drag::DragModel::from_bodies(&d.bodies, pick("margin_pct", 0.0)?, pick("cdc_hull", drag::CDC_HULL)?,
                                             pick("cdc_fin", drag::CDC_FIN)?)
        .map_err(|e| invalid("design", e))?;
    m.cfd_form_factor = cfd_kept(p)?["form_factor"].as_f64().filter(|x| *x > 0.0);
    Ok(m)
}

/// The CFD derivatives that `sub-cfd` kept (UW-52), or null when the entry sets use_cfd off.
fn cfd_kept(p: &Value) -> Result<Value, PluginError> {
    if !p["use_cfd"].as_bool().unwrap_or(true) {
        return Ok(Value::Null);
    }
    Ok(stored()?["cfd"]["derivatives"].clone())
}

fn speeds(p: &Value) -> Result<Vec<f64>, PluginError> {
    let v = range(s(p, "speeds", "0.25:3:0.25")).map_err(|e| invalid("speeds", e))?;
    if v.iter().any(|x| !(*x > 0.0 && *x <= 20.0)) {
        return Err(invalid("speeds", "each speed must be above 0 and not above 20 m/s"));
    }
    Ok(v)
}

fn depth_of(p: &Value) -> Result<f64, PluginError> {
    let depth = f(p, "depth", 0.0)?;
    if !(0.0..=water::MAX_DEPTH).contains(&depth) {
        return Err(invalid("depth", format!("the depth must be from 0 to {} m", water::MAX_DEPTH)));
    }
    Ok(depth)
}

pub fn drag_text(m: &drag::DragModel, rows: &[Value], cross: &[Value], warnings: &[String]) -> String {
    let h = &m.hull;
    let mut t = format!("{DRAG}\nHull: L {:.3} m, D {:.3} m, S {:.4} m² (form factor {:.3})\nFins: {}, appendages C_D·A {:.4} m², margin {:.1} %\n\
                         Speed m/s | R N | hull N | fins N | PE W | C_D (frontal)\n",
                        h.length, h.diameter, h.area, drag::hull_form_factor(h.diameter / h.length), m.fins.len(),
                        m.appendages.iter().map(|a| a.1).sum::<f64>(), m.margin_pct);
    let n = |r: &Value, k: &str| r[k].as_f64().unwrap_or(f64::NAN);
    for r in rows {
        t.push_str(&format!("{:.2} | {:.3} | {:.3} | {:.3} | {:.2} | {:.4}\n", n(r, "speed"), n(r, "total"), n(r, "hull"),
                            n(r, "fins"), n(r, "power"), n(r, "cd_frontal")));
    }
    for c in cross {
        t.push_str(&format!("Cross-flow at {:.2} m/s: sway {:.2} N, heave {:.2} N\n", n(c, "speed"), n(c, "sway"), n(c, "heave")));
    }
    for wn in warnings.iter().take(4) {
        t.push_str(&format!("Warning: {wn}\n"));
    }
    t
}

fn sub_drag(p: &Value) -> Result<Value, PluginError> {
    let w = pick_water(s(p, "water", "design"))?;
    let depth = depth_of(p)?;
    let sp = speeds(p)?;
    let cs = range(s(p, "cross_speeds", "0.25:1:0.25")).map_err(|e| invalid("cross_speeds", e))?;
    let d = design::read(None)?;
    let m = drag_model(p, &d)?;
    let (rho, nu) = drag::nu(&w, depth);
    let rows = sp.iter().map(|&v| m.at(v, rho, nu)).collect::<Result<Vec<Value>, String>>().map_err(|e| invalid("speeds", e))?;
    let cross: Vec<Value> = cs.iter().map(|&v| m.cross_flow(v, rho)).collect();
    store("drag", json!({"margin_pct": m.margin_pct, "cdc_hull": m.cdc_hull, "cdc_fin": m.cdc_fin}))?;
    let mut warnings = d.warnings.clone();
    warnings.extend(m.warnings.iter().cloned());
    if p["note"].as_bool().unwrap_or(true) {
        note::show(DRAG, &drag_text(&m, &rows, &cross, &warnings), d.model_lo, d.model_hi)?;
    }
    let mut out = json!({"water": w.to_json(), "depth": depth, "density": rho, "nu": nu, "model": m.to_json(), "rows": rows,
                         "cross_flow": cross, "warnings": warnings});
    if p["draw"].as_bool().unwrap_or(true) {
        out["drawing"] = sheets::drag(&out)?;
    }
    Ok(out)
}

pub fn perf_text(r: &Value, warnings: &[String]) -> String {
    let n = |v: &Value| v.as_f64().unwrap_or(f64::NAN);
    let g = |v: &Value, dp: usize| match v.as_f64() { Some(x) if x.is_finite() => format!("{x:.dp$}"), _ => "-".to_string() };
    let th = &r["thruster"];
    let b = &r["battery"];
    let mut t = format!("{PERF}\nThrusters: {} × ({:.0} W, {:.1} N at bollard), w {:.2}, t {:.2}\n", th["count"],
                        n(&th["max_power"]), n(&th["max_thrust"]), n(&r["w"]), n(&r["t"]));
    if b.is_object() {
        t.push_str(&format!("Battery: {:.3} kWh, {:.1} V, usable {:.3} kWh; hotel load {:.1} W\n", n(&b["energy"]),
                            n(&b["voltage"]), n(&b["usable_energy"]), n(&r["hotel_w"])));
    } else {
        t.push_str("Battery: none (entry Battery); no endurance or range\n");
    }
    t.push_str("Speed m/s | R N | P thrusters W | P battery W | endurance h | range km\n");
    for row in r["rows"].as_array().into_iter().flatten() {
        if row["power"].is_null() {
            t.push_str(&format!("{:.2} | {:.3} | the thrusters cannot give the thrust\n", n(&row["speed"]), n(&row["drag"])));
        } else {
            t.push_str(&format!("{:.2} | {:.3} | {} | {} | {} | {}\n", n(&row["speed"]), n(&row["drag"]), g(&row["p_elec"], 1),
                                g(&row["p_draw"], 1), g(&row["endurance_h"], 2), g(&row["range_km"], 1)));
        }
    }
    for lv in r["levels"].as_array().into_iter().flatten() {
        t.push_str(&format!("At {:.0} % power: {:.2} m/s, {} h, {} km\n", n(&lv["pct"]), n(&lv["speed"]),
                            g(&lv["endurance_h"], 2), g(&lv["range_km"], 1)));
    }
    if r["best"].is_object() {
        t.push_str(&format!("Least energy per km: {:.2} m/s, {:.1} Wh/km, range {:.1} km\n", n(&r["best"]["speed"]),
                            n(&r["best"]["wh_per_km"]), n(&r["best"]["range_km"])));
    }
    for wn in warnings.iter().take(4) {
        t.push_str(&format!("Warning: {wn}\n"));
    }
    t
}

fn sub_performance(p: &Value) -> Result<Value, PluginError> {
    let w = pick_water(s(p, "water", "design"))?;
    let depth = depth_of(p)?;
    let sp = speeds(p)?;
    let doc = stored()?;
    let default_thruster = json!({"source": "t200-16"});
    let th = perf::thruster(if doc["thruster"].is_object() { &doc["thruster"] } else { &default_thruster })
        .map_err(|e| invalid("thruster", e))?;
    let b = if doc["battery"].is_object() { Some(perf::battery(&doc["battery"]).map_err(|e| invalid("battery", e))?) } else { None };
    let d = design::read(None)?;
    let m = drag_model(p, &d)?;
    let (rho, nu) = drag::nu(&w, depth);
    let inputs = perf::Inputs { model: &m, thruster: &th, battery: b.as_ref(), rho, nu, hotel_w: f(p, "hotel_w", 0.0)?,
                                w: f(p, "wake", 0.0)?, t: f(p, "thrust_deduction", 0.0)? };
    let mut out = perf::performance(&inputs, &sp).map_err(|e| invalid("performance", e))?;
    let mut warnings = d.warnings.clone();
    warnings.extend(m.warnings.iter().cloned());
    if b.is_none() {
        warnings.push("no battery set (entry Battery): no endurance or range".into());
    }
    if !doc["thruster"].is_object() {
        warnings.push("no thruster set (entry Thruster): one T200 at 16 V is used".into());
    }
    out["water"] = w.to_json();
    out["depth"] = json!(depth);
    out["model"] = m.to_json();
    out["warnings"] = json!(warnings);
    if p["note"].as_bool().unwrap_or(true) {
        note::show(PERF, &perf_text(&out, &warnings), d.model_lo, d.model_hi)?;
    }
    if p["draw"].as_bool().unwrap_or(true) {
        out["drawing"] = sheets::performance(&out)?;
    }
    Ok(out)
}

// -- S3: 6-DOF model ------------------------------------------------------------------------------

type M3 = [[f64; 3]; 3];

fn m3(v: &Value) -> Option<M3> {
    let r = |i: usize| -> Option<[f64; 3]> {
        let row = v.get(i)?;
        Some([row.get(0)?.as_f64()?, row.get(1)?.as_f64()?, row.get(2)?.as_f64()?])
    };
    Some([r(0)?, r(1)?, r(2)?])
}

/// The rigid body of the design: material bodies with their exact inertia, the rest as points.
fn rigid_body(d: &design::Design) -> Result<(dof::RigidBody, usize), PluginError> {
    let r = call("component.properties", json!({"component": 0, "descendants": true}))?;
    let mut tensors = std::collections::BTreeMap::new();
    for b in r["bodies"].as_array().into_iter().flatten() {
        if let (Some(name), Some(t)) = (b["name"].as_str(), m3(&b["inertia_g_mm2"])) {
            tensors.entry(name.to_string()).or_insert((b["mass_g"].as_f64().unwrap_or(0.0), t));
        }
    }
    let mut parts = vec![];
    let mut points = 0;
    for m in &d.masses {
        let own = match tensors.get(&m.name).filter(|_| m.source.starts_with("material")) {
            Some((mass_g, t)) => {
                let s = d.frame.tensor_to_ship(*t);
                let k = 1e-9 * if *mass_g > 0.0 { m.mass / (mass_g * 1e-3) } else { 1.0 };
                Some(s.map(|row| row.map(|v| v * k)))
            }
            None => {
                points += 1;
                None
            }
        };
        parts.push((m.mass, m.centre, own));
    }
    Ok((dof::combine(&parts).map_err(|e| invalid("design", e))?, points))
}

fn dof_model(p: &Value) -> Result<Value, PluginError> {
    let w = pick_water(s(p, "water", "design"))?;
    let depth = depth_of(p)?;
    let speed = f(p, "speed", 1.5)?;
    if !(speed > 0.0 && speed <= 20.0) {
        return Err(invalid("speed", "the reference speed must be above 0 and not above 20 m/s"));
    }
    let panels = f(p, "panels", 1000.0)?.round();
    if !(200.0..=2000.0).contains(&panels) {
        return Err(invalid("panels", "give 200 to 2000 panels"));
    }
    let origin = s(p, "origin", "cb");
    let d = design::read(None)?;
    let m = drag_model(p, &d)?;
    let (rho, nu) = drag::nu(&w, depth);
    let sm = hydro::submerged(&d.volumes, &d.masses, rho, (0.0, 2.0), 400.0).map_err(|e| invalid("design", e))?;
    let (rb, points) = rigid_body(&d)?;
    let tol = (m.hull.diameter * 1e3 / 100.0).max(0.05);
    let mut hull = vec![];
    for name in &m.hull.names {
        let mesh = marinekit_host::mesh::read(name, tol)?;
        let v: Vec<[f64; 3]> = mesh.p.iter().map(|q| d.frame.to_ship(*q).map(|x| x * 1e-3)).collect();
        hull.extend(mesh.t.iter().map(|t| [v[t[0] as usize], v[t[1] as usize], v[t[2] as usize]]));
    }
    let cfd = cfd_kept(p)?;
    let inputs = dof::Inputs { hull, drag: &m, rb: &rb, volume: sm.volume, cb: sm.b, rho, nu, speed, origin,
                               panels: panels as usize, axis_z: d.axis_z(), cfd: &cfd };
    let mut out = dof::model(&inputs).map_err(|e| invalid("design", e))?;
    let mut notes: Vec<Value> = d.warnings.iter().chain(m.warnings.iter()).map(|x| json!(x)).collect();
    if points > 0 {
        notes.push(json!(format!("{points} masses (mass items, or bodies with no inertia) are point masses in M_RB")));
    }
    notes.extend(out["notes"].as_array().cloned().unwrap_or_default());
    out["notes"] = json!(notes);
    let stem = s(p, "name", "subshape-dof").trim().to_string();
    if stem.is_empty() || stem.len() > 64 || !stem.chars().all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_') {
        return Err(invalid("name", "use at most 64 letters, digits, - and _ for the file name"));
    }
    let mut files = vec![];
    if p["write_files"].as_bool().unwrap_or(true) {
        let js = serde_json::to_string_pretty(&out).map_err(|e| invalid("dof", e))?;
        craft::plugin::files::write_file(GRANT, &format!("{stem}.json"), js.as_bytes())?;
        craft::plugin::files::write_file(GRANT, &format!("{stem}.yaml"), (dof::to_yaml(&out, 0) + "\n").as_bytes())?;
        files = vec![format!("{stem}.json"), format!("{stem}.yaml")];
    }
    store("dof", json!({"speed": speed, "origin": origin, "panels": panels}))?;
    if p["note"].as_bool().unwrap_or(true) {
        let c = &out["coefficients"];
        let g = |k: &str| c[k].as_f64().unwrap_or(f64::NAN);
        let mut t = format!("{DOF}\nBody frame (x fwd, y stbd, z down), origin {origin}; {} hull panels\n\
                             Mass {:.3} kg, W {:.2} N, B {:.2} N\n\
                             Added mass: X_udot {:.3} kg, Y_vdot {:.3} kg, Z_wdot {:.3} kg, M_qdot {:.4} kg·m², N_rdot {:.4} kg·m²\n\
                             Quadratic damping: X_uu {:.3}, Y_vv {:.2}, Z_ww {:.2} kg/m; M_qq {:.3}, N_rr {:.3} kg·m²\n\
                             Lift: Y_uv {:.2}, Z_uw {:.2} kg/m; Y_uudr {:.2}, Z_uuds {:.2} kg/m\n",
                            out["hull"]["panels"], rb.mass, g_num(&out["W"]), g_num(&out["B"]), g("X_udot"), g("Y_vdot"),
                            g("Z_wdot"), g("M_qdot"), g("N_rdot"), g("X_uu"), g("Y_vv"), g("Z_ww"), g("M_qq"), g("N_rr"),
                            g("Y_uv"), g("Z_uw"), g("Y_uudr"), g("Z_uuds"));
        if !files.is_empty() {
            t.push_str(&format!("Files (folder exports): {}\n", files.join(", ")));
        }
        for wn in notes.iter().take(4) {
            t.push_str(&format!("Note: {}\n", wn.as_str().unwrap_or("")));
        }
        note::show(DOF, &t, d.model_lo, d.model_hi)?;
    }
    out["files"] = json!(files);
    Ok(out)
}

// -- S3a: OpenFOAM case and import --------------------------------------------------------------

fn case_name(p: &Value) -> Result<String, PluginError> {
    let stem = s(p, "name", "subshape-openfoam").trim().to_string();
    if stem.is_empty() || stem.len() > 64 || !stem.chars().all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_') {
        return Err(invalid("name", "use at most 64 letters, digits, - and _ for the folder name"));
    }
    Ok(stem)
}

/// "α,β; α,β" (degrees) as pairs.
fn angle_pairs(text: &str) -> Result<Vec<[f64; 2]>, PluginError> {
    let mut out = vec![];
    for part in text.split([';', '\n']).map(str::trim).filter(|x| !x.is_empty()) {
        let v: Vec<f64> = part.split([',', ' ']).filter(|x| !x.is_empty()).map(str::parse).collect::<Result<_, _>>()
            .map_err(|_| invalid("angles", format!("{part:?}: give alpha,beta in degrees")))?;
        let [a, b] = v[..] else { return Err(invalid("angles", format!("{part:?}: give alpha,beta in degrees"))) };
        out.push([a, b]);
    }
    Ok(out)
}

/// `sub-cfd`: step `case` writes the one-phase OpenFOAM case (UW-50, UW-51) to the export folder;
/// step `import` reads its forces, keeps the form factor and lift derivatives for sub-drag,
/// sub-performance and dof-model (UW-52), and gives the mesh study (UW-53). As `subshape cfd-case`
/// and `subshape cfd-import`.
fn sub_cfd(p: &Value) -> Result<Value, PluginError> {
    let name = case_name(p)?;
    if s(p, "step", "case") == "import" {
        let read = |rel: &str| craft::plugin::files::read_file(GRANT, &format!("{name}/{rel}")).map_err(|e| format!("{rel}: {e:?}"));
        let out = cfd::read_results(&read).map_err(|e| invalid("name", format!(
            "case {name}: {e}. Write the case with step case first, then run it")))?;
        let mut out = json!({"case": name, "setup": out["setup"], "runs": out["runs"], "derivatives": out["derivatives"],
                             "mesh_study": out["mesh_study"], "notes": out["notes"]});
        store("cfd", json!({"case": name, "derivatives": out["derivatives"]}))?;
        out["kept"] = json!(true);
        if p["note"].as_bool().unwrap_or(true) {
            let d = design::read(None).ok();
            let (lo, hi) = d.as_ref().map(|d| (d.model_lo, d.model_hi)).unwrap_or(([0.0; 3], [0.0; 3]));
            note::show(CFD, &cfd_text(&out), lo, hi)?;
        }
        return Ok(out);
    }
    let w = pick_water(s(p, "water", "design"))?;
    let depth = depth_of(p)?;
    let sp = range(s(p, "speeds", "1.5")).map_err(|e| invalid("speeds", e))?;
    let d = design::read(None)?;
    let mut q = p.clone();
    q["use_cfd"] = json!(false);
    let m = drag_model(&q, &d)?;
    let (rho, nu) = drag::nu(&w, depth);
    // B: the centre of the buoyant volume (the case needs no masses).
    let volume: f64 = d.volumes.iter().map(|v| v.volume).sum();
    if !(volume > 0.0) {
        return Err(invalid("design", "the design has no buoyant volume: give bodies a role (solid, envelope, foam ...)"));
    }
    let b = [0, 1, 2].map(|k| d.volumes.iter().map(|v| v.volume * v.centre[k]).sum::<f64>() / volume);
    let names: Vec<String> = m.hull.names.iter().cloned().chain(m.fins.iter().map(|f| f.name.clone())).collect();
    let mut mesh = marinekit_host::mesh::Mesh { p: vec![], t: vec![] };
    for name in &names {
        let b = d.bodies.iter().find(|b| b["name"] == name.as_str());
        let ext = |k: usize| b.map(|b| num(&b["hi"][k]) - num(&b["lo"][k])).unwrap_or(m.hull.diameter) * 1e3;
        let one = marinekit_host::mesh::read(name, (ext(1).min(ext(2)) / 100.0).max(0.05))?;
        mesh.add(&one);
    }
    // Case frame: the ship frame (m) with its origin at B.
    let case = marinekit_host::mesh::Mesh {
        p: mesh.p.iter().map(|q| { let v = d.frame.to_ship(*q); [0, 1, 2].map(|k| v[k] * 1e-3 - b[k]) }).collect(),
        t: mesh.t.clone(),
    };
    let (lo, hi) = case.bounds();
    let opt = |k: &str| -> Result<Option<f64>, PluginError> { Ok(opt_num(p, k)?.filter(|v| *v > 0.0)) };
    let setup = cfd::Setup {
        name: name.clone(), l: m.hull.length, d: m.hull.diameter, s: case.area(), x_nose: hi[0], x_tail: lo[0], rho, nu,
        speeds: sp, angles: angle_pairs(s(p, "angles", ""))?, design_speed: opt("design_speed")?,
        cells: f(p, "cells", 12.0)?, surface_level: [4, 5], layers: 3, iterations: f(p, "iterations", 1500.0)?.round() as u32,
        processors: f(p, "processors", 1.0)?.round() as u32, mesh_study: p["mesh_study"].as_bool().unwrap_or(false),
        water: w.name.clone(), volume, bodies: names.clone(),
    };
    setup.check().map_err(|(k, e)| invalid(k, e))?;
    let files = cfd::case_files(&setup, &case.stl("hull"));
    let write_files = p["write_files"].as_bool().unwrap_or(true);
    let mut paths = vec![];
    for (path, data) in &files {
        let path = format!("{name}/{path}");
        if write_files {
            craft::plugin::files::write_file(GRANT, &path, data)?;
        }
        paths.push(path);
    }
    let plan = cfd::plan(&setup);
    let mut warnings: Vec<String> = d.warnings.iter().chain(m.warnings.iter()).cloned().collect();
    if mesh.open_edges() > 0 {
        warnings.push(format!("the STL has {} open edges: check the hull and fin bodies", mesh.open_edges()));
    }
    let out = json!({"case": name, "files": paths, "written": write_files, "setup": setup.to_json(), "meshes": plan.meshes,
                     "runs": plan.runs, "triangles": case.t.len(), "warnings": warnings});
    if p["note"].as_bool().unwrap_or(true) {
        let mut t = format!("{CFD}\nCase folder {name} in the export folder{}.\n", if write_files { "" } else { " (not written)" });
        t.push_str(&format!("Hull and fins: L {:.3} m, D {:.3} m, S {:.4} m², {} triangles. Origin at B.\n", setup.l, setup.d,
                            setup.s, case.t.len()));
        for r in &plan.runs {
            t.push_str(&format!("{}: {} m/s, alpha {}°, beta {}°, Re {:.3e}\n", r["dir"].as_str().unwrap_or(""), cfd::g(num(&r["speed"])),
                                cfd::g(num(&r["alpha"])), cfd::g(num(&r["beta"])), num(&r["Re"])));
        }
        t.push_str("Run ./Allrun in the case folder with openfoam.org 13, then this entry with step import.\n");
        for wn in warnings.iter().take(3) {
            t.push_str(&format!("Warning: {wn}\n"));
        }
        note::show(CFD, &t, d.model_lo, d.model_hi)?;
    }
    Ok(out)
}

pub fn cfd_text(out: &Value) -> String {
    let mut t = format!("{CFD} results ({})\nRun | V m/s | alpha | beta | drag N | lift N | C_T×1000 | 1+k | spread %\n",
                        out["case"].as_str().unwrap_or(""));
    for r in out["runs"].as_array().into_iter().flatten() {
        t.push_str(&format!("{} | {:.2} | {:.1} | {:.1} | {:.3} | {:.3} | {:.3} | {:.3} | {:.1}\n", r["dir"].as_str().unwrap_or(""),
                            num(&r["speed"]), num(&r["alpha"]), num(&r["beta"]), num(&r["drag"]), num(&r["lift"]),
                            num(&r["CT"]) * 1e3, num(&r["form_factor"]), num(&r["spread"])));
    }
    let dv = &out["derivatives"];
    let opt = |k: &str| dv[k].as_f64().map(|x| format!("{x:.3}")).unwrap_or_else(|| "-".into());
    t.push_str(&format!("Kept for drag and 6-DOF: 1+k {}, Z_uw {}, M_uw {}, Y_uv {}, N_uv {} (about B)\n", opt("form_factor"),
                        opt("Z_uw"), opt("M_uw"), opt("Y_uv"), opt("N_uv")));
    let ms = &out["mesh_study"];
    if ms.is_object() {
        t.push_str(&format!("Mesh study: {}", ms["kind"].as_str().unwrap_or("")));
        if let Some(e) = ms["error_fine_pct"].as_f64() {
            t.push_str(&format!(", error {e:.2} % on the fine mesh"));
        }
        t.push('\n');
    }
    for n in out["notes"].as_array().into_iter().flatten().take(4) {
        t.push_str(&format!("Note: {}\n", n.as_str().unwrap_or("")));
    }
    t
}

fn g_num(v: &Value) -> f64 {
    v.as_f64().unwrap_or(f64::NAN)
}

// -- S4: open-frame ROV ----------------------------------------------------------------------------

fn axis_text(text: &str, name: &str) -> Result<[f64; 3], PluginError> {
    let v: Vec<f64> = text.replace(';', ",").split(',').map(|x| x.trim().parse::<f64>())
        .collect::<Result<_, _>>().map_err(|_| invalid("design", format!("{name}: {} must be x,y,z", design::THRUST_AXIS_KEY)))?;
    let n = if v.len() == 3 { (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt() } else { 0.0 };
    if n < 1e-12 {
        return Err(invalid("design", format!("{name}: {} must be x,y,z and not zero", design::THRUST_AXIS_KEY)));
    }
    Ok([v[0] / n, v[1] / n, v[2] / n])
}

/// The thrusters of the design (bodies with the role thruster), and warnings.
fn thruster_units(d: &design::Design, doc: &Value) -> Result<(Vec<alloc::Unit>, Vec<String>), PluginError> {
    let mut warnings = vec![];
    let design_src = doc["thruster"]["source"].as_str().unwrap_or("t200-16").to_string();
    let default_thruster = json!({"source": "t200-16"});
    let design_th = if doc["thruster"].is_object() { &doc["thruster"] } else { &default_thruster };
    let mut tensors: Option<std::collections::BTreeMap<String, M3>> = None;
    let mut units = vec![];
    for b in d.bodies.iter().filter(|b| b["role"] == "thruster") {
        let name = b["name"].as_str().unwrap_or("").to_string();
        let props = &b["props"];
        let text = |k: &str| props[k].as_str().map(|x| x.trim().to_string()).filter(|x| !x.is_empty());
        let src = text(design::THRUSTER_KEY).unwrap_or("design".into()).to_lowercase();
        let (settings, src) = match src.as_str() {
            "t200-16" | "t200-20" => (json!({"source": src, "count": 1}), src.clone()),
            "design" => (design_th.clone(), design_src.clone()),
            _ => return Err(invalid("design", format!("{name}: {} must be t200-16, t200-20 or design", design::THRUSTER_KEY))),
        };
        let mut settings = settings;
        settings["count"] = json!(1);
        let th = perf::thruster(&settings).map_err(|e| invalid("thruster", e))?;
        let fwd = th.t0(th.max_power());
        let rev = match text(design::REVERSE_KEY) {
            Some(x) => {
                let pct: f64 = x.parse().map_err(|_| invalid("design", format!("{name}: {} must be a number", design::REVERSE_KEY)))?;
                if !(0.0..=200.0).contains(&pct) {
                    return Err(invalid("design", format!("{name}: {} must be 0 to 200", design::REVERSE_KEY)));
                }
                fwd * pct / 100.0
            }
            None => match src.as_str() {
                "t200-16" => fwd * alloc::T200_REVERSE_16,
                "t200-20" => fwd * alloc::T200_REVERSE_20,
                _ => {
                    warnings.push(format!("{name}: no reverse thrust data; reverse = forward (give {})", design::REVERSE_KEY));
                    fwd
                }
            },
        };
        let (axis, from) = match text(design::THRUST_AXIS_KEY) {
            Some(x) => (d.frame.dir_to_ship(axis_text(&x, &name)?), "property"),
            None => {
                if tensors.is_none() {
                    let r = call("component.properties", json!({"component": 0, "descendants": true}))?;
                    let mut m = std::collections::BTreeMap::new();
                    for x in r["bodies"].as_array().into_iter().flatten() {
                        if let (Some(n), Some(t)) = (x["name"].as_str(), m3(&x["inertia_g_mm2"])) {
                            m.entry(n.to_string()).or_insert(t);
                        }
                    }
                    tensors = Some(m);
                }
                let t = tensors.as_ref().unwrap().get(&name).copied()
                    .ok_or_else(|| invalid("design", format!("{name}: no inertia to find the thrust axis; give {}", design::THRUST_AXIS_KEY)))?;
                let a = alloc::principal_axis(d.frame.tensor_to_ship(t));
                warnings.push(format!("{name}: thrust axis from the body shape, sign assumed ({:.3}, {:.3}, {:.3}); give {} to be sure",
                                      a[0], a[1], a[2], design::THRUST_AXIS_KEY));
                (a, "body")
            }
        };
        let pos = match d.volumes.iter().find(|v| v.name == name) {
            Some(v) => v.centre,
            None => {
                let (lo, hi) = (num3(&b["lo"]), num3(&b["hi"]));
                [(lo[0] + hi[0]) / 2.0, (lo[1] + hi[1]) / 2.0, (lo[2] + hi[2]) / 2.0]
            }
        };
        units.push(alloc::Unit { name, position: pos, axis, forward: fwd, reverse: rev, source: src, axis_from: from.into(), thruster: Some(th) });
    }
    if units.is_empty() {
        warnings.push("no body with the role thruster (entry Sub role)".into());
    }
    Ok((units, warnings))
}

fn num3(v: &Value) -> [f64; 3] {
    [0, 1, 2].map(|i| v[i].as_f64().unwrap_or(0.0))
}

struct Craft {
    dofs: u32,
    d: design::Design,
    units: Vec<alloc::Unit>,
    origin: [f64; 3],
    drag: Option<drag::DragModel>,
    rho: f64,
    nu: f64,
    water: Water,
    depth: f64,
    warnings: Vec<String>,
}

fn craft(p: &Value) -> Result<Craft, PluginError> {
    let w = pick_water(s(p, "water", "design"))?;
    let depth = depth_of(p)?;
    let origin = s(p, "origin", "cg");
    if origin != "cg" && origin != "cb" {
        return Err(invalid("origin", "the origin must be cg or cb"));
    }
    let dofs = f(p, "dofs", 4.0)?.round() as u32;
    if dofs != 4 && dofs != 6 {
        return Err(invalid("dofs", "give 4 (roll and pitch free) or 6"));
    }
    let doc = stored()?;
    let d = design::read(None)?;
    let (units, mut warnings) = thruster_units(&d, &doc)?;
    let (rho, nu) = drag::nu(&w, depth);
    let sm = hydro::submerged(&d.volumes, &d.masses, rho, (0.0, 2.0), 400.0).map_err(|e| invalid("design", e))?;
    let o = if origin == "cg" { sm.g } else { sm.b };
    let drag = match drag_model(p, &d) {
        Ok(m) => {
            warnings.extend(m.warnings.iter().cloned());
            Some(m)
        }
        Err(e) => {
            let why = match e {
                PluginError::InvalidInput(ff) => ff.reason,
                other => format!("{other:?}"),
            };
            warnings.push(format!("no drag model ({why}): no speeds"));
            None
        }
    };
    let mut all = d.warnings.clone();
    all.extend(warnings);
    Ok(Craft { dofs, d, units, origin: o, drag, rho, nu, water: w, depth, warnings: all })
}

fn thrust_allocation(p: &Value) -> Result<Value, PluginError> {
    let c = craft(p)?;
    let origin = s(p, "origin", "cg");
    let lims = alloc::limits(&c.units, c.origin, c.dofs).map_err(|e| invalid("allocation", e))?;
    let mut speeds = vec![];
    let mut cd = std::collections::BTreeMap::new();
    for k in alloc::DIRS {
        if let Some(v) = opt_num(p, &format!("cd_{k}"))? {
            if !(v > 0.0) {
                return Err(invalid(&format!("cd_{k}"), "C_D·A must be above 0"));
            }
            cd.insert(k, v);
        }
    }
    let mut warnings = c.warnings.clone();
    if !c.units.is_empty() && c.drag.is_some() && cd.len() < 3 {
        warnings.push("speeds without a C_D·A use the drag model of a streamlined hull (Sub drag); \
                       for an open frame give C_D·A for each direction".into());
    }
    if !c.units.is_empty() {
        for (k, name) in alloc::DIRS.iter().enumerate() {
            let rho = c.rho;
            let drag_at: Box<dyn Fn(f64) -> f64> = if let Some(&a) = cd.get(name) {
                Box::new(move |v: f64| 0.5 * rho * a * v * v)
            } else if let Some(m) = &c.drag {
                let nu = c.nu;
                if k == 0 {
                    Box::new(move |v: f64| if v > 0.0 { m.total(v, rho, nu).unwrap_or(f64::INFINITY) } else { 0.0 })
                } else {
                    let key = if k == 1 { "sway" } else { "heave" };
                    Box::new(move |v: f64| m.cross_flow(v, rho)[key].as_f64().unwrap_or(f64::INFINITY))
                }
            } else {
                continue;
            };
            for sign in [1.0, -1.0] {
                speeds.push(alloc::direction_speed(&c.units, c.origin, k, sign, &*drag_at, c.dofs).map_err(|e| invalid("allocation", e))?);
            }
        }
    }
    let b = alloc::matrix(&c.units, c.origin);
    let rows: Vec<Vec<f64>> = (0..6).map(|i| b.iter().map(|col| col[i]).collect()).collect();
    store("allocation", json!({"origin": origin, "cd": cd, "dofs": c.dofs}))?;
    let mut out = json!({"origin": origin, "dofs": c.dofs, "origin_ship_m": c.origin, "units": c.units.iter().map(|u| u.to_json()).collect::<Vec<_>>(),
                         "matrix": rows, "limits": lims, "speeds": speeds, "warnings": warnings,
                         "water": c.water.to_json(), "depth": c.depth,
                         "extents": {"lo": c.d.lo, "hi": c.d.hi}});
    if p["note"].as_bool().unwrap_or(true) {
        note::show(ALLOC, &alloc_text(&out), c.d.model_lo, c.d.model_hi)?;
    }
    if p["draw"].as_bool().unwrap_or(true) && !c.units.is_empty() {
        out["drawing"] = sheets::allocation(&out)?;
    }
    Ok(out)
}

fn sign_text(s: &Value) -> &'static str {
    if s.as_i64().unwrap_or(1) > 0 { "+" } else { "−" }
}

fn alloc_text(r: &Value) -> String {
    let n = |v: &Value| v.as_f64().unwrap_or(f64::NAN);
    let units = r["units"].as_array().cloned().unwrap_or_default();
    let mut t = format!("{ALLOC}\n{} thrusters; moments about {} (body frame: x fwd, y stbd, z down); {}\n", units.len(),
                        r["origin"].as_str().unwrap_or("cg").to_uppercase(),
                        if r["dofs"] == 4 { "roll and pitch free (stable by BG)" } else { "all six pure" });
    let lim = r["limits"].as_array().cloned().unwrap_or_default();
    let get = |d: &str, sg: i64| lim.iter().find(|x| x["dof"] == d && x["sign"] == sg).map(|x| n(&x["value"])).unwrap_or(f64::NAN);
    t.push_str(&format!("Force N: X +{:.2} / −{:.2}, Y +{:.2} / −{:.2}, Z +{:.2} / −{:.2}\n",
                        get("X", 1), get("X", -1), get("Y", 1), get("Y", -1), get("Z", 1), get("Z", -1)));
    t.push_str(&format!("Moment N·m: K +{:.3} / −{:.3}, M +{:.3} / −{:.3}, N +{:.3} / −{:.3}\n",
                        get("K", 1), get("K", -1), get("M", 1), get("M", -1), get("N", 1), get("N", -1)));
    for s in r["speeds"].as_array().into_iter().flatten() {
        t.push_str(&format!("{} {}: {:.2} m/s\n", s["direction"].as_str().unwrap_or(""), sign_text(&s["sign"]), n(&s["speed"])));
    }
    for wn in r["warnings"].as_array().into_iter().flatten().take(4) {
        t.push_str(&format!("Warning: {}\n", wn.as_str().unwrap_or("")));
    }
    t
}

fn tether_entry(p: &Value) -> Result<Value, PluginError> {
    let dia = f(p, "diameter_mm", 8.0)?;
    let len = f(p, "length_m", 50.0)?;
    let cn = f(p, "cn", alloc::CN_TETHER)?;
    let current = f(p, "current", 0.5)?;
    if !(dia > 0.0 && dia <= 100.0) {
        return Err(invalid("diameter_mm", "the diameter must be above 0 and not above 100 mm"));
    }
    if !(len > 0.0 && len <= 10000.0) {
        return Err(invalid("length_m", "the length must be above 0 and not above 10 000 m"));
    }
    if !(cn > 0.0 && cn <= 3.0) {
        return Err(invalid("cn", "C_n must be above 0 and not above 3"));
    }
    if !(0.0..=5.0).contains(&current) {
        return Err(invalid("current", "the current must be 0 to 5 m/s"));
    }
    let c = craft(p)?;
    let td = alloc::tether(dia * 1e-3, len, cn, current, c.rho).map_err(|e| invalid("tether", e))?;
    store("tether", json!({"diameter_mm": dia, "length_m": len, "cn": cn, "current": current}))?;
    let mut out = json!({"tether": {"diameter_mm": dia, "length_m": len, "cn": cn}, "drag": td, "warnings": c.warnings,
                         "water": c.water.to_json(), "depth": c.depth});
    if let (Some(m), false) = (&c.drag, c.units.is_empty()) {
        let (rho, nu) = (c.rho, c.nu);
        let craft_drag = |v: f64| if v > 0.0 { m.total(v, rho, nu).unwrap_or(f64::INFINITY) } else { 0.0 };
        let load = |v: f64| 0.25 * rho * cn * dia * 1e-3 * len * v * v.abs();
        out["hold"] = alloc::hold_current(&c.units, c.origin, &craft_drag, &load, c.dofs).map_err(|e| invalid("tether", e))?;
    }
    if p["note"].as_bool().unwrap_or(true) {
        let n = |v: &Value| v.as_f64().unwrap_or(f64::NAN);
        let mut t = format!("{TETHER}\nd {dia:.1} mm, length {len:.1} m in the water, C_n {cn:.2}\n\
                             At {current:.2} m/s: drag {:.2} N, load at the craft {:.2} N (straight tether, half)\n",
                            n(&out["drag"]["drag"]), n(&out["drag"]["load_at_craft"]));
        if out["hold"].is_object() {
            t.push_str(&format!("The craft holds a current of {:.2} m/s from ahead\n", n(&out["hold"]["current"])));
        }
        for wn in c.warnings.iter().take(4) {
            t.push_str(&format!("Warning: {wn}\n"));
        }
        note::show(TETHER, &t, c.d.model_lo, c.d.model_hi)?;
    }
    Ok(out)
}

// -- S6: pressure housings -----------------------------------------------------------------------

fn housing_entry(p: &Value) -> Result<Value, PluginError> {
    let w = pick_water(s(p, "water", "design"))?;
    let depth = depth_of(p)?;
    let safety = f(p, "safety", housing::SAFETY)?;
    if !(1.0..=10.0).contains(&safety) {
        return Err(invalid("safety", "the safety factor must be 1 to 10"));
    }
    let d = design::read(None)?;
    let mut out = vec![];
    let mut warnings = d.warnings.clone();
    for b in &d.bodies {
        let kind = b["props"][housing::HOUSING_KEY].as_str().unwrap_or("").trim().to_lowercase();
        if kind.is_empty() {
            continue;
        }
        let name = b["name"].as_str().unwrap_or("");
        let vol = d.volumes.iter().find(|v| v.name == name).map(|v| v.volume).unwrap_or(0.0);
        let (h, wn) = housing::from_body(name, &kind, num3(&b["lo"]), num3(&b["hi"]), vol, b["area"].as_f64().unwrap_or(0.0), &b["props"])
            .map_err(|e| invalid("design", e))?;
        warnings.extend(wn);
        out.push(housing::check(&h, &w, depth, safety).map_err(|e| invalid("safety", e))?);
    }
    if out.is_empty() {
        warnings.push(format!("no housing: give a body the property {} ({})", housing::HOUSING_KEY, housing::KINDS.join(", ")));
    }
    let gov = out.iter().min_by(|a, b| a["allowable"].as_f64().unwrap_or(f64::INFINITY)
        .partial_cmp(&b["allowable"].as_f64().unwrap_or(f64::INFINITY)).unwrap()).cloned();
    let all_ok = if out.is_empty() { Value::Null } else { json!(out.iter().all(|h| h["ok"].as_bool().unwrap_or(false))) };
    store("housing", json!({"safety": safety, "depth": depth}))?;
    let r = json!({"water": w.to_json(), "depth": depth, "safety": safety, "housings": out, "ok": all_ok,
                   "allowable_depth": gov.as_ref().map(|g| g["allowable_depth"].clone()).unwrap_or(Value::Null),
                   "governing": gov.as_ref().map(|g| g["name"].clone()).unwrap_or(Value::Null),
                   "warnings": warnings,
                   "basis": "ABS 2025 Section 6 (cylinders 6/9, spheres 6/11); flat plates by plate formulas"});
    if p["note"].as_bool().unwrap_or(true) {
        let n = |v: &Value| v.as_f64().unwrap_or(f64::NAN);
        let mut t = format!("{HOUSING}\nABS 2025 Section 6 (cylinders 6/9, spheres 6/11); flat plates: safety factor {safety}\n");
        for h in r["housings"].as_array().into_iter().flatten().take(6) {
            let ad = match h["allowable_depth"].as_f64() { Some(x) => format!("{x:.1} m"), None => "over 6500 m".into() };
            t.push_str(&format!("{} ({}): R {:.1} mm, t {:.2} mm; {}; P_all {:.3} MPa, allowable {ad}; {} at {depth} m\n",
                                h["name"].as_str().unwrap_or(""), h["kind"].as_str().unwrap_or(""), n(&h["housing"]["radius"]) * 1e3,
                                n(&h["housing"]["wall"]) * 1e3, h["governing"].as_str().unwrap_or(""), n(&h["allowable"]) / 1e6,
                                if h["ok"].as_bool().unwrap_or(false) { "OK" } else { "NOT OK" }));
            for q in h["requirements"].as_array().into_iter().flatten().filter(|q| !q["ok"].as_bool().unwrap_or(true)) {
                t.push_str(&format!("  fails {} ({})\n", q["check"].as_str().unwrap_or(""), q["clause"].as_str().unwrap_or("")));
            }
        }
        for wn in r["warnings"].as_array().into_iter().flatten().take(4) {
            t.push_str(&format!("Warning: {}\n", wn.as_str().unwrap_or("")));
        }
        note::show(HOUSING, &t, d.model_lo, d.model_hi)?;
    }
    Ok(r)
}

// -- ballast, diving and emergency (S5) ---------------------------------------------------------

fn name_of(p: &Value) -> Result<String, PluginError> {
    p["name"].as_str().map(str::trim).filter(|n| !n.is_empty()).map(String::from).ok_or_else(|| invalid("name", "give a name"))
}

fn save_loading(doc: Value, what: String) -> Result<Value, PluginError> {
    marinekit_host::loading::check(&doc).map_err(|e| invalid("name", e))?;
    marinekit_host::loading::save(&doc)?;
    let count = |k: &str| doc[k].as_array().map(|a| a.len()).unwrap_or(0);
    Ok(json!({"saved": what, "items": count("items"), "tanks": count("tanks"), "conditions": count("conditions"),
              "compartments": count("compartments"), "hatches": doc["downflooding"].as_object().map(|o| o.len()).unwrap_or(0)}))
}

/// Removes `name` from the list `key` when `remove` is on; returns Some(result) then.
fn removed(p: &Value, doc: &mut Value, key: &str, what: &str, name: &str) -> Result<Option<Value>, PluginError> {
    if !p["remove"].as_bool().unwrap_or(false) {
        return Ok(None);
    }
    if !marinekit_host::loading::remove(doc, key, name) {
        return Err(invalid("name", format!("there is no {what} {name:?}")));
    }
    Ok(Some(save_loading(doc.clone(), format!("removed {what} {name}"))?))
}

/// `weight-item`: a mass (payload, crew) that is not in the design, in kg at x, y, z (m).
fn weight_item(p: &Value) -> Result<Value, PluginError> {
    let name = name_of(p)?;
    let mut doc = marinekit_host::loading::load()?;
    if let Some(r) = removed(p, &mut doc, "items", "item", &name)? {
        return Ok(r);
    }
    let mass = f(p, "mass_kg", f64::NAN)?;
    if !(mass > 0.0) {
        return Err(invalid("mass_kg", "give a mass more than 0"));
    }
    let item = json!({"name": name, "group": "deadweight", "mass": mass / 1000.0, "lcg": f(p, "x_m", 0.0)?,
                      "tcg": f(p, "y_m", 0.0)?, "vcg": f(p, "z_m", 0.0)?});
    marinekit_host::loading::upsert(&mut doc, "items", item);
    save_loading(doc, format!("item {name}"))
}

fn box_of(p: &Value) -> Result<Option<Value>, PluginError> {
    let mut bx = serde_json::Map::new();
    for k in ["x", "y", "z"] {
        match (p[format!("box_{k}_from_m")].as_f64(), p[format!("box_{k}_to_m")].as_f64()) {
            (Some(a), Some(b)) if b > a => { bx.insert(k.into(), json!([a, b])); }
            (None, None) => {}
            _ => return Err(invalid(&format!("box_{k}_to_m"), format!("give both {k} limits, the second larger"))),
        }
    }
    Ok(if bx.is_empty() { None } else { Some(Value::Object(bx)) })
}

fn body_field(p: &Value) -> Option<String> {
    match &p["body"] {
        Value::String(b) if !b.trim().is_empty() => Some(b.trim().to_string()),
        Value::Array(a) => a.first().and_then(|b| b["name"].as_str().or(b.as_str())).map(String::from),
        Value::Object(o) => o.get("name").and_then(|b| b.as_str()).map(String::from),
        _ => None,
    }
}

/// `tank`: a ballast tank (kind main, trim, compensating or other): a body (role tank) or a box (m).
fn tank_entry(p: &Value) -> Result<Value, PluginError> {
    let name = name_of(p)?;
    let mut doc = marinekit_host::loading::load()?;
    if let Some(r) = removed(p, &mut doc, "tanks", "tank", &name)? {
        return Ok(r);
    }
    let kind = s(p, "kind", "trim").to_lowercase();
    let mut t = json!({"name": name, "kind": kind});
    ballast::kind_of(&t).map_err(|e| invalid("kind", e))?;
    if let Some(rho) = p["density_kg_m3"].as_f64().filter(|r| *r > 0.0) {
        t["density"] = json!(rho / 1000.0);
    }
    match (body_field(p), box_of(p)?) {
        (Some(b), None) => t["body"] = json!(b),
        (None, Some(bx)) if bx.as_object().map(|o| o.len()) == Some(3) => t["box"] = bx,
        (None, Some(_)) => return Err(invalid("box_z_to_m", "a Subshape box tank needs x, y and z limits")),
        (None, None) => return Err(invalid("body", "pick the tank body, or give a box (x, y and z, m)")),
        (Some(_), Some(_)) => return Err(invalid("body", "give a body or a box, not both")),
    }
    marinekit_host::loading::upsert(&mut doc, "tanks", t);
    save_loading(doc, format!("tank {name}"))
}

/// `condition`: the items on board and the tank fills (`name percent` or `name volume m3`, with `;`).
fn condition_entry(p: &Value) -> Result<Value, PluginError> {
    let name = name_of(p)?;
    let mut doc = marinekit_host::loading::load()?;
    if let Some(r) = removed(p, &mut doc, "conditions", "condition", &name)? {
        return Ok(r);
    }
    let text = p["items"].as_str().unwrap_or("none").trim();
    let items: Vec<Value> = if text.eq_ignore_ascii_case("all") {
        doc["items"].as_array().into_iter().flatten().map(|i| i["name"].clone()).collect()
    } else if text.is_empty() || text.eq_ignore_ascii_case("none") {
        vec![]
    } else {
        text.split(',').map(str::trim).filter(|s| !s.is_empty()).map(|s| json!(s)).collect()
    };
    let fills = marinekit_host::loading::parse_fills(p["fills"].as_str().unwrap_or("")).map_err(|e| invalid("fills", e))?;
    marinekit_host::loading::upsert(&mut doc, "conditions", json!({"name": name, "items": items, "fills": fills}));
    save_loading(doc, format!("condition {name}"))
}

/// `compartment`: a space that can flood (UW-74): a body, or the buoyant hull cut by a box (m).
fn compartment_entry(p: &Value) -> Result<Value, PluginError> {
    let name = name_of(p)?;
    let mut doc = marinekit_host::loading::load()?;
    if let Some(r) = removed(p, &mut doc, "compartments", "compartment", &name)? {
        return Ok(r);
    }
    let mut c = json!({"name": name, "permeability": f(p, "permeability", 0.95)?});
    match (body_field(p), box_of(p)?) {
        (Some(b), None) => c["body"] = json!(b),
        (None, Some(bx)) => c["box"] = bx,
        (None, None) => return Err(invalid("body", "pick the compartment body, or give a box")),
        (Some(_), Some(_)) => return Err(invalid("body", "give a body or a box, not both")),
    }
    marinekit_host::damage::check_compartment(&c).map_err(|e| invalid("permeability", e))?;
    marinekit_host::loading::upsert(&mut doc, "compartments", c);
    save_loading(doc, format!("compartment {name}"))
}

/// `hatch`: a hatch (a downflooding point) at x, y, z (m): the top of its coaming (ABS 11/31.7).
fn hatch_entry(p: &Value) -> Result<Value, PluginError> {
    let name = name_of(p)?;
    let mut doc = marinekit_host::loading::load()?;
    if !doc["downflooding"].is_object() {
        doc["downflooding"] = json!({});
    }
    if p["remove"].as_bool().unwrap_or(false) {
        if doc["downflooding"].as_object_mut().unwrap().remove(&name).is_none() {
            return Err(invalid("name", format!("there is no hatch {name:?}")));
        }
        return save_loading(doc, format!("removed hatch {name}"));
    }
    doc["downflooding"][&name] = json!([f(p, "x_m", 0.0)?, f(p, "y_m", 0.0)?, f(p, "z_m", 0.0)?]);
    save_loading(doc, format!("hatch {name}"))
}

fn rho_of(p: &Value) -> Result<(Water, f64, f64), PluginError> {
    let w = pick_water(s(p, "water", "design"))?;
    let depth = depth_of(p)?;
    let (_, rho) = w.at_depth(depth);
    Ok((w, depth, rho))
}

fn condition_names(doc: &Value, p: &Value) -> Vec<String> {
    let text = p["conditions"].as_str().or(p["condition"].as_str()).unwrap_or("all").trim();
    if text.is_empty() || text.eq_ignore_ascii_case("all") {
        doc["conditions"].as_array().into_iter().flatten().filter_map(|c| c["name"].as_str().map(String::from)).collect()
    } else {
        text.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect()
    }
}

fn one_condition(doc: &Value, p: &Value) -> Result<String, PluginError> {
    match p["condition"].as_str().map(str::trim).filter(|c| !c.is_empty()) {
        Some(c) => Ok(c.to_string()),
        None => condition_names(doc, &json!({})).into_iter().next().ok_or_else(|| invalid("condition", "the loading data has no conditions")),
    }
}

fn opt_f(p: &Value, key: &str) -> Option<f64> {
    p[key].as_f64().filter(|x| x.is_finite())
}

/// `equilibrium-polygon` (UW-70, UW-71, UW-88): each condition's state and the polygon.
fn polygon_entry(p: &Value) -> Result<Value, PluginError> {
    let (w, depth, rho) = rho_of(p)?;
    let doc = marinekit_host::loading::load()?;
    let d = design::read(None)?;
    let names = condition_names(&doc, p);
    let mut r = ballast::equilibrium_polygon(&d, &doc, rho, &names, opt_f(p, "x_ref_m"))?;
    let mut warnings = d.warnings.clone();
    warnings.extend(r["warnings"].as_array().into_iter().flatten().filter_map(|x| x.as_str().map(String::from)));
    r["warnings"] = json!(warnings);
    r["water"] = w.to_json();
    r["depth"] = json!(depth);
    if p["note"].as_bool().unwrap_or(true) {
        let mut t = format!("{POLYGON}\nWater {} at {depth} m, ρ {rho:.3} kg/m³; moments about x = {:.3} m\n\
                             Condition | ballast kg | moment kg·m | balanced | BG roll mm | BG pitch mm\n",
                            w.name, num(&r["polygon"]["x_ref"]));
        for (pt, st) in r["polygon"]["points"].as_array().into_iter().flatten().zip(r["states"].as_array().into_iter().flatten()) {
            t.push_str(&format!("{} | {:+.2} | {:+.2} | {} | {:.1} | {:.1}\n", pt["name"].as_str().unwrap_or(""), num(&pt["ballast"]),
                                num(&pt["moment"]), if pt["inside"] == true { "yes" } else { "NO" }, num(&st["gb_roll"]) * 1e3,
                                num(&st["gb_pitch"]) * 1e3));
        }
        for wn in warnings.iter().take(4) {
            t.push_str(&format!("Warning: {wn}\n"));
        }
        note::show(POLYGON, &t, d.model_lo, d.model_hi)?;
    }
    if p["draw"].as_bool().unwrap_or(true) {
        r["drawing"] = sheets::polygon(&r)?;
    }
    Ok(r)
}

/// `diving` (UW-72): GM against the main tank fill, and the surfaced checks (hatch heights, roll).
fn diving_entry(p: &Value) -> Result<Value, PluginError> {
    let (w, depth, rho) = rho_of(p)?;
    let doc = marinekit_host::loading::load()?;
    let d = design::read(None)?;
    let name = one_condition(&doc, p)?;
    let steps = (f(p, "steps", 10.0)?.round() as usize).clamp(1, 50);
    let mut r = ballast::diving(&d, &doc, &name, rho, steps)?;
    r["surface"] = ballast::surface(&d, &doc, &name, rho, 0.0, opt_f(p, "roll_deg"))?;
    r["water"] = w.to_json();
    r["depth"] = json!(depth);
    let mut warnings = d.warnings.clone();
    warnings.extend(r["warnings"].as_array().into_iter().flatten().filter_map(|x| x.as_str().map(String::from)));
    r["warnings"] = json!(warnings);
    if p["note"].as_bool().unwrap_or(true) {
        let mut t = format!("{DIVING}\nCondition {name}; water {} (ρ {rho:.3} kg/m³)\nMain tanks % | GM m (BG under water) | heel ° | trim °\n", w.name);
        for row in r["rows"].as_array().into_iter().flatten() {
            if row["gm"].is_number() {
                t.push_str(&format!("{:.0} | {:.4}{} | {:.2} | {:.2}\n", num(&row["main_pct"]), num(&row["gm"]),
                                    if row["submerged"] == true { " (under water)" } else { "" }, num(&row["heel"]), num(&row["trim_angle"])));
            }
        }
        for (k, h) in r["surface"]["heights"].as_object().into_iter().flatten() {
            t.push_str(&format!("Hatch {k}: {:.3} m above the water, upright on the surface\n", num(h)));
        }
        for wn in warnings.iter().take(4) {
            t.push_str(&format!("Warning: {wn}\n"));
        }
        note::show(DIVING, &t, d.model_lo, d.model_hi)?;
    }
    if p["draw"].as_bool().unwrap_or(true) {
        r["drawing"] = sheets::diving(&r)?;
    }
    Ok(r)
}

/// `emergency` (UW-73 to UW-76): drop weight, each compartment flooded and, with a criteria set,
/// the checks of the set (the polygon states of all the conditions and the surfaced state too).
fn emergency_entry(p: &Value) -> Result<Value, PluginError> {
    let (w, depth, rho) = rho_of(p)?;
    let doc = marinekit_host::loading::load()?;
    let d = design::read(None)?;
    let name = one_condition(&doc, p)?;
    let mut r = json!({"water": w.to_json(), "depth": depth, "condition": name});
    r["emergency"] = ballast::emergency_design(&d, &doc, &name, rho)?;
    let mut warnings = d.warnings.clone();
    warnings.extend(r["emergency"]["warnings"].as_array().into_iter().flatten().filter_map(|x| x.as_str().map(String::from)));
    let crit = s(p, "criteria", "none").trim().to_string();
    if crit != "none" {
        let set = ballast::load_set(&crit).map_err(|e| invalid("criteria", e))?;
        let names = condition_names(&doc, &json!({}));
        let poly = ballast::equilibrium_polygon(&d, &doc, rho, &names, None)?;
        r["states"] = poly["states"].clone();
        r["surface"] = ballast::surface(&d, &doc, &name, rho, 0.0, opt_f(p, "roll_deg"))?;
        let pp = ballast::People { people: f(p, "people", 0.0)?.max(0.0).round() as u32, cabin: f(p, "cabin_m", 0.0)?,
                                   passenger: p["passenger"].as_bool().unwrap_or(false), alpha: f(p, "alpha_deg", 25.0)?,
                                   roll: opt_f(p, "roll_deg") };
        r["criteria"] = ballast::assess(&set, &r, &pp);
    }
    r["warnings"] = json!(warnings);
    if p["note"].as_bool().unwrap_or(true) {
        let e = &r["emergency"];
        let mut t = format!("{EMERGENCY}\nCondition {name} (main tanks full); water {} (ρ {rho:.3} kg/m³)\n", w.name);
        t.push_str(&format!("Intact: net {:+.2} kg, BG {:.1} mm\n", num(&e["intact"]["net_kg"]), num(&e["intact"]["bg"]) * 1e3));
        if e["drop"].is_object() {
            t.push_str(&format!("Drop weight ({:.2} kg) released: net {:+.2} kg, BG {:.1} mm, trim {:+.2}°\n", num(&e["drop"]["released_kg"]),
                                num(&e["drop"]["net_kg"]), num(&e["drop"]["bg"]) * 1e3, num(&e["drop"]["trim"])));
        }
        for x in e["flooded"].as_array().into_iter().flatten().take(6) {
            t.push_str(&format!("{}: water {:.2} kg, net {:+.2} kg; drop weight released: net {:+.2} kg, {}\n", x["name"].as_str().unwrap_or(""),
                                num(&x["water_kg"]), num(&x["net_kg"]), num(&x["after_drop"]["net_kg"]),
                                if x["after_drop"]["goes_up"] == true { "goes up" } else { "does NOT go up" }));
        }
        if let Some(c) = r["criteria"].as_object() {
            t.push_str(&format!("{}\n", c["name"].as_str().unwrap_or("")));
            for ch in c["checks"].as_array().into_iter().flatten() {
                t.push_str(&format!("{}: {}\n", ch["id"].as_str().unwrap_or(""), ch["result"].as_str().unwrap_or("")));
            }
        }
        for wn in warnings.iter().take(4) {
            t.push_str(&format!("Warning: {wn}\n"));
        }
        note::show(EMERGENCY, &t, d.model_lo, d.model_hi)?;
    }
    Ok(r)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn about_text_names_the_version() {
        assert!(about_text().starts_with(ABOUT));
        assert!(about_text().contains(env!("CARGO_PKG_VERSION")));
    }

    #[test]
    fn ranges() {
        assert_eq!(range("0:100:50").unwrap(), vec![0.0, 50.0, 100.0]);
        assert_eq!(range("0, 10,1000").unwrap(), vec![0.0, 10.0, 1000.0]);
        assert!(range("0:10").is_err());
        assert!(range("").is_err());
    }
}
