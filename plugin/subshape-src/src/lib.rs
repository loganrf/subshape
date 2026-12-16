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
//! - `sub-depth`: net buoyancy, heel and trim against depth (UW-20 to UW-24).
//!
//! The two analyses also make a drawing each (`sheets`, S1c).
//!
//! The Python package (`subshape`) has the same methods; the tests compare the two.

pub use marinekit_host::{craft, exports};
pub use marinekit_host::{frame, host, invalid, note, units};

pub mod design;
pub mod hull;
pub mod hydro;
pub mod sheets;
pub mod water;
pub mod water_table;

use craft::plugin::types::PluginError;
use exports::craft::plugin::entry::Guest;
use serde_json::{Value, json};

use crate::host::call;
use crate::water::Water;

/// The first words of the note of `about`.
pub const ABOUT: &str = "Subshape: about";
/// The first words of the notes of the analyses.
pub const HYDRO: &str = "Subshape: submerged state";
pub const DEPTH: &str = "Subshape: buoyancy against depth";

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
             Entries: Myring hull, Fins, Sub role, Water, Sub hydrostatics, Sub depth.\n\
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
