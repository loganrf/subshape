//! `sub-report` (UW-89): one PDF report of all the results, as the Shipshape booklet. A cover sheet
//! with the particulars and a summary of each analysis, then the drawing of each analysis that the
//! design has the data for: submerged state, buoyancy against depth, drag, speed and endurance,
//! thruster layout, equilibrium polygon and diving. Each drawing is made on a sheet of one booklet
//! drawing (`draw::book_begin`); marinekit writes the sheets as a PDF (`booklet::book_pdf`) to the
//! plugin's export folder. An analysis that cannot run (no thrusters, no loading data, ...) is
//! left out, and the cover sheet says why.

use serde_json::{Value, json};

use crate::craft::plugin::types::PluginError;
use crate::host::num;
use marinekit_host::booklet::wrap;
use crate::craft::plugin::control;
use marinekit_host::draw::{self, Art, CAP, CAP_SMALL, Rect};

pub const REPORT: &str = "Subshape report";

const DISCLAIMER: &str = "This report supports design work. It is not from approved software and no class society \
                          has approved it. Check the results before you use them.";

/// The fields of the report that each analysis also takes.
fn sub(p: &Value, extra: Value) -> Value {
    let mut q = json!({});
    for k in ["water", "depth", "speeds", "rated_depth"] {
        if !p[k].is_null() {
            q[k] = p[k].clone();
        }
    }
    q["note"] = json!(false);
    q["draw"] = json!(false);
    for (k, v) in extra.as_object().into_iter().flatten() {
        q[k] = v.clone();
    }
    q
}

fn reason(e: &PluginError) -> String {
    let t = format!("{e:?}");
    let t = t.trim_start_matches("Invalid(").trim_start_matches("Trap(").trim_end_matches(')').replace('"', "");
    t.chars().take(160).collect()
}

/// Makes the report and writes the PDF.
pub fn make(p: &Value) -> Result<Value, PluginError> {
    let stem = crate::case_name(&json!({"name": p["name"].as_str().unwrap_or("subshape-report")}))
        .map_err(|_| crate::invalid("name", "use at most 64 letters, digits, - and _ for the file name"))?;
    let criteria = p["criteria"].as_str().unwrap_or("none").trim().to_string();
    let doc = marinekit_host::loading::load()?;
    let conditions = crate::condition_names(&doc, &json!({}));
    let mut results = serde_json::Map::new();
    let mut skipped: Vec<String> = vec![];
    // 1. The analyses, with no drawings: some cut the model, which must not happen while a
    //    drawing of the booklet is open.
    let q = sub(p, json!({}));
    // The loading analyses first: they cut the model, and other analyses can leave a sketch open.
    let mut dives = vec![];
    let mut emergencies = vec![];
    if conditions.is_empty() {
        skipped.push("Ballast, diving and emergency: the loading data has no conditions".into());
    } else {
        if let Some(v) = keep(&mut skipped, "Equilibrium polygon", 0.05, isolated(|| crate::polygon_entry(&q))) { results.insert("polygon".into(), v); }
        let n = conditions.len().min(3);
        for (i, c) in conditions.iter().take(3).enumerate() {
            let f = 0.1 + 0.3 * i as f32 / n as f32;
            if let Some(v) = keep(&mut skipped, &format!("Diving: {c}"), f, isolated(|| crate::diving_entry(&sub(p, json!({"condition": c}))))) {
                let mut v = v;
                v["condition"] = json!(c);
                dives.push(v);
            }
            if let Some(v) = keep(&mut skipped, &format!("Emergency: {c}"), f,
                                 isolated(|| crate::emergency_entry(&sub(p, json!({"condition": c, "criteria": criteria}))))) {
                emergencies.push(v);
            }
        }
        if conditions.len() > 3 {
            skipped.push(format!("Diving and emergency: the first 3 of {} conditions", conditions.len()));
        }
    }
    if let Some(v) = keep(&mut skipped, "Submerged state", 0.45, isolated(|| crate::sub_hydro(&q))) { results.insert("hydro".into(), v); }
    if let Some(v) = keep(&mut skipped, "Buoyancy against depth", 0.5, isolated(|| crate::sub_depth(&q))) { results.insert("depth".into(), v); }
    if let Some(v) = keep(&mut skipped, "Drag", 0.6, isolated(|| crate::sub_drag(&q))) { results.insert("drag".into(), v); }
    if let Some(v) = keep(&mut skipped, "Speed and endurance", 0.7, isolated(|| crate::sub_performance(&q))) { results.insert("performance".into(), v); }
    if let Some(v) = keep(&mut skipped, "Thruster layout", 0.8, isolated(|| crate::thrust_allocation(&q))) { results.insert("allocation".into(), v); }
    if let Some(v) = keep(&mut skipped, "Pressure housings", 0.85, isolated(|| crate::housing_entry(&q))) { results.insert("housing".into(), v); }
    results.insert("diving".into(), json!(dives));
    results.insert("emergency".into(), json!(emergencies));

    // 2. The booklet: the cover, then the drawing of each analysis.
    let water = crate::pick_water(p["water"].as_str().unwrap_or("design"))?;
    let depth = p["depth"].as_f64().unwrap_or(0.0);
    let result = (|| -> Result<Value, PluginError> {
        let (dr, cover) = draw::book_begin(REPORT)?;
        let mut parts: Vec<String> = vec!["Cover and summary".into()];
        control::progress(0.88, "drawings");
        if let Some(h) = results.get("hydro") {
            crate::sheets::hydro(&water, depth, h, &h["design"])?;
            parts.push("Submerged state".into());
        }
        if let Some(d) = results.get("depth") {
            let rows = d["rows"].as_array().cloned().unwrap_or_default();
            crate::sheets::depth(&rows, num(&d["rated_depth"]))?;
            parts.push("Buoyancy against depth".into());
        }
        if let Some(d) = results.get("drag") {
            crate::sheets::drag(d)?;
            parts.push("Drag".into());
        }
        if let Some(d) = results.get("performance") {
            crate::sheets::performance(d)?;
            parts.push("Speed and endurance".into());
        }
        if let Some(d) = results.get("allocation").filter(|a| a["units"].as_array().is_some_and(|u| !u.is_empty())) {
            crate::sheets::allocation(d)?;
            parts.push("Thruster layout".into());
        }
        if let Some(d) = results.get("polygon") {
            crate::sheets::polygon(d)?;
            parts.push("Equilibrium polygon".into());
        }
        for d in results["diving"].as_array().into_iter().flatten() {
            crate::sheets::diving(d)?;
            parts.push(format!("Diving: {}", d["condition"].as_str().unwrap_or("")));
        }
        control::progress(0.93, "cover sheet");
        let summary = cover_sheet(&cover, &results, &parts, &skipped, &criteria)?;
        Ok(json!({"drawing": dr, "parts": parts, "skipped": skipped, "summary": summary}))
    })();
    let (sheets, texts) = draw::book_end();
    let mut out = result?;
    let label = results.get("hydro").map(|h| design_label(&h["design"])).unwrap_or_default();
    let (bytes, n_pages) = marinekit_host::booklet::book_pdf(&sheets, &texts, &format!("Subshape report: {label}"))?;
    let path = format!("{stem}.pdf");
    let write = p["write_files"].as_bool().unwrap_or(true);
    if write {
        crate::craft::plugin::files::write_file(crate::GRANT, &path, &bytes)?;
    }
    out["file"] = json!(path);
    out["written"] = json!(write);
    out["pages"] = json!(n_pages);
    out["bytes"] = json!(bytes.len());
    out["sheets"] = json!(sheets);
    if p["note"].as_bool().unwrap_or(true) {
        let mut t = format!("{}\n{} pages{}: {}\n", crate::REPORT_NOTE, n_pages, if write { "" } else { " (not written)" }, path);
        for s in out["parts"].as_array().into_iter().flatten() {
            t.push_str(&format!("Sheet: {}\n", s.as_str().unwrap_or("")));
        }
        for s in out["skipped"].as_array().into_iter().flatten().take(6) {
            t.push_str(&format!("Not in the report: {}\n", s.as_str().unwrap_or("")));
        }
        let (lo, hi) = crate::design::read(None).map(|d| (d.model_lo, d.model_hi)).unwrap_or(([0.0; 3], [0.0; 3]));
        crate::note::show(crate::REPORT_NOTE, &t, lo, hi)?;
    }
    Ok(out)
}

/// An analysis, with the model put back as it was after it (an analysis can cut the model; in one
/// run, the next analysis must see the design as it is).
fn isolated(f: impl FnOnce() -> Result<Value, PluginError>) -> Result<Value, PluginError> {
    let cp = marinekit_host::host::checkpoint()?;
    let r = f();
    marinekit_host::host::restore(&cp, false)?;
    r
}

/// The result of an analysis, or `None` with the reason in `skipped`.
fn keep(skipped: &mut Vec<String>, title: &str, frac: f32, r: Result<Value, PluginError>) -> Option<Value> {
    control::progress(frac, title);
    match r {
        Ok(v) => Some(v),
        Err(e) => {
            skipped.push(format!("{title}: {}", reason(&e)));
            None
        }
    }
}

fn design_label(d: &Value) -> String {
    let names: Vec<&str> = d["volumes"].as_array().into_iter().flatten().filter_map(|v| v["name"].as_str()).take(4).collect();
    if names.is_empty() { "design".into() } else { names.join(", ") }
}

fn f(v: &Value, dp: usize) -> String {
    draw::cell(v, dp)
}

fn verdict(v: &Value) -> &'static str {
    match v.as_bool() {
        Some(true) => "PASS",
        Some(false) => "FAIL",
        None => "-",
    }
}

/// The first sheet. Returns the summary rows (for the entry's result).
fn cover_sheet(sheet: &Value, r: &serde_json::Map<String, Value>, parts: &[String], skipped: &[String], criteria: &str)
               -> Result<Value, PluginError> {
    let mut art = Art::default();
    let h = r.get("hydro").cloned().unwrap_or(Value::Null);
    art.text([18.0, 272.0], &format!("Subshape report: {}", design_label(&h["design"])), 7.0, "left");
    let mut rows: Vec<(String, String, String)> = vec![];
    let mut add = |a: &str, b: String, c: &str| rows.push((a.to_string(), b, c.to_string()));
    if !h.is_null() {
        add("Water", format!("{} at {} m, ρ {}", h["water"]["name"].as_str().unwrap_or(""), f(&h["depth"], 0), f(&h["density"], 2)), "kg/m³");
        add("Mass", f(&h["mass"], 3), "kg");
        add("Displaced volume", f(&json!(num(&h["volume"]) * 1e3), 3), "L");
        add("Net buoyancy (+ up)", f(&h["net_kg"], 3), "kg");
        add("BG (B above G)", f(&json!(num(&h["bg"]) * 1e3), 1), "mm");
        add("Stable under water (B above G)", if h["stable"] == true { "yes".into() } else { "NO".into() }, "");
    }
    if let Some(d) = r.get("drag") {
        if let Some(last) = d["rows"].as_array().and_then(|a| a.last()) {
            add(&format!("Drag at {} m/s", f(&last["speed"], 2)), f(&last["total"], 2), "N");
        }
    }
    if let Some(pf) = r.get("performance") {
        if pf["best"].is_object() {
            add("Best range", format!("{} km at {} m/s", f(&json!(num(&pf["best"]["range_km"])), 2), f(&pf["best"]["speed"], 2)), "");
        }
    }
    if let Some(hs) = r.get("housing") {
        let n = hs["housings"].as_array().map_or(0, Vec::len);
        if n > 0 {
            add(&format!("Pressure housings ({n}) at {} m", f(&hs["depth"], 0)), verdict(&hs["ok"]).into(), "");
        }
    }
    for e in r.get("emergency").and_then(Value::as_array).into_iter().flatten() {
        let c = e["condition"].as_str().unwrap_or("");
        if e["emergency"]["drop"].is_object() {
            add(&format!("{c}: drop weight released, net"), f(&e["emergency"]["drop"]["net_kg"], 2), "kg");
        }
        if e["criteria"].is_object() {
            add(&format!("{c}: {}", e["criteria"]["name"].as_str().unwrap_or(criteria)), verdict(&e["criteria"]["ok"]).into(), "");
        }
    }
    let used = draw::table(&mut art, Rect { x: 18.0, y: 120.0, w: 250.0, h: 140.0 }, "Summary", &[
        ("Item".into(), rows.iter().map(|x| x.0.clone()).collect()),
        ("Value".into(), rows.iter().map(|x| x.1.clone()).collect()),
        ("Unit".into(), rows.iter().map(|x| x.2.clone()).collect()),
    ]);
    let _ = used;
    let mut y = 255.0;
    art.text([285.0, y], "Contents", CAP, "left");
    for (i, s) in parts.iter().enumerate() {
        y -= 4.5;
        art.text([285.0, y], &format!("Sheet {}: {s}", i + 1), CAP_SMALL, "left");
    }
    if !skipped.is_empty() {
        y -= 8.0;
        art.text([285.0, y], "Not in this report", CAP, "left");
        for s in skipped.iter().take(12) {
            for (j, l) in wrap(s, 58).iter().enumerate() {
                y -= 4.0;
                art.text([if j == 0 { 285.0 } else { 289.0 }, y], l, CAP_SMALL, "left");
            }
        }
    }
    let mut y = 40.0;
    for l in wrap(DISCLAIMER, 120) {
        art.text([18.0, y], &l, CAP_SMALL, "left");
        y -= 4.0;
    }
    draw::place(REPORT, sheet, art)?;
    Ok(json!(rows.iter().map(|x| json!({"item": x.0, "value": x.1, "unit": x.2})).collect::<Vec<_>>()))
}
