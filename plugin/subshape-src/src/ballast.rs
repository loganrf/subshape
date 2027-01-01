//! Ballast, diving and emergency (UW-70 to UW-76), as `subshape.ballast`.
//!
//! The loading data is the marinekit loading document in the design's storage (t, m). Subshape
//! adds the tank `kind` (main, trim, compensating, other). A Subshape box tank is the box itself;
//! a body tank is a closed body (role `tank`), filled by marinekit's level cuts. In the plugin a
//! body tank gives the roll free surface only (the Python command also gives the pitch one).

use serde_json::{Value, json};

use crate::alloc::bounded_lp;
use crate::craft::plugin::types::PluginError;
use crate::design::Design;
use crate::host::{self, num};
use crate::hydro::{Mass, V3, Volume, submerged};
use crate::invalid;
use marinekit_host::extents::Box3;
use marinekit_host::hydro::Hull;
use marinekit_host::{damage, loading, stab};

pub const KINDS: [&str; 4] = ["main", "trim", "compensating", "other"];
pub const VARIABLE: [&str; 2] = ["trim", "compensating"];
const FULL: f64 = 1e-6;
pub const ABS_GB_MIN: f64 = 0.051;
pub const ABS_COAMING: f64 = 0.762;

pub fn kind_of(t: &Value) -> Result<String, String> {
    let k = t["kind"].as_str().unwrap_or("other").trim().to_lowercase();
    let k = if k.is_empty() { "other".to_string() } else { k };
    if !KINDS.contains(&k.as_str()) {
        return Err(format!("tank {}: kind {k:?}; the kinds are {}", t["name"], KINDS.join(", ")));
    }
    Ok(k)
}

/// One tank at one fill (m, m³, kg/m³).
#[derive(Clone, Debug)]
pub struct Fill {
    pub name: String,
    pub kind: String,
    pub capacity: f64,
    pub volume: f64,
    pub density: f64,
    pub centre: V3,
    pub full: V3,
    pub it: f64,
    pub il: Option<f64>,
}

impl Fill {
    pub fn mass(&self) -> f64 {
        self.density * self.volume
    }

    pub fn to_json(&self) -> Value {
        json!({"name": self.name, "kind": self.kind, "capacity": self.capacity, "volume": self.volume,
               "density": self.density, "centre": self.centre, "full_centre": self.full, "it": self.it, "il": self.il,
               "mass": self.mass(), "percent": if self.capacity > 0.0 { 100.0 * self.volume / self.capacity } else { 0.0 }})
    }
}

pub fn fraction_of(how: &Value, capacity: f64) -> Result<f64, String> {
    let f = if let Some(v) = how["volume"].as_f64() { v / capacity } else {
        how.as_f64().ok_or_else(|| format!("fill {how}: give a percent or {{\"volume\": m³}}"))? / 100.0
    };
    if !(-1e-9..=1.0 + 1e-9).contains(&f) {
        return Err(format!("fill {how} is outside 0 to {capacity:.4} m³"));
    }
    Ok(f.clamp(0.0, 1.0))
}

fn pair(v: &Value) -> Option<(f64, f64)> {
    let a = v[0].as_f64()?;
    let b = v[1].as_f64()?;
    Some((a.min(b), a.max(b)))
}

/// A box tank (ship-frame box, m) at a fill fraction: level fill, exact.
pub fn box_fill(name: &str, bx: &Value, f: f64, rho: f64, kind: &str) -> Result<Fill, String> {
    let ((x0, x1), (y0, y1), (z0, z1)) = match (pair(&bx["x"]), pair(&bx["y"]), pair(&bx["z"])) {
        (Some(x), Some(y), Some(z)) => (x, y, z),
        _ => return Err(format!("tank {name}: a Subshape box tank needs x, y and z")),
    };
    let (l, b, h) = (x1 - x0, y1 - y0, z1 - z0);
    if !(l > 0.0 && b > 0.0 && h > 0.0) {
        return Err(format!("tank {name}: the box has no volume"));
    }
    let f = f.clamp(0.0, 1.0);
    let cap = l * b * h;
    let full = [(x0 + x1) / 2.0, (y0 + y1) / 2.0, (z0 + z1) / 2.0];
    let centre = if f > 0.0 { [full[0], full[1], z0 + f * h / 2.0] } else { full };
    let free = f > FULL && f < 1.0 - FULL;
    Ok(Fill { name: name.into(), kind: kind.into(), capacity: cap, volume: f * cap, density: rho, centre, full,
              it: if free { l * b.powi(3) / 12.0 } else { 0.0 }, il: Some(if free { b * l.powi(3) / 12.0 } else { 0.0 }) })
}

/// The marinekit hull of the design's buoyant bodies, for floating and cuts.
/// Runs a cut analysis and, when it fails, puts the model back as it was. A failed cut search
/// (for example a vessel that is nearly awash) can stop with the hull cut, and the next analysis
/// in the same run would then measure the cut pieces.
/// marinekit's `host::guarded` also drops the checkpoint after a good run (SolidCraft 0.68 keeps 16).
fn guarded<T>(f: impl FnOnce() -> Result<T, PluginError>) -> Result<T, PluginError> {
    host::guarded(f)
}

pub fn hull_of(d: &Design, rho: f64) -> Hull {
    let bodies: Vec<String> = d.volumes.iter().filter(|v| v.volume > 0.0).map(|v| v.name.clone()).collect();
    Hull { bodies, frame: d.frame, density: rho / 1000.0, midship_x: None, lpp: None,
           ext: Box3 { lo: [d.lo[0] * 1e3, d.lo[1] * 1e3, d.lo[2] * 1e3], hi: [d.hi[0] * 1e3, d.hi[1] * 1e3, d.hi[2] * 1e3] } }
}

/// A body tank at a fill, by marinekit's level cuts (the roll free surface only).
fn body_fill(d: &Design, name: &str, body: &str, how: &Value, rho: f64, kind: &str) -> Result<Fill, PluginError> {
    let b = host::measure(&[body.to_string()])?.into_iter().next()
        .ok_or_else(|| invalid("tank", format!("tank {name}: no body {body}")))?;
    let cap = b.volume * 1e-9;
    let c = d.frame.to_ship(b.center);
    let full = [c[0] * 1e-3, c[1] * 1e-3, c[2] * 1e-3];
    let f = fraction_of(how, cap).map_err(|e| invalid("fills", format!("tank {name}: {e}")))?;
    if f <= FULL || f >= 1.0 - FULL {
        return Ok(Fill { name: name.into(), kind: kind.into(), capacity: cap, volume: if f >= 1.0 - FULL { cap } else { 0.0 },
                         density: rho, centre: full, full, it: 0.0, il: Some(0.0) });
    }
    let doc = json!({"items": [], "tanks": [{"name": name, "body": body, "density": rho / 1000.0}],
                     "conditions": [{"name": "fill", "items": [], "fills": {name: f * 100.0}}],
                     "compartments": [], "damage_cases": [], "downflooding": {}, "weather": {}});
    let r = guarded(|| loading::evaluate(&doc, &hull_of(d, rho), "fill"))?;
    let l = &r["lines"][0];
    let rho_t = rho / 1000.0;
    Ok(Fill { name: name.into(), kind: kind.into(), capacity: cap, volume: num(&l["mass"]) / rho_t, density: rho,
              centre: [num(&l["lcg"]), num(&l["tcg"]), num(&l["vcg"])], full, it: num(&l["fsm"]) / rho_t, il: None })
}

pub fn tank_fill(d: &Design, t: &Value, how: &Value, rho_water: f64) -> Result<Fill, PluginError> {
    let name = t["name"].as_str().unwrap_or_default();
    let rho = t["density"].as_f64().map(|x| x * 1000.0).unwrap_or(rho_water);
    let kind = kind_of(t).map_err(|e| invalid("tank", e))?;
    match (t["body"].as_str(), t["box"].is_object()) {
        (Some(b), false) => body_fill(d, name, b, how, rho, &kind),
        (None, true) => {
            let bx = &t["box"];
            let cap = match (pair(&bx["x"]), pair(&bx["y"]), pair(&bx["z"])) {
                (Some(x), Some(y), Some(z)) => (x.1 - x.0) * (y.1 - y.0) * (z.1 - z.0),
                _ => return Err(invalid("tank", format!("tank {name}: a Subshape box tank needs x, y and z"))),
            };
            let f = fraction_of(how, cap).map_err(|e| invalid("fills", format!("tank {name}: {e}")))?;
            box_fill(name, bx, f, rho, &kind).map_err(|e| invalid("tank", e))
        }
        _ => Err(invalid("tank", format!("tank {name}: give a body or a box, not both"))),
    }
}

pub fn condition<'a>(doc: &'a Value, name: &str) -> Result<&'a Value, PluginError> {
    doc["conditions"].as_array().into_iter().flatten().find(|c| c["name"] == name).ok_or_else(|| {
        let names: Vec<&str> = doc["conditions"].as_array().into_iter().flatten().filter_map(|c| c["name"].as_str()).collect();
        invalid("condition", format!("no condition {name:?}; there are {names:?}"))
    })
}

/// The items of a condition as masses (kg). An item must give its mass and centre.
pub fn items_of(doc: &Value, cond: &Value) -> Result<Vec<Mass>, PluginError> {
    let mut out = Vec::new();
    for n in cond["items"].as_array().into_iter().flatten().filter_map(|v| v.as_str()) {
        let it = doc["items"].as_array().into_iter().flatten().find(|i| i["name"] == n)
            .ok_or_else(|| invalid("condition", format!("condition {}: no item {n:?}", cond["name"])))?;
        if it["body"].is_string() || ["mass", "lcg", "tcg", "vcg"].iter().any(|k| !it[*k].is_number()) {
            return Err(invalid("items", format!("item {n}: give mass, lcg, tcg and vcg (a body of the design is already counted)")));
        }
        out.push(Mass { name: n.into(), source: "item".into(), mass: num(&it["mass"]) * 1000.0,
                        centre: [num(&it["lcg"]), num(&it["tcg"]), num(&it["vcg"])] });
    }
    Ok(out)
}

/// The tank fills of a condition. `main`: the fill (%) of the main tanks the condition does not
/// fill (None: empty). `variable` false: no trim or compensating tanks.
pub fn fills_of(d: &Design, doc: &Value, cond: &Value, rho: f64, main: Option<f64>, variable: bool) -> Result<Vec<Fill>, PluginError> {
    let mut out = Vec::new();
    for t in doc["tanks"].as_array().into_iter().flatten() {
        let k = kind_of(t).map_err(|e| invalid("tank", e))?;
        if VARIABLE.contains(&k.as_str()) && !variable {
            continue;
        }
        let name = t["name"].as_str().unwrap_or_default();
        let how = if !cond["fills"][name].is_null() {
            cond["fills"][name].clone()
        } else if k == "main" && main.is_some() {
            json!(main.unwrap())
        } else {
            continue;
        };
        out.push(tank_fill(d, t, &how, rho)?);
    }
    Ok(out)
}

fn tank_masses(fills: &[Fill]) -> Vec<Mass> {
    fills.iter().filter(|f| f.mass() > 0.0).map(|f| Mass { name: f.name.clone(), source: "tank".into(), mass: f.mass(), centre: f.centre }).collect()
}

/// The submerged state of a condition with its fills (UW-70).
pub fn state(name: &str, volumes: &[Volume], masses: &[Mass], fills: &[Fill], rho: f64) -> Result<Value, PluginError> {
    let mut all = masses.to_vec();
    all.extend(tank_masses(fills));
    let s = submerged(volumes, &all, rho, (f64::NEG_INFINITY, f64::INFINITY), 400.0).map_err(|e| invalid("design", e))?;
    let fsm_t: f64 = fills.iter().map(|f| f.density * f.it).sum();
    let fsm_l: f64 = fills.iter().map(|f| f.density * f.il.unwrap_or(0.0)).sum();
    let mut out = s.to_json();
    out.as_object_mut().unwrap().remove("curve");
    out["warnings"] = json!(s.warnings.iter().filter(|w| !w.contains("outside the band")).collect::<Vec<_>>());
    out["name"] = json!(name);
    out["tanks"] = json!(fills.iter().map(Fill::to_json).collect::<Vec<_>>());
    out["fsm_t"] = json!(fsm_t);
    out["fsm_l"] = json!(fsm_l);
    out["gb_roll"] = json!(s.bg - fsm_t / s.mass);
    out["gb_pitch"] = json!(s.bg - fsm_l / s.mass);
    if fills.iter().any(|f| f.il.is_none() && f.it > 0.0) {
        out["notes"] = json!(["a part-full body tank: the pitch free surface is not counted here (use the Python command)"]);
    }
    Ok(out)
}

// -- the polygon -------------------------------------------------------------------------------

/// The corners (counter-clockwise) of the sum of the segments 0..gᵢ.
pub fn zonotope(gens: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let gs: Vec<[f64; 2]> = gens.iter().copied().filter(|g| g[0].hypot(g[1]) > 0.0).collect();
    if gs.is_empty() {
        return vec![[0.0, 0.0]];
    }
    let down = |g: &[f64; 2]| g[1] < 0.0 || (g[1] == 0.0 && g[0] < 0.0);
    let mut base = [0.0, 0.0];
    let mut up: Vec<[f64; 2]> = Vec::new();
    for g in &gs {
        if down(g) {
            base = [base[0] + g[0], base[1] + g[1]];
            up.push([-g[0], -g[1]]);
        } else {
            up.push(*g);
        }
    }
    up.sort_by(|a, b| a[1].atan2(a[0]).total_cmp(&b[1].atan2(b[0])));
    let mut corners = vec![base];
    let mut p = base;
    for g in &up {
        p = [p[0] + g[0], p[1] + g[1]];
        corners.push(p);
    }
    for g in &up {
        p = [p[0] - g[0], p[1] - g[1]];
        corners.push(p);
    }
    corners.pop();
    let big = corners.iter().fold(0.0f64, |a, c| a.max(c[0].abs()).max(c[1].abs()));
    let mut out: Vec<[f64; 2]> = Vec::new();
    for c in corners {
        if out.last().is_some_and(|l| (l[0] - c[0]).abs() <= 1e-12 * (1.0 + big) && (l[1] - c[1]).abs() <= 1e-12 * (1.0 + big)) {
            continue;
        }
        out.push(c);
    }
    let n = out.len();
    let mut keep = Vec::new();
    for i in 0..n {
        let (a, b, c) = (out[(i + n - 1) % n], out[i], out[(i + 1) % n]);
        let cross = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0]);
        if n <= 2 || cross.abs() > 1e-12 * (1.0 + big).powi(2) {
            keep.push(b);
        }
    }
    if keep.len() < 2 {
        let d = up[0];
        let dot = |c: &[f64; 2]| c[0] * d[0] + c[1] * d[1];
        let lo = *out.iter().min_by(|a, b| dot(a).total_cmp(&dot(b))).unwrap();
        let hi = *out.iter().max_by(|a, b| dot(a).total_cmp(&dot(b))).unwrap();
        keep = vec![lo, hi];
    }
    keep
}

/// The fill fractions that give the ballast (kg) and moment (kg·m about x_ref) with the least water.
pub fn balance(tanks: &[Value], ballast: f64, moment: f64, x_ref: f64) -> Option<Vec<f64>> {
    if tanks.is_empty() {
        return None;
    }
    let cap: Vec<f64> = tanks.iter().map(|t| num(&t["capacity_kg"])).collect();
    let arm: Vec<f64> = tanks.iter().map(|t| num(&t["x"]) - x_ref).collect();
    let sm = arm.iter().fold(1.0f64, |a, x| a.max(x.abs()));
    let a = vec![cap.clone(), cap.iter().zip(&arm).map(|(c, x)| c * x / sm).collect()];
    let c: Vec<f64> = cap.iter().map(|x| -x).collect();
    bounded_lp(&c, &a, &[ballast, moment / sm], &vec![0.0; cap.len()], &vec![1.0; cap.len()]).ok().flatten()
}

pub fn margin(corners: &[[f64; 2]], p: [f64; 2], sx: f64, sy: f64) -> f64 {
    if corners.len() < 3 {
        return f64::NEG_INFINITY;
    }
    let q = [p[0] / sx, p[1] / sy];
    let n = corners.len();
    let mut d = f64::INFINITY;
    for i in 0..n {
        let a = [corners[i][0] / sx, corners[i][1] / sy];
        let b = [corners[(i + 1) % n][0] / sx, corners[(i + 1) % n][1] / sy];
        let e = [b[0] - a[0], b[1] - a[1]];
        let l = e[0].hypot(e[1]);
        d = d.min(((q[0] - a[0]) * -e[1] + (q[1] - a[1]) * e[0]) / l);
    }
    d
}

/// The polygon of the trim and compensating tanks and each condition's point. `states` have no
/// water in those tanks.
pub fn polygon(states: &[Value], full: &[Fill], x_ref: Option<f64>) -> Value {
    let var: Vec<&Fill> = full.iter().filter(|t| VARIABLE.contains(&t.kind.as_str())).collect();
    let x_ref = x_ref.unwrap_or_else(|| {
        let xs: Vec<f64> = states.iter().map(|s| num(&s["centre_of_buoyancy"][0])).collect();
        if xs.is_empty() { 0.0 } else { xs.iter().sum::<f64>() / xs.len() as f64 }
    });
    let info: Vec<Value> = var.iter().map(|t| json!({"name": t.name, "kind": t.kind, "capacity_kg": t.density * t.capacity, "x": t.full[0]})).collect();
    let gens: Vec<[f64; 2]> = info.iter().map(|t| [num(&t["capacity_kg"]), num(&t["capacity_kg"]) * (num(&t["x"]) - x_ref)]).collect();
    let corners = zonotope(&gens);
    let tot = info.iter().map(|t| num(&t["capacity_kg"])).sum::<f64>().max(1e-12);
    let tot = if tot > 1e-12 { tot } else { 1.0 };
    let arm = info.iter().fold(1e-3f64, |a, t| a.max((num(&t["x"]) - x_ref).abs()));
    let mut pts = Vec::new();
    for s in states {
        let rho_v = num(&s["density"]) * num(&s["volume"]);
        let m = num(&s["mass"]);
        let b = rho_v - m;
        let mo = rho_v * (num(&s["centre_of_buoyancy"][0]) - x_ref) - m * (num(&s["centre_of_gravity"][0]) - x_ref);
        let fills = balance(&info, b, mo, x_ref);
        let fj = fills.as_ref().map(|f| {
            let mut o = serde_json::Map::new();
            for (t, v) in info.iter().zip(f) {
                o.insert(t["name"].as_str().unwrap_or_default().into(), json!(100.0 * v));
            }
            Value::Object(o)
        });
        let mg = margin(&corners, [b, mo], tot, tot * arm);
        pts.push(json!({"name": s["name"], "ballast": b, "moment": mo, "inside": fills.is_some(), "fills": fj,
                        "margin": if mg.is_finite() { json!(mg) } else { Value::Null }}));
    }
    json!({"x_ref": x_ref, "tanks": info, "corners": corners, "points": pts})
}

pub fn equilibrium_polygon(d: &Design, doc: &Value, rho: f64, names: &[String], x_ref: Option<f64>) -> Result<Value, PluginError> {
    if names.is_empty() {
        return Err(invalid("condition", "the loading data has no conditions"));
    }
    let mut states = Vec::new();
    let mut empty = Vec::new();
    for n in names {
        let c = condition(doc, n)?;
        let mut masses = d.masses.clone();
        masses.extend(items_of(doc, c)?);
        states.push(state(n, &d.volumes, &masses, &fills_of(d, doc, c, rho, Some(100.0), true)?, rho)?);
        empty.push(state(n, &d.volumes, &masses, &fills_of(d, doc, c, rho, Some(100.0), false)?, rho)?);
    }
    let mut full = Vec::new();
    for t in doc["tanks"].as_array().into_iter().flatten() {
        if VARIABLE.contains(&kind_of(t).map_err(|e| invalid("tank", e))?.as_str()) {
            full.push(tank_fill(d, t, &json!(100.0), rho)?);
        }
    }
    let poly = polygon(&empty, &full, x_ref);
    let mut warnings: Vec<String> = Vec::new();
    if full.is_empty() {
        warnings.push("no trim or compensating tanks: the polygon is a point".into());
    }
    for p in poly["points"].as_array().into_iter().flatten() {
        if p["inside"] == false {
            warnings.push(format!("{}: the trim and compensating tanks cannot balance this condition", p["name"].as_str().unwrap_or("")));
        }
    }
    Ok(json!({"states": states, "polygon": poly, "warnings": warnings}))
}

// -- surface and diving ------------------------------------------------------------------------

fn centre(ms: &[Mass]) -> (f64, V3) {
    let m: f64 = ms.iter().map(|x| x.mass).sum();
    let mut c = [0.0; 3];
    for x in ms {
        for k in 0..3 {
            c[k] += x.mass * x.centre[k] / m;
        }
    }
    (m, c)
}

pub fn downflooding(doc: &Value) -> Vec<(String, V3)> {
    loading::downflooding(doc)
}

/// On the surface with the main tanks at `main` %: floating position, GM with the free surface,
/// the heights of the downflooding points and, with a roll, the heel at which each goes under.
pub fn surface(d: &Design, doc: &Value, name: &str, rho: f64, main: f64, roll: Option<f64>) -> Result<Value, PluginError> {
    let cond = condition(doc, name)?;
    let fills = fills_of(d, doc, cond, rho, Some(main), true)?;
    let mut own = d.masses.clone();
    own.extend(items_of(doc, cond)?);
    let mut all = own.clone();
    all.extend(tank_masses(&fills));
    let (m, g) = centre(&all);
    let vol: f64 = d.volumes.iter().map(|v| v.volume).sum();
    let fsm_t: f64 = fills.iter().map(|f| f.density * f.it).sum();
    let mut out = json!({"name": name, "main_pct": main, "mass": m, "centre_of_gravity": g, "submerged": m >= rho * vol, "fsm_t": fsm_t});
    if m >= rho * vol {
        let s = state(name, &d.volumes, &own, &fills, rho)?;
        out["gm"] = s["gb_roll"].clone();
        out["gm_solid"] = s["bg"].clone();
        return Ok(out);
    }
    let hull = hull_of(d, rho);
    let x_ref = (d.lo[0] + d.hi[0]) / 2.0;
    let fl = guarded(|| stab::equilibrium(&hull, m / 1000.0, g, Some(x_ref * 1e3), true))?;
    let gm = num(&fl["gmt"]);
    out["draft"] = fl["draft"].clone();
    out["heel"] = fl["heel"].clone();
    out["trim_angle"] = fl["trim_angle"].clone();
    out["gm_solid"] = json!(gm);
    out["gm"] = json!(gm - fsm_t / m);
    out["x_ref"] = json!(x_ref);
    let pts = downflooding(doc);
    if !pts.is_empty() {
        let mut h = serde_json::Map::new();
        for (k, p) in &pts {
            h.insert(k.clone(), json!(damage::height(&fl, x_ref, *p)));
        }
        out["heights"] = Value::Object(h);
        if let Some(r) = roll {
            let mut heels = vec![0.0];
            let mut a = 5.0;
            while a < r - 1e-9 {
                heels.push(a);
                a += 5.0;
            }
            heels.push(r);
            let gk = [g[0], g[1], g[2] + fsm_t / m];
            let c = guarded(|| stab::gz_curve(&hull, m / 1000.0, gk, &heels, &pts, Some(x_ref * 1e3), true, |_| {}))?;
            let mut fo = serde_json::Map::new();
            for (k, a) in c.flooding {
                fo.insert(k, match a { Some(a) if a <= r + 1e-9 => json!(a), _ => Value::Null });
            }
            out["flooding"] = Value::Object(fo);
            out["roll_deg"] = json!(r);
        }
    }
    Ok(out)
}

/// UW-72: GM on the surface, or effective BG under water, against the fill of the main tanks.
pub fn diving(d: &Design, doc: &Value, name: &str, rho: f64, steps: usize) -> Result<Value, PluginError> {
    let has_main = doc["tanks"].as_array().into_iter().flatten().any(|t| kind_of(t).is_ok_and(|k| k == "main"));
    if !has_main {
        return Err(invalid("tanks", "the loading data has no main ballast tanks (kind main)"));
    }
    let mut rows = Vec::new();
    let mut warnings: Vec<String> = Vec::new();
    for i in 0..=steps {
        let pct = 100.0 * i as f64 / steps as f64;
        match surface(d, doc, name, rho, pct, None) {
            Ok(r) => rows.push(json!({"main_pct": pct, "submerged": r["submerged"], "gm": r["gm"], "gm_solid": r["gm_solid"],
                                      "fsm_t": r["fsm_t"], "draft": r["draft"], "heel": r["heel"], "trim_angle": r["trim_angle"], "mass": r["mass"]})),
            Err(e) => {
                let msg = format!("{e:?}");
                warnings.push(format!("main tanks {pct} %: {msg}"));
                rows.push(json!({"main_pct": pct, "error": msg}));
            }
        }
    }
    let least = rows.iter().filter(|r| r["gm"].is_number()).min_by(|a, b| num(&a["gm"]).total_cmp(&num(&b["gm"]))).cloned();
    if let Some(l) = &least {
        if num(&l["gm"]) <= 0.0 {
            warnings.push(format!("GM is {:.4} m at {} % main tank fill: not stable", num(&l["gm"]), num(&l["main_pct"])));
        }
    }
    Ok(json!({"name": name, "rows": rows, "least": least, "warnings": warnings}))
}

// -- emergency ---------------------------------------------------------------------------------

fn event(name: &str, volumes: &[Volume], masses: &[Mass], rho: f64) -> Result<Value, PluginError> {
    let s = submerged(volumes, masses, rho, (f64::NEG_INFINITY, f64::INFINITY), 400.0).map_err(|e| invalid("design", e))?;
    let nf = |x: f64| if x.is_finite() { json!(x) } else { Value::Null };
    Ok(json!({"name": name, "net": s.net, "net_kg": s.net_kg, "net_pct": s.net_pct, "bg": s.bg, "heel": nf(s.heel),
              "trim": nf(s.trim), "goes_up": s.net > 0.0, "upright": s.stable}))
}

/// Drop weight and flooded compartments, under water. `flooded`: (name, m³, centroid m).
pub fn emergency(volumes: &[Volume], masses: &[Mass], rho: f64, drop: &[String], flooded: &[(String, f64, V3)]) -> Result<Value, PluginError> {
    let dv: Vec<Volume> = volumes.iter().filter(|v| !drop.contains(&v.name)).cloned().collect();
    let dm: Vec<Mass> = masses.iter().filter(|m| !drop.contains(&m.name)).cloned().collect();
    let mut out = json!({"intact": event("intact", volumes, masses, rho)?, "drop": null, "flooded": [], "events": []});
    if !drop.is_empty() {
        let mut e = event("drop weight released", &dv, &dm, rho)?;
        e["released_kg"] = json!(masses.iter().filter(|m| drop.contains(&m.name)).map(|m| m.mass).sum::<f64>());
        out["drop"] = e.clone();
        out["events"].as_array_mut().unwrap().push(e);
    }
    for (name, vol, c) in flooded {
        let water = Mass { name: format!("water in {name}"), source: "flooding".into(), mass: rho * vol, centre: *c };
        let mut m1 = masses.to_vec();
        m1.push(water.clone());
        let mut e = event(&format!("{name} flooded"), volumes, &m1, rho)?;
        e["water_kg"] = json!(rho * vol);
        let mut m2 = dm.clone();
        m2.push(water);
        let after = event(&format!("{name} flooded, drop weight released"), &dv, &m2, rho)?;
        e["after_drop"] = after.clone();
        out["flooded"].as_array_mut().unwrap().push(e.clone());
        out["events"].as_array_mut().unwrap().push(e);
        if !drop.is_empty() {
            out["events"].as_array_mut().unwrap().push(after);
        }
    }
    Ok(out)
}

/// The compartments of the loading data: (name, flooded volume μ·V m³, centroid m).
pub fn flooded_volumes(d: &Design, doc: &Value) -> Result<Vec<(String, f64, V3)>, PluginError> {
    let hull = hull_of(d, 1025.0);
    let mut out = Vec::new();
    for c in doc["compartments"].as_array().into_iter().flatten() {
        let name = c["name"].as_str().unwrap_or_default().to_string();
        let cp = host::checkpoint()?;
        let parts = damage::flood_parts(&hull, std::slice::from_ref(c));
        let parts = match parts {
            Ok(p) => p,
            Err(e) => {
                host::restore(&cp, false)?;
                return Err(e);
            }
        };
        let names: Vec<String> = parts.iter().map(|p| p.0.clone()).collect();
        let m = host::measure(&names)?;
        host::restore(&cp, false)?;
        let (mut vol, mut mom) = (0.0, [0.0; 3]);
        for (b, w) in &parts {
            // host::measure does not keep the order: find each body by name.
            let Some(mb) = m.iter().find(|x| &x.name == b) else { continue };
            let lost = if c["body"].as_str() == Some(b.as_str()) { -w } else { 1.0 - w } * mb.volume;
            if lost != 0.0 {
                vol += lost;
                let s = d.frame.to_ship(mb.center);
                for k in 0..3 {
                    mom[k] += lost * s[k];
                }
            }
        }
        if !(vol > 0.0) {
            return Err(invalid("compartments", format!("compartment {name}: no flooded volume (is it inside the buoyant hull?)")));
        }
        out.push((name, vol * 1e-9, [mom[0] / vol * 1e-3, mom[1] / vol * 1e-3, mom[2] / vol * 1e-3]));
    }
    Ok(out)
}

pub fn emergency_design(d: &Design, doc: &Value, name: &str, rho: f64) -> Result<Value, PluginError> {
    let cond = condition(doc, name)?;
    let fills = fills_of(d, doc, cond, rho, Some(100.0), true)?;
    let mut masses = d.masses.clone();
    masses.extend(items_of(doc, cond)?);
    masses.extend(tank_masses(&fills));
    let drop: Vec<String> = d.bodies.iter().filter(|b| b["role"] == "drop-weight").filter_map(|b| b["name"].as_str().map(String::from)).collect();
    let mut out = emergency(&d.volumes, &masses, rho, &drop, &flooded_volumes(d, doc)?)?;
    out["name"] = json!(name);
    out["warnings"] = json!(if drop.is_empty() { vec!["no body with role drop-weight"] } else { vec![] });
    Ok(out)
}

// -- criteria (UW-75, UW-76) -------------------------------------------------------------------

pub fn abs_gb_min(people: u32, cabin: f64, weight: f64, passenger: bool, alpha: f64) -> f64 {
    let w = if passenger { 72.5 } else { 79.5 };
    if people == 0 {
        return ABS_GB_MIN;
    }
    ABS_GB_MIN.max(0.1 * w * people as f64 * cabin / (weight * alpha.to_radians().tan()))
}

pub fn builtin_set(name: &str) -> Option<Value> {
    match name {
        "abs-submersible" => Some(json!({"name": "ABS UWVS 2025, submersibles (11/31.7, 11/31.9, 11/31.11)", "checks": [
            {"id": "11/31.9", "kind": "gb", "min": ABS_GB_MIN, "abs_people": true,
             "text": "BG under water, all conditions: at least the greater of 51 mm and n·w·N·d/(W·tan α)"},
            {"id": "11/31.11", "kind": "gb_emergency", "factor": 0.5,
             "text": "BG after a drop or flooding: at least one half of 11/31.9, not inverted"},
            {"id": "11/31.5 i)", "kind": "surface_flooded", "min": 0.0,
             "text": "largest floodable volume flooded and the drop weight gone: the craft goes up"},
            {"id": "11/31.7 coaming", "kind": "coaming", "min": ABS_COAMING,
             "text": "hatch coaming top above the water, upright on the surface: at least 2.5 ft (0.762 m)"},
            {"id": "11/31.7 roll", "kind": "roll", "text": "no hatch goes under at the roll of the design sea state (give roll_deg)"}]})),
        "abs-auv" => Some(json!({"name": "ABS UWVS 2025, AUV and HAUV (19/19, 19/21)", "checks": [
            {"id": "19/19 under water", "kind": "gb", "min": 0.0,
             "text": "stable under water with the maximum payload (BG more than 0; the rule gives no number)"},
            {"id": "19/19 surface", "kind": "gm_surface", "min": 0.0,
             "text": "stable on the surface with the maximum payload (GM more than 0; the rule gives no number)"},
            {"id": "19/21", "kind": "surface_after_drop", "min": 0.0,
             "text": "emergency surfacing system, or inherently positively buoyant"}]})),
        _ => None,
    }
}

pub const CHECK_KINDS: [&str; 7] = ["gb", "gb_emergency", "surface_after_drop", "surface_flooded", "gm_surface", "coaming", "roll"];

/// A criteria set: a built-in name or JSON text.
pub fn load_set(spec: &str) -> Result<Value, String> {
    let data = match builtin_set(spec.trim()) {
        Some(v) => v,
        None => serde_json::from_str::<Value>(spec).map_err(|e| format!("criteria: abs-submersible, abs-auv, or JSON text ({e})"))?,
    };
    let checks = data["checks"].as_array().filter(|c| !c.is_empty()).ok_or("a criteria set needs a list of checks")?;
    for c in checks {
        if !CHECK_KINDS.contains(&c["kind"].as_str().unwrap_or("")) {
            return Err(format!("check {}: kind {}; the kinds are {}", c["id"], c["kind"], CHECK_KINDS.join(", ")));
        }
    }
    Ok(data)
}

pub struct People {
    pub people: u32,
    pub cabin: f64,
    pub passenger: bool,
    pub alpha: f64,
    pub roll: Option<f64>,
}

/// Checks the results (keys `states`, `emergency`, `surface`; any can be missing). A check with no data is n/a.
pub fn assess(set: &Value, res: &Value, pp: &People) -> Value {
    let states = res["states"].as_array().cloned().unwrap_or_default();
    let em = &res["emergency"];
    let su = &res["surface"];
    let mut rows = Vec::new();
    let mut gb_req: Option<f64> = None;
    for c in set["checks"].as_array().into_iter().flatten() {
        let kind = c["kind"].as_str().unwrap_or("");
        let mut row = json!({"id": c["id"].as_str().unwrap_or(kind), "text": c["text"].as_str().unwrap_or(""), "kind": kind});
        let (mut value, mut req, mut ok): (Option<f64>, Option<f64>, Option<bool>) = (None, None, None);
        let min = c["min"].as_f64().unwrap_or(0.0);
        let pos = |v: f64, r: f64| if r == 0.0 { v > r } else { v >= r };
        match kind {
            "gb" if !states.is_empty() => {
                let gbm = |s: &Value| num(&s["gb_roll"]).min(num(&s["gb_pitch"]));
                let w = states.iter().min_by(|a, b| gbm(a).total_cmp(&gbm(b))).unwrap();
                let mut r = min;
                if c["abs_people"].as_bool().unwrap_or(false) && pp.people > 0 {
                    r = r.max(abs_gb_min(pp.people, pp.cabin, num(&w["mass"]), pp.passenger, pp.alpha));
                }
                gb_req = Some(r);
                value = Some(gbm(w));
                req = Some(r);
                ok = Some(if r > 0.0 { gbm(w) >= r } else { gbm(w) > 0.0 });
                row["condition"] = w["name"].clone();
            }
            "gb_emergency" if em["events"].as_array().is_some_and(|e| !e.is_empty()) => {
                let evs = em["events"].as_array().unwrap();
                let w = evs.iter().min_by(|a, b| num(&a["bg"]).total_cmp(&num(&b["bg"]))).unwrap();
                let r = c["factor"].as_f64().unwrap_or(0.5) * gb_req.unwrap_or(ABS_GB_MIN);
                value = Some(num(&w["bg"]));
                req = Some(r);
                ok = Some(num(&w["bg"]) >= r && num(&w["bg"]) > 0.0);
                row["condition"] = w["name"].clone();
            }
            "surface_after_drop" if em["drop"].is_object() => {
                let v = num(&em["drop"]["net_kg"]);
                value = Some(v);
                req = Some(min);
                ok = Some(pos(v, min));
            }
            "surface_flooded" if em["flooded"].as_array().is_some_and(|e| !e.is_empty()) => {
                let fl: Vec<&Value> = em["flooded"].as_array().unwrap().iter().map(|e| &e["after_drop"]).collect();
                let w = fl.iter().min_by(|a, b| num(&a["net_kg"]).total_cmp(&num(&b["net_kg"]))).unwrap();
                value = Some(num(&w["net_kg"]));
                req = Some(min);
                ok = Some(pos(num(&w["net_kg"]), min));
                row["condition"] = w["name"].clone();
            }
            "gm_surface" if su["gm"].is_number() => {
                value = Some(num(&su["gm"]));
                req = Some(min);
                ok = Some(pos(num(&su["gm"]), min));
            }
            "coaming" if su["heights"].as_object().is_some_and(|h| !h.is_empty()) => {
                let (k, v) = su["heights"].as_object().unwrap().iter().min_by(|a, b| num(a.1).total_cmp(&num(b.1))).unwrap();
                let r = c["min"].as_f64().unwrap_or(ABS_COAMING);
                value = Some(num(v));
                req = Some(r);
                ok = Some(num(v) >= r);
                row["condition"] = json!(k);
            }
            "roll" if su["flooding"].is_object() => {
                if let Some(r) = c["roll_deg"].as_f64().or(pp.roll) {
                    let angles: Vec<f64> = su["flooding"].as_object().unwrap().values().filter_map(|v| v.as_f64()).collect();
                    value = angles.iter().cloned().reduce(f64::min);
                    req = Some(r);
                    ok = Some(value.is_none_or(|a| a > r));
                    row["note"] = json!(if value.is_none() { "no point goes under" } else { "" });
                }
            }
            _ => {}
        }
        row["value"] = json!(value);
        row["required"] = json!(req);
        row["result"] = json!(match ok { None => "n/a", Some(true) => "pass", Some(false) => "FAIL" });
        rows.push(row);
    }
    let done: Vec<&Value> = rows.iter().filter(|r| r["result"] != "n/a").collect();
    let all_ok = !done.is_empty() && done.iter().all(|r| r["result"] == "pass");
    json!({"name": set["name"], "checks": rows, "ok": all_ok})
}
