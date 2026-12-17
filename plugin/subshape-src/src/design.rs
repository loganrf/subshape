//! Read the design for the submerged analyses: roles, volumes and masses. The same rules as
//! `subshape.assembly` (Python): `subshape.role`, then `shipshape.role`; a component with no
//! role takes its parent's; a closed body with no role is `solid`.

use std::collections::BTreeMap;

use serde_json::{Map, Value, json};

use crate::craft::plugin::types::PluginError;
use crate::frame::Frame;
use crate::host::{call, num, v3};
use crate::hydro::{Mass, V3, Volume};
use crate::invalid;

pub const ROLE_KEYS: [&str; 2] = ["subshape.role", "shipshape.role"];
pub const MASS_KEY: &str = "shipshape.mass_kg";
pub const CG_KEY: &str = "shipshape.cg_mm";
pub const FOAM_K_KEY: &str = "subshape.foam_bulk_modulus_mpa";
pub const FOAM_UPTAKE_KEY: &str = "subshape.foam_uptake_pct";
pub const HOUSING_KEY: &str = "subshape.housing_mm3_per_mpa";
pub const CD_AREA_KEY: &str = "subshape.cd_area_m2";
pub const FIN_TC_KEY: &str = "subshape.fin_tc";
pub const FIN_CHORD_KEY: &str = "subshape.fin_chord_mm";
pub const THRUSTER_KEY: &str = "subshape.thruster";
pub const THRUST_AXIS_KEY: &str = "subshape.thrust_axis";
pub const REVERSE_KEY: &str = "subshape.reverse_pct";
/// The properties of a component that the body keeps (drag, fins, thrusters).
pub const DRAG_KEYS: [&str; 22] = [CD_AREA_KEY, FIN_TC_KEY, FIN_CHORD_KEY, THRUSTER_KEY, THRUST_AXIS_KEY, REVERSE_KEY,
                                  "subshape.housing", "subshape.wall_mm", "subshape.frame_spacing_mm", "subshape.edge",
                                  "subshape.material", "subshape.yield_mpa", "subshape.e_gpa", "subshape.nu",
                                  "subshape.frame_web_mm", "subshape.frame_depth_mm", "subshape.frame_side", "subshape.compartment_mm",
                                  "subshape.small_diameter_mm", "subshape.flange_mm", "subshape.crown_radius_mm",
                                  "subshape.knuckle_radius_mm"];

pub const ROLES: [&str; 10] = ["solid", "envelope", "foam", "opening", "mass-item", "thruster", "fin", "drop-weight", "tank", "ignore"];
const BUOYANT: [&str; 6] = ["solid", "envelope", "foam", "thruster", "fin", "drop-weight"];
const MATERIAL_MASS: [&str; 5] = ["solid", "foam", "thruster", "fin", "drop-weight"];
const DEFAULT_MATERIAL: &str = "Default";

fn trap(s: String) -> PluginError {
    PluginError::Trap(s)
}

/// The Subshape role of a property value (Shipshape roles are mapped), or None.
pub fn role(text: &str, at: &str) -> Result<Option<String>, String> {
    for r in text.split(',') {
        let r = r.trim().to_lowercase();
        if r.is_empty() {
            continue;
        }
        let r = match r.as_str() { "weight" | "appendage" => "solid".to_string(), "windage" => "ignore".to_string(), _ => r };
        if !ROLES.contains(&r.as_str()) {
            return Err(format!("{at}: unknown role {r}; the roles are {}", ROLES.join(", ")));
        }
        return Ok(Some(r));
    }
    Ok(None)
}

fn text_of(v: &Value) -> Option<String> {
    match v {
        Value::String(s) if !s.trim().is_empty() => Some(s.trim().to_string()),
        Value::Number(n) => Some(n.to_string()),
        _ => None,
    }
}

fn number(props: &Value, key: &str, at: &str) -> Result<Option<f64>, PluginError> {
    match text_of(&props[key]) {
        Some(t) => t.parse::<f64>().map(Some).map_err(|_| trap(format!("{at}, {key}: {t:?} is not a number"))),
        None => Ok(None),
    }
}

fn point(props: &Value, key: &str, at: &str) -> Result<Option<V3>, PluginError> {
    match text_of(&props[key]) {
        Some(t) => {
            let v: Vec<f64> = t.split(',').filter_map(|s| s.trim().parse().ok()).collect();
            if v.len() != 3 {
                return Err(trap(format!("{at}, {key}: give x,y,z in mm, not {t:?}")));
            }
            Ok(Some([v[0], v[1], v[2]]))
        }
        None => Ok(None),
    }
}

struct Part {
    name: String,
    parent: Option<i64>,
    bodies: Vec<String>,
    occurrences: Vec<Value>,
    role: Option<String>,
    props: Value,
}

pub struct Design {
    pub frame: Frame,
    pub bodies: Vec<Value>,
    pub volumes: Vec<Volume>,
    pub masses: Vec<Mass>,
    /// m, ship frame: [x, y, z] mins and maxes of the buoyant bodies.
    pub lo: V3,
    pub hi: V3,
    /// mm, model: the box of the buoyant bodies (for the note).
    pub model_lo: V3,
    pub model_hi: V3,
    pub warnings: Vec<String>,
}

impl Design {
    pub fn axis_z(&self) -> f64 {
        (self.lo[2] + self.hi[2]) / 2.0
    }

    pub fn to_json(&self) -> Value {
        json!({"bodies": self.bodies,
               "volumes": self.volumes.iter().map(|v| json!({"name": v.name, "role": v.role, "volume": v.volume, "centre": v.centre})).collect::<Vec<_>>(),
               "masses": self.masses.iter().map(|m| json!({"name": m.name, "source": m.source, "mass": m.mass, "centre": m.centre})).collect::<Vec<_>>(),
               "extents": {"x": [self.lo[0], self.hi[0]], "y": [self.lo[1], self.hi[1]], "z": [self.lo[2], self.hi[2]]},
               "warnings": self.warnings})
    }
}

fn effective(parts: &BTreeMap<i64, Part>, mut cid: i64) -> (Option<String>, Option<i64>) {
    for _ in 0..256 {
        let Some(p) = parts.get(&cid) else { break };
        if p.role.is_some() {
            return (p.role.clone(), Some(cid));
        }
        match p.parent { Some(q) => cid = q, None => break }
    }
    (None, None)
}

fn root(parts: &BTreeMap<i64, Part>) -> i64 {
    parts.iter().find(|(_, p)| p.parent.is_none()).map(|(id, _)| *id).unwrap_or(0)
}

type M4 = [[f64; 4]; 4];

fn eye() -> M4 {
    let mut m = [[0.0; 4]; 4];
    for (i, row) in m.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    m
}

fn mul(a: &M4, b: &M4) -> M4 {
    let mut c = [[0.0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = (0..4).map(|k| a[i][k] * b[k][j]).sum();
        }
    }
    c
}

/// The transform of an occurrence (column-major in the reply).
fn transform(occ: &Value) -> M4 {
    let Some(t) = occ["transform"].as_array().filter(|t| t.len() == 16 || t.len() == 4) else { return eye() };
    let flat: Vec<f64> = if t.len() == 16 { t.iter().map(num).collect() }
                         else { t.iter().flat_map(|r| r.as_array().into_iter().flatten().map(num).collect::<Vec<_>>()).collect() };
    if flat.len() != 16 {
        return eye();
    }
    let mut m = [[0.0; 4]; 4];
    for (i, row) in m.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            *x = flat[j * 4 + i];
        }
    }
    m
}

fn placement(parts: &BTreeMap<i64, Part>, cid: i64, path: &str) -> M4 {
    let occs: BTreeMap<String, Value> = parts.values().flat_map(|p| p.occurrences.iter())
        .filter_map(|o| o["name"].as_str().map(|n| (n.to_string(), o.clone()))).collect();
    let mut m = eye();
    if !path.is_empty() {
        for name in path.split('/') {
            if let Some(o) = occs.get(name) {
                m = mul(&m, &transform(o));
            }
        }
        return m;
    }
    let r = root(parts);
    let mut chain = vec![];
    let mut c = cid;
    for _ in 0..256 {
        if c == r {
            break;
        }
        let Some(occ) = parts.get(&c).and_then(|p| p.occurrences.first()) else { break };
        chain.push(occ.clone());
        c = occ["parent"].as_i64().unwrap_or(r);
    }
    for occ in chain.iter().rev() {
        m = mul(&m, &transform(occ));
    }
    m
}

fn apply(m: &M4, p: V3) -> V3 {
    let mut out = [0.0; 3];
    for (i, o) in out.iter_mut().enumerate() {
        *o = m[i][0] * p[0] + m[i][1] * p[1] + m[i][2] * p[2] + m[i][3];
    }
    out
}

/// The name split as "base (path)", when the path is a chain of occurrences.
fn suffix(name: &str) -> Option<(String, String)> {
    let open = name.rfind(" (")?;
    if !name.ends_with(')') {
        return None;
    }
    let path = &name[open + 2..name.len() - 1];
    if path.contains('(') || path.contains(')') {
        return None;
    }
    Some((name[..open].to_string(), path.to_string()))
}

/// Reads the design. `frame`: None for the frame from the extents of the buoyant bodies (x from the
/// aft end, y from the model's y = 0, z from the lowest point; model +X forward, +Z up).
pub fn read(frame: Option<Frame>) -> Result<Design, PluginError> {
    let lst = call("component.list", json!({"compact": true, "bodies": true}))?;
    let mut parts: BTreeMap<i64, Part> = BTreeMap::new();
    for c in lst["components"].as_array().into_iter().flatten() {
        let id = c["id"].as_i64().unwrap_or(0);
        let md = call("component.metadata", json!({"component": id}))?;
        let props = md["properties"].clone();
        let name = c["name"].as_str().unwrap_or_default().to_string();
        let mut r = None;
        for k in ROLE_KEYS {
            if let Some(t) = text_of(&props[k]) {
                r = role(&t, &format!("component {name}")).map_err(trap)?;
                break;
            }
        }
        parts.insert(id, Part {
            name, parent: c["parent"].as_i64(),
            bodies: c["bodies"].as_array().into_iter().flatten().filter_map(|b| b.as_str().map(str::to_string)).collect(),
            occurrences: c["occurrences"].as_array().cloned().unwrap_or_default(),
            role: r, props,
        });
    }
    let raw = call("inspect.measure", json!({}))?;
    if let Some(missing) = raw["unmeasured_bodies"].as_array().filter(|a| !a.is_empty()) {
        return Err(trap(format!("SolidCraft could not measure {missing:?}")));
    }
    let measured: Vec<Value> = raw["bodies"].as_array().cloned().unwrap_or_default();
    let owner: BTreeMap<String, i64> = parts.iter().flat_map(|(id, p)| p.bodies.iter().map(move |b| (b.clone(), *id))).collect();
    let occ_comp: BTreeMap<String, i64> = parts.iter().flat_map(|(id, p)| p.occurrences.iter()
        .filter_map(move |o| o["name"].as_str().map(|n| (n.to_string(), *id)))).collect();
    let rt = root(&parts);
    let mut warnings = vec![];
    // (name, component id, placement path, role, closed, body json)
    let mut refs: Vec<(String, i64, String, String, bool, Value)> = vec![];
    for b in &measured {
        let name = b["name"].as_str().unwrap_or_default().to_string();
        let closed = b["closed"].as_bool().unwrap_or(false);
        let (cid, path) = match suffix(&name) {
            Some((_, path)) if path.split('/').all(|s| occ_comp.contains_key(s)) => {
                (occ_comp[path.split('/').next_back().unwrap_or_default()], path)
            }
            _ => (*owner.get(&name).unwrap_or(&rt), String::new()),
        };
        let r = match effective(&parts, cid).0 {
            Some(r) => r,
            None if closed => {
                warnings.push(format!("{name}: no role (in {}); taken as solid", parts[&cid].name));
                "solid".into()
            }
            None => {
                warnings.push(format!("{name}: an open body with no role; not used"));
                "ignore".into()
            }
        };
        refs.push((name, cid, path, r, closed, b.clone()));
    }
    let buoyant: Vec<&(String, i64, String, String, bool, Value)> =
        refs.iter().filter(|r| r.4 && BUOYANT.contains(&r.3.as_str())).collect();
    if buoyant.is_empty() {
        return Err(invalid("design", "the design has no closed body with buoyancy: give it the role solid, envelope or foam (entry Sub role)"));
    }
    let mut mlo = [f64::INFINITY; 3];
    let mut mhi = [f64::NEG_INFINITY; 3];
    for r in &buoyant {
        let (lo, hi) = (v3(&r.5["bbox"]["min"]), v3(&r.5["bbox"]["max"]));
        for k in 0..3 {
            mlo[k] = mlo[k].min(lo[k]);
            mhi[k] = mhi[k].max(hi[k]);
        }
    }
    let frame = match frame {
        Some(f) => f,
        None => Frame::new([mlo[0], 0.0, mlo[2]], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]).map_err(trap)?,
    };
    let ship = |p: V3| -> V3 { let s = frame.to_ship(p); [s[0] * 1e-3, s[1] * 1e-3, s[2] * 1e-3] };

    let mut volumes = vec![];
    let mut masses = vec![];
    let mut items: BTreeMap<(i64, String), Vec<usize>> = BTreeMap::new();
    for (i, (name, cid, path, r, closed, b)) in refs.iter().enumerate() {
        if r == "mass-item" {
            let setter = effective(&parts, *cid).1.unwrap_or(*cid);
            items.entry((setter, path.clone())).or_default().push(i);
            continue;
        }
        if r == "ignore" || r == "tank" {
            continue;
        }
        if !closed {
            warnings.push(format!("{name}: an open body has no volume; not used"));
            continue;
        }
        let comp = &parts[&effective(&parts, *cid).1.unwrap_or(*cid)];
        let at = comp.name.clone();
        let v = num(&b["volume_mm3"]) * 1e-9;
        let c = ship(v3(&b["center_of_mass"]));
        if r == "opening" {
            volumes.push(Volume::rigid(name, r, -v, c));
            continue;
        }
        let mut vol = Volume::rigid(name, r, v, c);
        if r == "foam" {
            vol.bulk_modulus = number(&comp.props, FOAM_K_KEY, &at)?.map(|k| k * 1e6);
            vol.uptake_pct = number(&comp.props, FOAM_UPTAKE_KEY, &at)?;
            if vol.bulk_modulus.is_none() {
                warnings.push(format!("{name}: foam with no {FOAM_K_KEY}; taken as rigid"));
            }
        }
        if r == "envelope" {
            vol.compliance = number(&comp.props, HOUSING_KEY, &at)?.map(|c| c * 1e-9 / 1e6);
        }
        volumes.push(vol);
        if MATERIAL_MASS.contains(&r.as_str()) {
            let material = b["material"].as_str().unwrap_or(DEFAULT_MATERIAL).to_string();
            let mass = b["mass_g"].as_f64().unwrap_or(0.0) * 1e-3;
            if material == DEFAULT_MATERIAL {
                warnings.push(format!("{name}: no material (SolidCraft's Default, {} g/cm³)", b["density_g_cm3"]));
            }
            if mass > 0.0 {
                masses.push(Mass { name: name.clone(), source: format!("material {material}"), mass, centre: c });
            } else {
                warnings.push(format!("{name}: no measured mass"));
            }
        }
    }
    for ((cid, path), members) in &items {
        let p = &parts[cid];
        let label = if path.is_empty() { p.name.clone() } else { format!("{} ({path})", p.name) };
        let mass = number(&p.props, MASS_KEY, &p.name)?;
        let cg = point(&p.props, CG_KEY, &p.name)?;
        let Some(mass) = mass else {
            warnings.push(format!("{label}: mass-item with no {MASS_KEY}; the material mass is used"));
            for &i in members {
                let b = &refs[i].5;
                let mg = b["mass_g"].as_f64().unwrap_or(0.0) * 1e-3;
                if mg > 0.0 {
                    masses.push(Mass { name: refs[i].0.clone(), source: "material".into(), mass: mg, centre: ship(v3(&b["center_of_mass"])) });
                }
            }
            continue;
        };
        let world = match cg {
            Some(cg) => apply(&placement(&parts, *cid, path), cg),
            None => {
                let vols: Vec<(f64, V3)> = members.iter().map(|&i| (num(&refs[i].5["volume_mm3"]), v3(&refs[i].5["center_of_mass"])))
                    .filter(|(v, _)| *v > 0.0).collect();
                let tot: f64 = vols.iter().map(|(v, _)| v).sum();
                if tot <= 0.0 {
                    warnings.push(format!("{label}: mass-item with no closed body and no {CG_KEY}; not used"));
                    continue;
                }
                let mut w = [0.0; 3];
                for (v, c) in &vols {
                    for k in 0..3 {
                        w[k] += v * c[k] / tot;
                    }
                }
                w
            }
        };
        masses.push(Mass { name: label, source: "mass-item".into(), mass, centre: ship(world) });
    }
    for (id, p) in &parts {
        if p.role.as_deref() == Some("mass-item") && !items.keys().any(|k| k.0 == *id) {
            let (mass, cg) = (number(&p.props, MASS_KEY, &p.name)?, point(&p.props, CG_KEY, &p.name)?);
            match (mass, cg) {
                (Some(m), Some(cg)) => masses.push(Mass { name: p.name.clone(), source: "mass-item".into(), mass: m,
                                                          centre: ship(apply(&placement(&parts, *id, ""), cg)) }),
                _ => warnings.push(format!("{}: mass-item with no body needs {MASS_KEY} and {CG_KEY}; not used", p.name)),
            }
        }
    }
    let corners: Vec<V3> = (0..8).map(|i| [if i & 1 == 0 { mlo[0] } else { mhi[0] }, if i & 2 == 0 { mlo[1] } else { mhi[1] },
                                            if i & 4 == 0 { mlo[2] } else { mhi[2] }]).map(&ship).collect();
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for c in &corners {
        for k in 0..3 {
            lo[k] = lo[k].min(c[k]);
            hi[k] = hi[k].max(c[k]);
        }
    }
    let bodies = refs.iter().map(|r| {
        let (bl, bh) = (v3(&r.5["bbox"]["min"]), v3(&r.5["bbox"]["max"]));
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for i in 0..8 {
            let c = ship([if i & 1 == 0 { bl[0] } else { bh[0] }, if i & 2 == 0 { bl[1] } else { bh[1] },
                          if i & 4 == 0 { bl[2] } else { bh[2] }]);
            for k in 0..3 {
                lo[k] = lo[k].min(c[k]);
                hi[k] = hi[k].max(c[k]);
            }
        }
        let props = &parts[&effective(&parts, r.1).1.unwrap_or(r.1)].props;
        let drag: serde_json::Map<String, Value> = DRAG_KEYS.iter()
            .filter_map(|k| text_of(&props[*k]).map(|v| (k.to_string(), Value::String(v)))).collect();
        json!({"name": r.0, "component": parts[&r.1].name, "role": r.3, "closed": r.4,
               "area": num(&r.5["area_mm2"]) * 1e-6, "lo": lo, "hi": hi, "props": drag})
    }).collect();
    Ok(Design { frame, bodies, volumes, masses, lo, hi, model_lo: mlo, model_hi: mhi, warnings })
}

/// Sets the role and the Subshape properties of a component (entry `sub-role`). An empty value
/// takes the property out; a value left out keeps it.
pub fn set_role(component: &str, role_text: &str, extra: &[(&str, Option<String>)]) -> Result<Value, PluginError> {
    let r = role(role_text, "role").map_err(|e| invalid("role", e))?;
    let md = call("component.metadata", json!({"component": component}))?;
    let mut props: Map<String, Value> = md["properties"].as_object().cloned().unwrap_or_default();
    match r {
        Some(r) => { props.insert(ROLE_KEYS[0].into(), json!(r)); }
        None => { props.remove(ROLE_KEYS[0]); }
    }
    for (key, value) in extra {
        match value.as_deref().map(str::trim) {
            None => {}
            Some("") => { props.remove(*key); }
            Some(v) => { props.insert((*key).into(), json!(v)); }
        }
    }
    // SolidCraft refuses an empty property map: an empty role is "no role" to the reader.
    let send = if props.is_empty() { json!({ROLE_KEYS[0]: ""}) } else { Value::Object(props.clone()) };
    call("component.metadata.set", json!({"component": md["component"], "properties": send}))?;
    Ok(json!({"component": md["name"], "properties": props}))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roles_map() {
        assert_eq!(role("weight", "x").unwrap().as_deref(), Some("solid"));
        assert_eq!(role("envelope,weight", "x").unwrap().as_deref(), Some("envelope"));
        assert_eq!(role("  ", "x").unwrap(), None);
        assert!(role("ballast", "x").is_err());
    }

    #[test]
    fn suffix_split() {
        assert_eq!(suffix("Fin (A:1/B:2)"), Some(("Fin".into(), "A:1/B:2".into())));
        assert_eq!(suffix("Fin"), None);
    }
}
