//! Pressure housing checks (S6, UW-80 to UW-84): the port of `subshape.housing`. Classical
//! formulas; the ABS 2024 Section 6 criteria follow when the rule text is available.

use serde_json::{Value, json};

use crate::water::{G, MAX_DEPTH, Water};

pub const KINDS: [&str; 3] = ["cylinder", "sphere", "plate"];
pub const HOUSING_KEY: &str = "subshape.housing";
pub const WALL_KEY: &str = "subshape.wall_mm";
pub const FRAME_KEY: &str = "subshape.frame_spacing_mm";
pub const EDGE_KEY: &str = "subshape.edge";
pub const MATERIAL_KEY: &str = "subshape.material";
pub const YIELD_KEY: &str = "subshape.yield_mpa";
pub const E_KEY: &str = "subshape.e_gpa";
pub const NU_KEY: &str = "subshape.nu";
pub const SAFETY: f64 = 1.5;
pub const KNOCKDOWN: f64 = 0.2;

/// Typical properties (σy MPa, E GPa, ν).
pub const MATERIALS: [(&str, f64, f64, f64); 5] = [
    ("al6061-t6", 276.0, 68.9, 0.33),
    ("al7075-t6", 503.0, 71.7, 0.33),
    ("ss316", 205.0, 193.0, 0.30),
    ("ti-6al-4v", 880.0, 113.8, 0.342),
    ("pom", 65.0, 2.9, 0.35),
];

#[derive(Clone, Debug)]
pub struct Material {
    pub name: String,
    pub yield_pa: f64,
    pub e_pa: f64,
    pub nu: f64,
}

#[derive(Clone, Debug)]
pub struct Housing {
    pub name: String,
    pub kind: String,
    pub radius: f64,
    pub wall: f64,
    pub length: f64,
    pub bay: f64,
    pub edge: String,
    pub material: Material,
    pub measured: Vec<String>,
}

impl Housing {
    pub fn mean_radius(&self) -> f64 {
        self.radius - self.wall / 2.0
    }
}

fn text(props: &Value, k: &str) -> Option<String> {
    props[k].as_str().map(|x| x.trim().to_string()).filter(|x| !x.is_empty())
}

pub fn material(props: &Value, name: &str) -> Result<Material, String> {
    let key = text(props, MATERIAL_KEY).unwrap_or_default().to_lowercase();
    let base = MATERIALS.iter().find(|m| m.0 == key);
    if !key.is_empty() && key != "custom" && base.is_none() {
        let all: Vec<&str> = MATERIALS.iter().map(|m| m.0).collect();
        return Err(format!("{name}: {MATERIAL_KEY} must be one of {} or custom", all.join(", ")));
    }
    let mut vals = base.map(|m| [Some(m.1), Some(m.2), Some(m.3)]).unwrap_or([None, None, None]);
    for (i, k) in [YIELD_KEY, E_KEY, NU_KEY].iter().enumerate() {
        if let Some(t) = text(props, k) {
            vals[i] = Some(t.parse::<f64>().map_err(|_| format!("{name}: {k} must be a number"))?);
        }
    }
    let [Some(sy), Some(e), Some(nu)] = vals else {
        return Err(format!("{name}: give {MATERIAL_KEY} (a preset) or {YIELD_KEY}, {E_KEY} and {NU_KEY}"));
    };
    if !(sy > 0.0 && e > 0.0 && (0.0..0.5).contains(&nu)) {
        return Err(format!("{name}: yield and E must be above 0, and ν 0 to 0.5"));
    }
    Ok(Material { name: if key.is_empty() { "custom".into() } else { key }, yield_pa: sy * 1e6, e_pa: e * 1e9, nu })
}

fn mm(props: &Value, k: &str, name: &str) -> Result<Option<f64>, String> {
    match text(props, k) {
        None => Ok(None),
        Some(t) => {
            let v = t.parse::<f64>().map_err(|_| format!("{name}: {k} must be a number (mm)"))? * 1e-3;
            if v <= 0.0 {
                return Err(format!("{name}: {k} must be above 0"));
            }
            Ok(Some(v))
        }
    }
}

/// A housing from its box (m), volume (m³), area (m²) and properties (UW-84).
pub fn from_body(name: &str, kind: &str, lo: [f64; 3], hi: [f64; 3], volume: f64, area: f64, props: &Value)
    -> Result<(Housing, Vec<String>), String> {
    let mut warnings = vec![];
    let mut ext = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    ext.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut wall = mm(props, WALL_KEY, name)?;
    let mut measured: Vec<String> = vec![];
    let mat = material(props, name)?;
    let pi = std::f64::consts::PI;
    let h = match kind {
        "cylinder" => {
            let length = ext[2];
            let r = (ext[0] + ext[1]) / 4.0;
            if (ext[0] - ext[1]).abs() > 0.02 * ext[1] {
                warnings.push(format!("{name}: the two short sides differ ({:.1}, {:.1} mm): is it round?", ext[0] * 1e3, ext[1] * 1e3));
            }
            if wall.is_none() {
                let inner2 = r * r - volume / (pi * length);
                if inner2 <= 0.01 * r * r {
                    return Err(format!("{name}: the volume is too large for a tube; give {WALL_KEY}"));
                }
                let w = r - inner2.sqrt();
                measured.push("wall".into());
                let ri = r - w;
                let tube = 2.0 * pi * length * (r + ri) + 2.0 * pi * (r * r - ri * ri);
                if (tube - area).abs() > 0.03 * area {
                    warnings.push(format!("{name}: the body is not a plain open tube (area {area:.4} m², tube {tube:.4} m²); \
                                           the measured wall {:.2} mm may be wrong: give {WALL_KEY}", w * 1e3));
                }
                wall = Some(w);
            }
            measured.push("radius".into());
            measured.push("length".into());
            let bay = match mm(props, FRAME_KEY, name)? {
                Some(b) => b,
                None => {
                    measured.push("bay = length (no frames)".into());
                    length
                }
            };
            Housing { name: name.into(), kind: kind.into(), radius: r, wall: wall.unwrap(), length, bay, edge: "clamped".into(),
                      material: mat, measured }
        }
        "sphere" => {
            let r = (ext[0] + ext[1] + ext[2]) / 6.0;
            if ext[2] - ext[0] > 0.02 * ext[2] {
                warnings.push(format!("{name}: the box is not a cube: is it a sphere?"));
            }
            if wall.is_none() {
                let inner3 = r.powi(3) - 3.0 * volume / (4.0 * pi);
                if inner3 <= 0.001 * r.powi(3) {
                    return Err(format!("{name}: the volume is too large for a shell; give {WALL_KEY}"));
                }
                wall = Some(r - inner3.cbrt());
                measured.push("wall".into());
            }
            measured.push("radius".into());
            Housing { name: name.into(), kind: kind.into(), radius: r, wall: wall.unwrap(), length: 0.0, bay: 0.0, edge: "clamped".into(),
                      material: mat, measured }
        }
        "plate" => {
            let r = (ext[1] + ext[2]) / 4.0;
            if wall.is_none() {
                wall = Some(ext[0]);
                measured.push("thickness".into());
            }
            measured.push("radius".into());
            let edge = text(props, EDGE_KEY).unwrap_or("clamped".into()).to_lowercase();
            if edge != "clamped" && edge != "simple" {
                return Err(format!("{name}: {EDGE_KEY} must be clamped or simple"));
            }
            Housing { name: name.into(), kind: kind.into(), radius: r, wall: wall.unwrap(), length: 0.0, bay: 0.0, edge, material: mat, measured }
        }
        _ => return Err(format!("{name}: {HOUSING_KEY} must be one of {}", KINDS.join(", "))),
    };
    if !(h.wall > 0.0 && h.wall < h.radius) {
        return Err(format!("{name}: the wall must be above 0 and less than the radius"));
    }
    if kind != "plate" && h.wall / h.mean_radius() > 0.1 {
        warnings.push(format!("{name}: t/R = {:.3} is above 0.1: the thin-wall formulas are not exact", h.wall / h.mean_radius()));
    }
    Ok((h, warnings))
}

pub fn cylinder_yield(h: &Housing) -> f64 {
    h.material.yield_pa * h.wall / h.mean_radius()
}

pub fn long_cylinder_buckling(h: &Housing) -> f64 {
    let m = &h.material;
    m.e_pa / (4.0 * (1.0 - m.nu * m.nu)) * (h.wall / h.mean_radius()).powi(3)
}

pub fn cylinder_bay_buckling(h: &Housing) -> f64 {
    let m = &h.material;
    let d = 2.0 * h.mean_radius();
    let td = h.wall / d;
    let den = (1.0 - m.nu * m.nu).powf(0.75) * (h.bay / d - 0.45 * td.sqrt());
    if den <= 0.0 {
        return f64::INFINITY;
    }
    (2.42 * m.e_pa * td.powf(2.5) / den).max(long_cylinder_buckling(h))
}

pub fn sphere_yield(h: &Housing) -> f64 {
    2.0 * h.material.yield_pa * h.wall / h.mean_radius()
}

pub fn sphere_buckling(h: &Housing) -> f64 {
    let m = &h.material;
    2.0 * m.e_pa * (h.wall / h.mean_radius()).powi(2) / (3.0 * (1.0 - m.nu * m.nu)).sqrt()
}

pub fn plate_yield(h: &Housing) -> f64 {
    let m = &h.material;
    let k = if h.edge == "clamped" { 0.75 } else { 3.0 * (3.0 + m.nu) / 8.0 };
    m.yield_pa * h.wall * h.wall / (k * h.radius * h.radius)
}

/// m where the gauge pressure is `p` (Pa); None if below MAX_DEPTH. RK4 in 5 m steps, then
/// bisection in the last step.
pub fn depth_for(w: &Water, p: f64) -> Option<f64> {
    if p <= 0.0 {
        return Some(0.0);
    }
    let f = |q: f64| w.density_at_pressure(q) * G;
    let step = |p0: f64, h: f64| {
        let k1 = f(p0);
        let k2 = f(p0 + h * k1 / 2.0);
        let k3 = f(p0 + h * k2 / 2.0);
        let k4 = f(p0 + h * k3);
        p0 + h * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
    };
    let (mut z, mut pz) = (0.0, 0.0);
    let h = 5.0;
    while z < MAX_DEPTH - 1e-9 {
        let next = step(pz, h);
        if next >= p {
            let (mut lo, mut hi) = (0.0, h);
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if step(pz, mid) < p { lo = mid } else { hi = mid }
            }
            return Some(z + 0.5 * (lo + hi));
        }
        z += h;
        pz = next;
    }
    None
}

fn depth_json(d: Option<f64>) -> Value {
    d.map(|x| json!(x)).unwrap_or(Value::Null)
}

pub fn check(h: &Housing, w: &Water, depth: f64, safety: f64, knockdown: f64) -> Result<Value, String> {
    if safety < 1.0 {
        return Err("the safety factor must be 1 or more".into());
    }
    let mut modes: Vec<(String, f64)> = vec![];
    match h.kind.as_str() {
        "cylinder" => {
            modes.push(("shell yield (hoop stress)".into(), cylinder_yield(h)));
            modes.push(("buckling between frames (Windenburg-Trilling)".into(), cylinder_bay_buckling(h)));
        }
        "sphere" => {
            modes.push(("shell yield".into(), sphere_yield(h)));
            modes.push((format!("buckling (Zoelly × {knockdown})"), sphere_buckling(h) * knockdown));
        }
        _ => modes.push((format!("plate yield ({} edge)", h.edge), plate_yield(h))),
    }
    let (gov, p_min) = modes.iter().cloned().fold(("".to_string(), f64::INFINITY), |a, b| if b.1 < a.1 { b } else { a });
    let p_allow = p_min / safety;
    let p = w.at_depth(depth).0;
    let m = &h.material;
    Ok(json!({
        "name": h.name, "kind": h.kind,
        "housing": {"name": h.name, "kind": h.kind, "radius": h.radius, "wall": h.wall, "length": h.length, "bay": h.bay,
                    "edge": h.edge, "mean_radius": h.mean_radius(), "measured": h.measured,
                    "material": {"name": m.name, "yield_pa": m.yield_pa, "e_pa": m.e_pa, "nu": m.nu}},
        "modes": modes.iter().map(|(n, v)| json!({"mode": n, "pressure": v, "depth": depth_json(depth_for(w, *v))})).collect::<Vec<_>>(),
        "governing": gov, "collapse": p_min, "safety": safety, "allowable": p_allow,
        "allowable_depth": depth_json(depth_for(w, p_allow)), "depth": depth, "pressure": p,
        "margin": if p > 0.0 { json!(p_allow / p - 1.0) } else { Value::Null }, "ok": p <= p_allow,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn al() -> Material {
        Material { name: "al".into(), yield_pa: 276e6, e_pa: 68.9e9, nu: 0.33 }
    }

    #[test]
    fn cylinder_by_hand() {
        let h = Housing { name: "t".into(), kind: "cylinder".into(), radius: 0.05, wall: 0.005, length: 0.3, bay: 0.3,
                          edge: "clamped".into(), material: al(), measured: vec![] };
        let d: f64 = 0.095;
        let pc = 2.42 * 68.9e9 * (0.005 / d).powf(2.5) / ((1.0 - 0.33f64 * 0.33).powf(0.75) * (0.3 / d - 0.45 * (0.005 / d).sqrt()));
        assert!((cylinder_bay_buckling(&h) / pc - 1.0).abs() < 1e-12);
        assert!((cylinder_yield(&h) - 276e6 * 0.005 / 0.0475).abs() < 1e-3);
        let w = Water::seawater();
        let z = depth_for(&w, 2e6).unwrap();
        assert!((w.at_depth(z).0 / 2e6 - 1.0).abs() < 1e-6);
    }

    #[test]
    fn measure_tube() {
        let (ro, ri, l) = (0.05f64, 0.046f64, 0.3f64);
        let pi = std::f64::consts::PI;
        let v = pi * l * (ro * ro - ri * ri);
        let a = 2.0 * pi * l * (ro + ri) + 2.0 * pi * (ro * ro - ri * ri);
        let (h, w) = from_body("t", "cylinder", [0.0, -ro, -ro], [l, ro, ro], v, a,
                               &json!({"subshape.material": "al6061-t6"})).unwrap();
        assert!((h.wall - 0.004).abs() < 1e-12 && w.is_empty());
        assert_eq!(h.bay, l);
    }
}
