//! Pressure housing checks (S6, UW-80 to UW-84): the port of `subshape.housing`. Cylinders, cones,
//! spheres and dished heads by ABS 2025 Section 6 (6/9, 6/10, 6/11); flat plates by plate formulas
//! with a safety factor.

use serde_json::{Value, json};

use crate::water::{G, MAX_DEPTH, Water};

pub const KINDS: [&str; 7] = ["cylinder", "cone", "sphere", "hemisphere", "ellipsoidal", "torispherical", "plate"];
pub const HEADS: [&str; 3] = ["hemisphere", "ellipsoidal", "torispherical"];
pub const HOUSING_KEY: &str = "subshape.housing";
pub const WALL_KEY: &str = "subshape.wall_mm";
pub const FRAME_KEY: &str = "subshape.frame_spacing_mm";
pub const EDGE_KEY: &str = "subshape.edge";
pub const MATERIAL_KEY: &str = "subshape.material";
pub const YIELD_KEY: &str = "subshape.yield_mpa";
pub const E_KEY: &str = "subshape.e_gpa";
pub const NU_KEY: &str = "subshape.nu";
pub const WEB_KEY: &str = "subshape.frame_web_mm";
pub const DEPTH_KEY: &str = "subshape.frame_depth_mm";
pub const SIDE_KEY: &str = "subshape.frame_side";
pub const LC_KEY: &str = "subshape.compartment_mm";
pub const SMALL_KEY: &str = "subshape.small_diameter_mm";
pub const FLANGE_KEY: &str = "subshape.flange_mm";
pub const CROWN_KEY: &str = "subshape.crown_radius_mm";
pub const KNUCKLE_KEY: &str = "subshape.knuckle_radius_mm";
pub const SAFETY: f64 = 1.5;

/// Typical properties (σy MPa, E GPa, ν).
pub const MATERIALS: [(&str, f64, f64, f64); 5] = [
    ("al6061-t6", 276.0, 68.9, 0.33),
    ("al7075-t6", 503.0, 71.7, 0.33),
    ("ss316", 205.0, 193.0, 0.30),
    ("ti-6al-4v", 880.0, 113.8, 0.342),
    ("pom", 65.0, 2.9, 0.35),
];

#[derive(Clone, Debug, Default)]
pub struct Material {
    pub name: String,
    pub yield_pa: f64,
    pub e_pa: f64,
    pub nu: f64,
}

#[derive(Clone, Debug, Default)]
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
    /// Flat-bar ring frames: (spacing, web, depth) m and internal (true) or external.
    pub frame: Option<(f64, f64, f64, bool)>,
    pub compartment: f64,
    /// Outer radius at the small end (cone).
    pub small_radius: f64,
    /// Outer height of a head, flange included; straight flange ℓ_h; crown and knuckle radii.
    pub height: f64,
    pub flange: f64,
    pub crown: f64,
    pub knuckle: f64,
}

impl Housing {
    pub fn mean_radius(&self) -> f64 {
        if self.kind == "cone" {
            return self.radius - self.wall / (2.0 * self.alpha().cos());
        }
        self.radius - self.wall / 2.0
    }

    /// Half-apex angle of a cone (rad).
    pub fn alpha(&self) -> f64 {
        if self.kind == "cone" { (self.radius - self.small_radius).atan2(self.length) } else { 0.0 }
    }

    /// Mean radius of a cone at `x` (m) from the small end.
    pub fn cone_mean(&self, x: f64) -> f64 {
        let ro = self.small_radius + (self.radius - self.small_radius) * x / self.length;
        ro - self.wall / (2.0 * self.alpha().cos())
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

type Frame = (f64, f64, f64, bool);

/// Ring frames of a cylinder or a cone: (bay, frame, L_c).
fn frames(props: &Value, name: &str, length: f64, warnings: &mut Vec<String>, measured: &mut Vec<String>)
    -> Result<(f64, Option<Frame>, f64), String> {
    let spacing = mm(props, FRAME_KEY, name)?;
    let (web, depth) = (mm(props, WEB_KEY, name)?, mm(props, DEPTH_KEY, name)?);
    let mut frame = None;
    let bay = match spacing {
        Some(b) => b,
        None => {
            measured.push("bay = length (no frames)".into());
            length
        }
    };
    match (spacing, web, depth) {
        (None, w, d) => {
            if w.is_some() || d.is_some() {
                warnings.push(format!("{name}: {WEB_KEY} and {DEPTH_KEY} need {FRAME_KEY}: no frames are used"));
            }
        }
        (Some(b), Some(w), Some(d)) => {
            let side = text(props, SIDE_KEY).unwrap_or("internal".into()).to_lowercase();
            if side != "internal" && side != "external" {
                return Err(format!("{name}: {SIDE_KEY} must be internal or external"));
            }
            if w >= b {
                return Err(format!("{name}: the frame web must be less than the frame spacing"));
            }
            frame = Some((b, w, d, side == "internal"));
        }
        (Some(_), _, _) => warnings.push(format!("{name}: frames need {WEB_KEY} and {DEPTH_KEY}; the frames are taken as heavy \
                                                  supports (L_c = {FRAME_KEY})")),
    }
    let lc = match mm(props, LC_KEY, name)? {
        Some(x) => x,
        None => if frame.is_none() && spacing.is_some() { bay } else { length },
    };
    Ok((bay, frame, lc))
}

/// (outer diameter, axial length) of a round body: the two sides of the box that agree best are
/// the diameter; the third side is along the axis.
fn round_box(name: &str, lo: [f64; 3], hi: [f64; 3], warnings: &mut Vec<String>) -> (f64, f64) {
    let s = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    let k = (0..3).min_by(|&a, &b| {
        let da = (s[(a + 1) % 3] - s[(a + 2) % 3]).abs();
        let db = (s[(b + 1) % 3] - s[(b + 2) % 3]).abs();
        da.partial_cmp(&db).unwrap()
    }).unwrap();
    let (a, b) = (s[(k + 1) % 3], s[(k + 2) % 3]);
    if (a - b).abs() > 0.02 * a.max(b) {
        warnings.push(format!("{name}: the two sides across the axis differ ({:.1}, {:.1} mm): is it round?", a * 1e3, b * 1e3));
    }
    ((a + b) / 2.0, s[k])
}

/// The wall t (0 < t < t_max) at which `shell(t)` (m³, grows with t) is `volume`.
fn wall_from(name: &str, volume: f64, shell: impl Fn(f64) -> f64, t_max: f64) -> Result<f64, String> {
    if !(0.0 < volume && volume < shell(t_max)) {
        return Err(format!("{name}: the volume does not fit a shell of this shape; give {WALL_KEY}"));
    }
    let (mut lo, mut hi) = (0.0, t_max);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if shell(mid) < volume { lo = mid } else { hi = mid }
    }
    Ok(0.5 * (lo + hi))
}

#[allow(clippy::too_many_arguments)]
fn cone(name: &str, lo: [f64; 3], hi: [f64; 3], volume: f64, props: &Value, wall: Option<f64>, mat: Material,
        warnings: &mut Vec<String>) -> Result<Housing, String> {
    let (d2, length) = round_box(name, lo, hi, warnings);
    let small = mm(props, SMALL_KEY, name)?
        .ok_or_else(|| format!("{name}: a cone needs {SMALL_KEY} (outer diameter at the small end)"))?;
    let (r1, r2) = (small / 2.0, d2 / 2.0);
    if !(0.0 < r1 && r1 < r2) {
        return Err(format!("{name}: {SMALL_KEY} must be less than the large-end diameter ({:.1} mm)", d2 * 1e3));
    }
    let mut measured: Vec<String> = vec!["large radius".into(), "length".into()];
    let ca = (r2 - r1).atan2(length).cos();
    let pi = std::f64::consts::PI;
    let wall = match wall {
        Some(w) => w,
        None => {
            let shell = |t: f64| {
                let w = t / ca;
                pi * length / 3.0 * (r2 * r2 + r1 * r2 + r1 * r1 - ((r2 - w).powi(2) + (r2 - w) * (r1 - w) + (r1 - w).powi(2)))
            };
            measured.push("wall".into());
            wall_from(name, volume, shell, 0.999 * r1 * ca)?
        }
    };
    let (bay, frame, lc) = frames(props, name, length, warnings, &mut measured)?;
    Ok(Housing { name: name.into(), kind: "cone".into(), radius: r2, wall, length, bay, edge: "clamped".into(), material: mat,
                 measured, frame, compartment: lc, small_radius: r1, ..Default::default() })
}

#[allow(clippy::too_many_arguments)]
fn head(name: &str, kind: &str, lo: [f64; 3], hi: [f64; 3], volume: f64, props: &Value, wall: Option<f64>, mat: Material,
        warnings: &mut Vec<String>) -> Result<Housing, String> {
    let (d, height) = round_box(name, lo, hi, warnings);
    let ro = d / 2.0;
    let mut measured: Vec<String> = vec!["radius".into(), "height".into()];
    let flange = match mm(props, FLANGE_KEY, name)? {
        Some(f) => f,
        None if kind == "hemisphere" => {
            measured.push("flange = height − radius".into());
            (height - ro).max(0.0)
        }
        None => 0.0,
    };
    let dome = height - flange;
    if dome <= 0.0 {
        return Err(format!("{name}: {FLANGE_KEY} must be less than the height of the head ({:.1} mm)", height * 1e3));
    }
    let (mut crown, mut knuckle) = (0.0, 0.0);
    if kind == "torispherical" {
        let (Some(c), Some(k)) = (mm(props, CROWN_KEY, name)?, mm(props, KNUCKLE_KEY, name)?) else {
            return Err(format!("{name}: a torispherical head needs {CROWN_KEY} and {KNUCKLE_KEY}"));
        };
        (crown, knuckle) = (c, k);
        if wall.is_none() {
            return Err(format!("{name}: give {WALL_KEY} for a torispherical head"));
        }
    }
    let pi = std::f64::consts::PI;
    let wall = match wall {
        Some(w) => w,
        None => {
            let hemi = kind == "hemisphere";
            let shell = |t: f64| {
                let band = pi * flange * (ro * ro - (ro - t).powi(2));
                if hemi {
                    2.0 / 3.0 * pi * (ro.powi(3) - (ro - t).powi(3)) + band
                } else {
                    2.0 / 3.0 * pi * (ro * ro * dome - (ro - t).powi(2) * (dome - t)) + band
                }
            };
            measured.push("wall".into());
            wall_from(name, volume, shell, 0.999 * ro.min(dome))?
        }
    };
    if kind == "hemisphere" && (dome - ro).abs() > 0.02 * ro {
        warnings.push(format!("{name}: the dome height {:.1} mm is not the radius {:.1} mm: is it a hemisphere?", dome * 1e3, ro * 1e3));
    }
    Ok(Housing { name: name.into(), kind: kind.into(), radius: ro, wall, edge: "clamped".into(), material: mat, measured,
                 height, flange, crown, knuckle, ..Default::default() })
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
            let (bay, frame, lc) = frames(props, name, length, &mut warnings, &mut measured)?;
            Housing { name: name.into(), kind: kind.into(), radius: r, wall: wall.unwrap(), length, bay, edge: "clamped".into(),
                      material: mat, measured, frame, compartment: lc, ..Default::default() }
        }
        "cone" => cone(name, lo, hi, volume, props, wall, mat, &mut warnings)?,
        k if HEADS.contains(&k) => head(name, k, lo, hi, volume, props, wall, mat, &mut warnings)?,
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
                      material: mat, measured, frame: None, compartment: 0.0, ..Default::default() }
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
            Housing { name: name.into(), kind: kind.into(), radius: r, wall: wall.unwrap(), length: 0.0, bay: 0.0, edge, material: mat, measured,
                      frame: None, compartment: 0.0, ..Default::default() }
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

// -- ABS 2025 Section 6 ---------------------------------------------------------------------------

/// 6/8.7: (θ, N, G, H).
pub fn shell_parameters(r: f64, t: f64, length: f64, nu: f64) -> (f64, f64, f64, f64) {
    let m = length / (r * t).sqrt();
    let th = (3.0 * (1.0 - nu * nu)).powf(0.25) * m;
    let q = th / 2.0;
    if q > 30.0 {
        return (th, 1.0, 0.0, 1.0);
    }
    let den = (2.0 * q).sinh() + (2.0 * q).sin();
    (th, ((2.0 * q).cosh() - (2.0 * q).cos()) / den,
     2.0 * (q.sinh() * q.cos() + q.cosh() * q.sin()) / den,
     ((2.0 * q).sinh() - (2.0 * q).sin()) / den)
}

pub struct FrameSection {
    pub a_s: f64,
    pub rs: f64,
    pub rf: f64,
    pub zbar: f64,
    pub iz: f64,
    pub le: f64,
    pub i: f64,
    pub c: f64,
    pub a: f64,
}

pub fn frame_section(h: &Housing) -> Option<FrameSection> {
    let f = h.frame?;
    let (r, t) = (h.mean_radius(), h.wall);
    Some(frame_at(f, r, t, (1.5 * (r * t).sqrt()).min(0.75 * f.0)))
}

/// `frame_section` of the frame `f` on a shell of mean radius `r` and wall `t`, with the
/// effective shell length `le`.
pub fn frame_at(f: Frame, r: f64, t: f64, le: f64) -> FrameSection {
    let (_, tw, hd, internal) = f;
    let a_s = tw * hd;
    let sgn = if internal { -1.0 } else { 1.0 };
    let d = t / 2.0 + hd / 2.0;
    let a_sh = le * t;
    let yc = a_s * d / (a_s + a_sh);
    let i = le * t.powi(3) / 12.0 + a_sh * yc * yc + tw * hd.powi(3) / 12.0 + a_s * (d - yc).powi(2);
    let rs = r + sgn * d;
    FrameSection { a_s, rs, rf: r + sgn * (t / 2.0 + hd), zbar: hd / 2.0, iz: hd * tw.powi(3) / 12.0, le, i,
                   c: d + hd / 2.0 - yc, a: if internal { a_s * r / rs } else { a_s * (r / rs).powi(2) } }
}

fn pc(pm: f64, py: f64) -> f64 {
    let k = pm / py;
    if k <= 1.0 { pm / 2.0 } else if k <= 3.0 { py * (1.0 - py / (2.0 * pm)) } else { 5.0 / 6.0 * py }
}

fn pm_of(e: f64, nu: f64, r: f64, t: f64, l: f64) -> f64 {
    2.42 * e * (t / (2.0 * r)).powf(2.5) / ((1.0 - nu * nu).powf(0.75) * (l / (2.0 * r) - 0.45 * (t / (2.0 * r)).sqrt()))
}

/// 6/9.13: (P_n, n).
pub fn overall_buckling(h: &Housing, i_comb: f64) -> (f64, u32) {
    let (m, r, t) = (&h.material, h.mean_radius(), h.wall);
    let lam = std::f64::consts::PI * r / h.compartment;
    let l = h.frame.map(|f| f.0).unwrap_or(h.bay);
    let mut best = (f64::INFINITY, 2);
    for n in 2..=30u32 {
        let nf = n as f64;
        let a2 = nf * nf - 1.0;
        let a1 = lam.powi(4) / ((a2 + lam * lam / 2.0) * (nf * nf + lam * lam).powi(2));
        let pn = m.e_pa * t / r * a1 + m.e_pa * i_comb * a2 / (l * r.powi(3));
        if pn < best.0 {
            best = (pn, n);
        }
    }
    best
}

fn solve_pt(sy: f64, pyf: f64, k: f64, pn: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, pyf.min(pn) * (1.0 - 1e-12));
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid * sy / pyf + k * mid / (pn - mid) < sy { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

fn mode(name: &str, clause: &str, limit: f64, eta: f64, extra: Value) -> Value {
    let mut v = json!({"mode": name, "clause": clause, "limit": limit, "eta": eta});
    if let (Some(a), Some(b)) = (v.as_object_mut(), extra.as_object()) {
        for (k, x) in b {
            a.insert(k.clone(), x.clone());
        }
    }
    v
}

pub fn abs_cylinder(h: &Housing, p_design: f64) -> (Vec<Value>, Vec<Value>) {
    let (m, r, t) = (&h.material, h.mean_radius(), h.wall);
    let (sy, e, nu) = (m.yield_pa, m.e_pa, m.nu);
    let mut modes = vec![];
    let mut reqs = vec![];
    let Some(fs) = frame_section(h) else {
        let l = h.compartment;
        let pm = pm_of(e, nu, r, t, l);
        let py = sy * t / r;
        modes.push(mode("inter-stiffener, unstiffened (P_c)", "6/9.7", pc(pm, py), 0.80, json!({"Pm": pm, "Py": py, "F": 0.0, "L": l})));
        return (modes, reqs);
    };
    let (ls, tw, hd, _) = h.frame.unwrap();
    let l = ls;
    let (th, n_, g, hh) = shell_parameters(r, t, l, nu);
    let den = fs.a + tw * t + 2.0 * n_ * t * l / th;
    let ff = fs.a * (1.0 - nu / 2.0) * g / den;
    let gamma = fs.a * (1.0 - nu / 2.0) / den;
    let pm = pm_of(e, nu, r, t, l);
    let py = sy * t / r / (1.0 - ff);
    modes.push(mode("inter-stiffener (P_c)", "6/9.5.1", pc(pm, py), 0.80, json!({"Pm": pm, "Py": py, "F": ff, "L": l})));
    let pl = 2.0 * sy * t / r / (1.0 + (12.0 / (1.0 - nu * nu)).sqrt() * gamma * hh);
    modes.push(mode("longitudinal yield at frames (P_l)", "6/9.5.2", pl, 0.67, json!({"gamma": gamma})));
    let (pn, n) = overall_buckling(h, fs.i);
    modes.push(mode(&format!("overall buckling, n = {n} (P_n)"), "6/9.13", pn, 0.50, json!({"n": n, "Lc": h.compartment})));
    let pyf = sy * t * fs.rf / (r * r * (1.0 - nu / 2.0 - gamma));
    let nf = n as f64;
    let k = e * fs.c * 0.005 * r * (nf * nf - 1.0) / (r * r);
    let pt = if pyf > 0.0 { solve_pt(sy, pyf, k, pn) } else { 0.0 };
    modes.push(mode("frame stress (P_t)", "6/9.15.1(a)", pt, 0.50, json!({"Pyf": pyf})));
    let sig_t = e * fs.iz / (fs.a_s * r * fs.zbar);
    reqs.push(json!({"check": "frame tripping σ_T > σy", "clause": "6/9.15.1(b)", "value": sig_t, "limit": sy, "ok": sig_t > sy}));
    let slender = hd / tw;
    let lim = 0.3 * (e / sy).sqrt();
    reqs.push(json!({"check": "flat bar h/t_w ≤ 0.3√(E/σy)", "clause": "6/9.15.1(c)", "value": slender, "limit": lim, "ok": slender <= lim}));
    let i_req = p_design * 2.0 * h.radius * ls * fs.rs * fs.rs / (6.0 * e * 0.5);
    reqs.push(json!({"check": "frame inertia I ≥ P D_o L_s R_s²/(6Eη)", "clause": "6/9.15.1(d)", "value": fs.i, "limit": i_req,
                     "ok": fs.i >= i_req}));
    (modes, reqs)
}

/// 6/11.3: (P_ys, P_es, P_cs) of a spherical shell of outer radius `ro`.
pub fn sphere_limit(m: &Material, ro: f64, t: f64) -> (f64, f64, f64) {
    let pys = 2.0 * m.yield_pa * t / ro;
    let pes = 2.0 / (3.0 * (1.0 - m.nu * m.nu)).sqrt() * m.e_pa * (t / ro).powi(2);
    let k = pes / pys;
    (pys, pes, pys * if k > 1.0 { 0.7391 / (1.0 + (pys / (0.3 * pes)).powi(2)).sqrt() } else { 0.2124 * k })
}

fn req(check: &str, clause: &str, value: f64, limit: f64, ok: bool) -> Value {
    json!({"check": check, "clause": clause, "value": value, "limit": limit, "ok": ok})
}

/// 6/11.5, 6/11.7, 6/11.9: a dished head as a sphere of an equivalent radius; shape limits 6/11.11.
pub fn abs_head(h: &Housing) -> (Vec<Value>, Vec<Value>) {
    let (t, do_) = (h.wall, 2.0 * h.radius);
    let d = do_ - t;
    let inside = h.height - h.flange - t;
    let mut reqs = vec![];
    let (ro, clause, name) = if h.kind == "hemisphere" {
        reqs.push(req("0.0002 D ≤ t ≤ 0.16 D", "6/11.11", t / d, 0.16, 0.0002 * d <= t && t <= 0.16 * d));
        (h.radius, "6/11.5", "hemispherical head (P_cs at R_o)")
    } else {
        reqs.push(req("0.0002 D ≤ t ≤ 0.80 D", "6/11.11", t / d, 0.80, 0.0002 * d <= t && t <= 0.80 * d));
        reqs.push(req("h ≥ 0.18 D", "6/11.11", inside, 0.18 * d, inside >= 0.18 * d));
        reqs.push(req("ℓ_h ≥ 2t (straight flange)", "6/11.11", h.flange, 2.0 * t, h.flange >= 2.0 * t));
        if h.kind == "ellipsoidal" {
            (do_ * (do_ - 2.0 * t) / (4.0 * inside), "6/11.7", "ellipsoidal head (P_cs at R_e = D_o D_i/4h)")
        } else {
            reqs.push(req("r ≥ 0.06 D", "6/11.11", h.knuckle, 0.06 * d, h.knuckle >= 0.06 * d));
            reqs.push(req("r ≥ 2t", "6/11.11", h.knuckle, 2.0 * t, h.knuckle >= 2.0 * t));
            reqs.push(req("R ≤ D", "6/11.11", h.crown, d, h.crown <= d));
            (h.crown, "6/11.9", "torispherical head (P_cs at the crown radius)")
        }
    };
    let (pys, pes, pcs) = sphere_limit(&h.material, ro, t);
    (vec![mode(name, clause, pcs, 0.67, json!({"Ro": ro, "Pys": pys, "Pes": pes}))], reqs)
}

/// One bay of a cone (6/10.7.1, 6/10.7.2) from `x1` to `x2` (m from the small end).
struct ConeBay {
    rb: f64,
    pmo: f64,
    pyo: f64,
    f: f64,
    pco: f64,
    gamma: f64,
    plo: f64,
    fs: Option<FrameSection>,
}

fn cone_bay(h: &Housing, x1: f64, x2: f64, l: f64) -> ConeBay {
    let m = &h.material;
    let (sy, e, nu) = (m.yield_pa, m.e_pa, m.nu);
    let ca = h.alpha().cos();
    let (r1, r2) = (h.cone_mean(x1), h.cone_mean(x2));
    let rb = (r1 + r2) / 2.0;
    let tc = h.wall * ca;
    let s = r1 + r2;
    let pmo = 2.42 * e * (tc / s).powf(2.5) / ((1.0 - nu * nu).powf(0.75) * (l / s - 0.45 * (tc / s).sqrt()));
    let Some(f) = h.frame else {
        let pyo = sy * tc / r2;
        return ConeBay { rb, pmo, pyo, f: 0.0, pco: pc(pmo, pyo), gamma: 0.0, plo: f64::INFINITY, fs: None };
    };
    let fs = frame_at(f, rb, h.wall, (1.5 * (rb * tc).sqrt()).min(0.75 * f.0));
    let (th, n_, g, hh) = shell_parameters(rb, tc, l, nu);
    let den = fs.a + f.1 * tc + 2.0 * n_ * tc * l / th;
    let ff = fs.a * (1.0 - nu / 2.0) * g / den;
    let gamma = fs.a * (1.0 - nu / 2.0) / den;
    let pyo = sy * tc / (r2 * (1.0 - ff));
    let plo = 2.0 * sy * tc / rb / (1.0 + (12.0 / (1.0 - nu * nu)).sqrt() * gamma * hh);
    ConeBay { rb, pmo, pyo, f: ff, pco: pc(pmo, pyo), gamma, plo, fs: Some(fs) }
}

fn argmin(v: &[f64]) -> usize {
    (0..v.len()).min_by(|&a, &b| v[a].partial_cmp(&v[b]).unwrap()).unwrap_or(0)
}

/// 6/10: the modes and the frame requirements of a conical shell; each bay from the small end,
/// and a mode gives its least bay.
pub fn abs_cone(h: &Housing, p_design: f64) -> (Vec<Value>, Vec<Value>) {
    let m = &h.material;
    let (sy, e, nu) = (m.yield_pa, m.e_pa, m.nu);
    let a = h.alpha();
    let (ca, t) = (a.cos(), h.wall);
    let deg = a.to_degrees();
    let mut reqs = vec![req("half-apex angle α ≤ 60°", "6/10.5", deg, 60.0, deg <= 60.0)];
    let Some(f) = h.frame else {
        let b = cone_bay(h, 0.0, h.length, h.length);
        return (vec![mode("inter-stiffener, unstiffened cone (P_co)", "6/10.9", b.pco, 0.72,
                          json!({"Pmo": b.pmo, "Pyo": b.pyo, "F": 0.0, "L": h.length, "alpha_deg": deg}))], reqs);
    };
    let (ls, tw, hd, _) = f;
    let nb = ((h.length / ls - 1e-9).ceil() as usize).max(1);
    let l = ls;
    let bays: Vec<ConeBay> = (0..nb).map(|i| cone_bay(h, i as f64 * ls, ((i + 1) as f64 * ls).min(h.length), l)).collect();
    let i = argmin(&bays.iter().map(|b| b.pco).collect::<Vec<_>>());
    let w = &bays[i];
    let mut modes = vec![mode("inter-stiffener (P_co)", "6/10.7.1", w.pco, 0.72,
                              json!({"bay": i + 1, "bays": nb, "Pmo": w.pmo, "Pyo": w.pyo, "F": w.f, "L": l, "alpha_deg": deg}))];
    let i = argmin(&bays.iter().map(|b| b.plo).collect::<Vec<_>>());
    modes.push(mode("longitudinal yield at frames (P_lo)", "6/10.7.2", bays[i].plo, 0.67, json!({"bay": i + 1, "gamma": bays[i].gamma})));
    let (rh1, rh2) = (h.cone_mean(0.0), h.cone_mean(h.length));
    let rc = (rh1 + rh2) / 2.0;
    let tc = t * ca;
    let fc = frame_at(f, rc, t, (1.5 * (rc * tc).sqrt()).min(0.75 * ls));
    let lam = std::f64::consts::PI * rc * ca / h.compartment;
    let (mut pn, mut n) = (f64::INFINITY, 2u32);
    for k in 2..=30u32 {
        let kf = k as f64;
        let a2 = kf * kf - 1.0;
        let a1 = lam.powi(4) / ((a2 + lam * lam / 2.0) * (kf * kf + lam * lam).powi(2));
        let v = e * tc / rc * a1 + e * fc.i * a2 / (l * rh2.powi(3));
        if v < pn {
            (pn, n) = (v, k);
        }
    }
    modes.push(mode(&format!("overall buckling, n = {n} (P_no)"), "6/10.15", pn, 0.50, json!({"n": n, "Lc": h.compartment, "Rc": rc})));
    let nf = n as f64;
    let (mut pts, mut trip, mut ratio, mut inert) = (vec![], vec![], vec![], vec![]);
    for b in &bays {
        let fs = b.fs.as_ref().unwrap();
        let pyf = sy * tc * fs.rf / (b.rb * b.rb * (1.0 - nu / 2.0 - b.gamma));
        let k = e * fs.c * 0.005 * b.rb * (nf * nf - 1.0) / (b.rb * b.rb);
        pts.push(if pyf > 0.0 { solve_pt(sy, pyf, k, pn) } else { 0.0 });
        trip.push(e * fs.iz / (fs.a_s * b.rb * fs.zbar));
        let i_req = p_design * (2.0 * b.rb + t) * ls * fs.rs * fs.rs / (6.0 * e * 0.5 * ca);
        ratio.push(fs.i / i_req);
        inert.push((fs.i, i_req));
    }
    let i = argmin(&pts);
    modes.push(mode("frame stress (P_to)", "6/10.17.1(a)", pts[i], 0.50, json!({"bay": i + 1})));
    let i = argmin(&trip);
    let mut r = req("frame tripping σ_T > σy", "6/10.17.1(b)", trip[i], sy, trip[i] > sy);
    r["bay"] = json!(i + 1);
    reqs.push(r);
    let slender = hd / tw;
    let lim = 0.3 * (e / sy).sqrt();
    reqs.push(req("flat bar h/t_w ≤ 0.3√(E/σy)", "6/10.17.1(c)", slender, lim, slender <= lim));
    let i = argmin(&ratio);
    let mut r = req("frame inertia I ≥ P(2R_b + t)L R_so²/(6Eη cos α)", "6/10.17.1(d)", inert[i].0, inert[i].1, inert[i].0 >= inert[i].1);
    r["bay"] = json!(i + 1);
    reqs.push(r);
    (modes, reqs)
}

pub fn abs_sphere(h: &Housing) -> (Vec<Value>, Vec<Value>) {
    let (t, ro) = (h.wall, h.radius);
    let (pys, pes, pcs) = sphere_limit(&h.material, ro, t);
    let d = 2.0 * h.mean_radius();
    let reqs = vec![json!({"check": "0.0002 D ≤ t ≤ 0.16 D", "clause": "6/11.11", "value": t / d, "limit": 0.16,
                           "ok": 0.0002 * d <= t && t <= 0.16 * d})];
    (vec![mode("sphere limit (P_cs)", "6/11.3", pcs, 0.67, json!({"Pys": pys, "Pes": pes}))], reqs)
}

pub fn check(h: &Housing, w: &Water, depth: f64, safety: f64) -> Result<Value, String> {
    if safety < 1.0 {
        return Err("the safety factor must be 1 or more".into());
    }
    let p = w.at_depth(depth).0;
    let (mut modes, reqs, basis) = match h.kind.as_str() {
        "cylinder" => {
            let (a, b) = abs_cylinder(h, p);
            (a, b, "ABS 2025 6/9".to_string())
        }
        "cone" => {
            let (a, b) = abs_cone(h, p);
            (a, b, "ABS 2025 6/10".to_string())
        }
        "sphere" => {
            let (a, b) = abs_sphere(h);
            (a, b, "ABS 2025 6/11".to_string())
        }
        k if HEADS.contains(&k) => {
            let (a, b) = abs_head(h);
            (a, b, "ABS 2025 6/11".to_string())
        }
        _ => (vec![mode(&format!("plate yield ({} edge)", h.edge), "Timoshenko, Roark", plate_yield(h), 1.0 / safety, json!({}))],
              vec![], format!("plate formula, safety factor {safety} (not in ABS Section 6)")),
    };
    for x in modes.iter_mut() {
        let a = x["limit"].as_f64().unwrap_or(0.0) * x["eta"].as_f64().unwrap_or(0.0);
        x["allowable"] = json!(a);
        x["allowable_depth"] = depth_json(depth_for(w, a));
    }
    let gov = modes.iter().min_by(|a, b| a["allowable"].as_f64().unwrap().partial_cmp(&b["allowable"].as_f64().unwrap()).unwrap())
        .cloned().unwrap();
    let p_all = gov["allowable"].as_f64().unwrap();
    let m = &h.material;
    let mut hj = json!({"name": h.name, "kind": h.kind, "radius": h.radius, "wall": h.wall, "length": h.length, "bay": h.bay,
                        "edge": h.edge, "mean_radius": h.mean_radius(), "measured": h.measured, "compartment": h.compartment,
                        "frame": h.frame.map(|f| json!({"spacing": f.0, "web": f.1, "depth": f.2, "side": if f.3 { "internal" } else { "external" }})),
                        "material": {"name": m.name, "yield_pa": m.yield_pa, "e_pa": m.e_pa, "nu": m.nu},
                        "small_radius": h.small_radius, "height": h.height, "flange": h.flange, "crown": h.crown,
                        "knuckle": h.knuckle});
    if let Some(fs) = frame_section(h) {
        hj["frame_section"] = json!({"As": fs.a_s, "Rs": fs.rs, "Rf": fs.rf, "zbar": fs.zbar, "Iz": fs.iz, "Le": fs.le, "I": fs.i,
                                     "c": fs.c, "A": fs.a});
    }
    let ok = p <= p_all && reqs.iter().all(|r| r["ok"].as_bool().unwrap_or(false));
    Ok(json!({
        "name": h.name, "kind": h.kind, "basis": basis, "housing": hj, "modes": modes, "requirements": reqs,
        "governing": gov["mode"], "allowable": p_all, "allowable_depth": depth_json(depth_for(w, p_all)),
        "depth": depth, "pressure": p, "margin": if p > 0.0 { json!(p_all / p - 1.0) } else { Value::Null }, "ok": ok,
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
                          edge: "clamped".into(), material: al(), measured: vec![], frame: None, compartment: 0.3, ..Default::default() };
        let (m, _) = abs_cylinder(&h, 1e6);
        let pm = 2.42 * 68.9e9 * (0.005f64 / 0.095).powf(2.5) / ((1.0 - 0.33f64 * 0.33).powf(0.75) * (0.3 / 0.095 - 0.45 * (0.005f64 / 0.095).sqrt()));
        let py = 276e6 * 0.005 / 0.0475;
        assert!((m[0]["limit"].as_f64().unwrap() / (py * (1.0 - py / (2.0 * pm))) - 1.0).abs() < 1e-12);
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
        assert!((h.wall - 0.004).abs() < 1e-12 && w.is_empty() && h.frame.is_none());
        assert_eq!(h.bay, l);
    }

    fn lim(v: &[Value]) -> Vec<f64> {
        v.iter().map(|x| x["limit"].as_f64().unwrap()).collect()
    }

    #[test]
    fn cone_of_zero_angle_is_a_cylinder() {
        let fr = Some((0.05, 0.004, 0.012, true));
        let cyl = Housing { name: "c".into(), kind: "cylinder".into(), radius: 0.1, wall: 0.005, length: 0.4, bay: 0.05,
                            material: al(), frame: fr, compartment: 0.4, ..Default::default() };
        let con = Housing { kind: "cone".into(), small_radius: 0.1 - 1e-9, ..cyl.clone() };
        let (mc, rc) = abs_cylinder(&cyl, 1e6);
        let (mk, rk) = abs_cone(&con, 1e6);
        for (a, b) in lim(&mc).iter().zip(lim(&mk)) {
            assert!((b / a - 1.0).abs() < 1e-6, "{a} {b}");
        }
        for (a, b) in rc.iter().zip(&rk[1..]) {
            assert!((b["limit"].as_f64().unwrap() / a["limit"].as_f64().unwrap() - 1.0).abs() < 1e-6);
        }
        let un = Housing { frame: None, ..con.clone() };
        let uc = Housing { frame: None, ..cyl.clone() };
        assert!((lim(&abs_cone(&un, 1e6).0)[0] / lim(&abs_cylinder(&uc, 1e6).0)[0] - 1.0).abs() < 1e-6);
    }

    #[test]
    fn heads_as_spheres() {
        let s = Housing { name: "s".into(), kind: "sphere".into(), radius: 0.1, wall: 0.005, material: al(), ..Default::default() };
        let hh = Housing { kind: "hemisphere".into(), height: 0.12, flange: 0.02, ..s.clone() };
        assert_eq!(lim(&abs_sphere(&s).0), lim(&abs_head(&hh).0));
        let (do_, t, fl) = (0.2f64, 0.004f64, 0.01f64);
        let di = do_ - 2.0 * t;
        let e = Housing { kind: "ellipsoidal".into(), radius: do_ / 2.0, wall: t, height: di / 4.0 + t + fl, flange: fl, ..s.clone() };
        let (m, r) = abs_head(&e);
        assert!((m[0]["Ro"].as_f64().unwrap() - do_).abs() < 1e-12);
        assert!(r.iter().all(|x| x["ok"] == true));
        let tor = Housing { kind: "torispherical".into(), radius: 0.1, wall: t, height: 0.06, flange: 0.01, crown: 0.18, knuckle: 0.006,
                            ..s.clone() };
        let reqs = abs_head(&tor).1;
        let bad: Vec<&str> = reqs.iter().filter(|x| x["ok"] == false).map(|x| x["check"].as_str().unwrap()).collect();
        assert_eq!(bad, vec!["r ≥ 0.06 D", "r ≥ 2t"]);
    }

    #[test]
    fn measure_cone() {
        let (r1, r2, la, t) = (0.05f64, 0.1f64, 0.15f64, 0.004f64);
        let ca = ((r2 - r1) / la).atan().cos();
        let w = t / ca;
        let v = std::f64::consts::PI * la / 3.0 * (r2 * r2 + r1 * r2 + r1 * r1 - ((r2 - w).powi(2) + (r2 - w) * (r1 - w) + (r1 - w).powi(2)));
        let (h, warn) = from_body("k", "cone", [-r2, -r2, 0.0], [r2, r2, la], v, 0.0,
                                  &json!({"subshape.material": "al6061-t6", "subshape.small_diameter_mm": "100"})).unwrap();
        assert!(warn.is_empty() && (h.wall - t).abs() < 1e-9 && (h.length - la).abs() < 1e-12 && (h.small_radius - r1).abs() < 1e-12);
        assert!(from_body("k", "cone", [-r2, -r2, 0.0], [r2, r2, la], v, 0.0, &json!({"subshape.material": "al6061-t6"}))
            .unwrap_err().contains("small_diameter_mm"));
    }
}
