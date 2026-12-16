//! The Myring hull and the fins (UW-01 to UW-03): the same geometry as `subshape.myring`.

use serde_json::{Value, json};

use crate::craft::plugin::types::PluginError;
use crate::host::{call, num};
use crate::invalid;

pub const PARAMS: [(&str, &str); 6] = [("a", "myring_a"), ("b", "myring_b"), ("c", "myring_c"), ("d", "myring_d"),
                                        ("n", "myring_n"), ("theta", "myring_theta")];

/// Myring parameters: mm, and `theta` in radians.
#[derive(Clone, Copy, Debug)]
pub struct Myring {
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub d: f64,
    pub n: f64,
    pub theta: f64,
}

impl Myring {
    pub fn check(&self) -> Result<(), String> {
        for (k, v) in [("a", self.a), ("c", self.c), ("d", self.d), ("n", self.n)] {
            if v.is_nan() || v <= 0.0 {
                return Err(format!("Myring {k} must be positive"));
            }
        }
        if self.b.is_nan() || self.b < 0.0 {
            return Err("Myring b must not be negative".into());
        }
        if !(0.0..std::f64::consts::FRAC_PI_2).contains(&self.theta) {
            return Err("Myring theta must be from 0 to 90°".into());
        }
        if 2.0 * self.c * self.theta.tan() > 3.0 * self.d {
            return Err("the tail swells above the diameter: make theta smaller or c shorter".into());
        }
        Ok(())
    }

    pub fn length(&self) -> f64 {
        self.a + self.b + self.c
    }

    /// r (mm) at s (mm aft of the nose tip).
    pub fn radius(&self, s: f64) -> f64 {
        if s < 0.0 || s > self.length() {
            0.0
        } else if s < self.a {
            self.d / 2.0 * (1.0 - ((s - self.a) / self.a).powi(2)).max(0.0).powf(1.0 / self.n)
        } else if s <= self.a + self.b {
            self.d / 2.0
        } else {
            let u = s - self.a - self.b;
            let (d, c, t) = (self.d, self.c, self.theta.tan());
            d / 2.0 - (3.0 * d / (2.0 * c * c) - t / c) * u * u + (d / c.powi(3) - t / (c * c)) * u.powi(3)
        }
    }

    /// r (mm) at x (mm forward of the aft end).
    pub fn radius_at_x(&self, x: f64) -> f64 {
        self.radius(self.length() - x)
    }

    /// Volume (m³), LCB (m from the aft end) and wetted area (m²): Gauss-Legendre (5 points) on
    /// 400 panels of each part.
    pub fn integrals(&self) -> Value {
        const X: [f64; 5] = [0.0, -0.5384693101056831, 0.5384693101056831, -0.906179845938664, 0.906179845938664];
        const W: [f64; 5] = [0.5688888888888889, 0.47862867049936647, 0.47862867049936647, 0.23692688505618908, 0.23692688505618908];
        let (mut v, mut mx, mut area) = (0.0, 0.0, 0.0);
        let l = self.length();
        for (lo, hi) in [(0.0, self.a), (self.a, self.a + self.b), (self.a + self.b, l)] {
            if hi <= lo {
                continue;
            }
            let n = 400;
            let h = (hi - lo) / n as f64;
            for i in 0..n {
                let (p, q) = (lo + i as f64 * h, lo + (i + 1) as f64 * h);
                for k in 0..5 {
                    let s = (p + q) / 2.0 + (q - p) / 2.0 * X[k];
                    let w = W[k] * (q - p) / 2.0;
                    let r = self.radius(s);
                    let ds = 1e-6 * l;
                    let (s0, s1) = ((s - ds).max(lo), (s + ds).min(hi));
                    let slope = (self.radius(s1) - self.radius(s0)) / (s1 - s0);
                    v += w * std::f64::consts::PI * r * r;
                    mx += w * std::f64::consts::PI * r * r * (l - s);
                    area += w * 2.0 * std::f64::consts::PI * r * (1.0 + slope * slope).sqrt();
                }
            }
        }
        json!({"volume": v * 1e-9, "lcb": mx / v * 1e-3, "area": area * 1e-6, "length": l * 1e-3})
    }
}

fn param_mm(p: &Value) -> Option<f64> {
    let v = p["display_value"].as_f64().or_else(|| p["value"].as_f64())?;
    Some(match p["unit"].as_str().unwrap_or("mm") {
        "mm" | "" => v,
        "cm" => v * 10.0,
        "m" => v * 1000.0,
        "in" => v * 25.4,
        "ft" => v * 304.8,
        "deg" => v.to_radians(),
        "rad" => v,
        _ => return None,
    })
}

/// The Myring hull of the design, from the parameters `myring_*`, or None.
pub fn from_design() -> Result<Option<Myring>, PluginError> {
    let r = call("parameters.list", json!({"filter": "user"}))?;
    let ps: Vec<&Value> = r["parameters"].as_array().into_iter().flatten().collect();
    let get = |name: &str| ps.iter().find(|p| p["name"] == name).and_then(|p| param_mm(p));
    let vals: Vec<Option<f64>> = PARAMS.iter().map(|(_, n)| get(n)).collect();
    if vals.iter().any(Option::is_none) {
        return Ok(None);
    }
    let v: Vec<f64> = vals.into_iter().flatten().collect();
    Ok(Some(Myring { a: v[0], b: v[1], c: v[2], d: v[3], n: v[4], theta: v[5] }))
}

/// Makes the hull (UW-01, UW-02) in a new component with the role `envelope`.
pub fn make_hull(h: &Myring, name: &str, component: &str) -> Result<Value, PluginError> {
    h.check().map_err(|e| invalid("theta", e))?;
    let have = call("parameters.list", json!({"filter": "user"}))?;
    let exists = |n: &str| have["parameters"].as_array().into_iter().flatten().any(|p| p["name"] == n);
    let values = [format!("{} mm", h.a), format!("{} mm", h.b), format!("{} mm", h.c), format!("{} mm", h.d),
                  format!("{}", h.n), format!("{} deg", h.theta.to_degrees())];
    let notes = ["Myring nose length", "Myring mid-body length", "Myring tail length", "Myring diameter",
                 "Myring nose index", "Myring tail half-angle"];
    for (i, (_, p)) in PARAMS.iter().enumerate() {
        if exists(p) {
            call("parameters.change", json!({"name": p, "expression": values[i]}))?;
        } else if i == 4 {
            call("parameters.add", json!({"name": p, "expression": values[i], "unit": "", "comment": notes[i]}))?;
        } else {
            call("parameters.add", json!({"name": p, "expression": values[i], "comment": notes[i]}))?;
        }
    }
    let comp = call("component.create", json!({"name": component, "activate": true}))?["component"].clone();
    let len = "(myring_a + myring_b + myring_c)";
    let sk = call("sketch.create", json!({"plane": "XZ", "name": format!("{name} profile")}))?["sketch"].clone();
    let curves = [
        json!({"x": format!("{len} - myring_a * (1 - cos(t))"), "y": "myring_d / 2 * sin(t) ^ (2 / myring_n)", "start": 0, "end": 90}),
        json!({"x": "myring_c + t * myring_b", "y": "myring_d / 2", "start": 0, "end": 1}),
        json!({"x": "myring_c - t * myring_c",
               "y": "myring_d / 2 - (3 * myring_d / 2 - myring_c * tan(myring_theta)) * t ^ 2 + (myring_d - myring_c * tan(myring_theta)) * t ^ 3",
               "start": 0, "end": 1}),
        json!({"x": format!("t * {len}"), "y": "0 mm", "start": 0, "end": 1}),
    ];
    let mut dev: f64 = 0.0;
    for mut cv in curves {
        cv["sketch"] = sk.clone();
        cv["tolerance"] = json!(0.005);
        let r = call("sketch.equation_curve", cv)?;
        dev = dev.max(r["deviation"].as_f64().unwrap_or(0.0));
    }
    call("sketch.finish", json!({}))?;
    let rv = call("solid.revolve", json!({"sketch": sk, "axis": "X", "body_name": name, "name": format!("{name} revolve")}))?;
    let folder = call("timeline.group", json!({"name": format!("Myring {name}"), "features": [sk, rv["feature"]]})).ok();
    call("component.activate.parent", json!({}))?;
    call("component.metadata.set", json!({"component": comp, "properties": {"subshape.role": "envelope"}}))?;
    let mut out = h.integrals();
    out["body"] = json!(name);
    out["component"] = json!(component);
    out["deviation_mm"] = json!(dev);
    out["folder"] = folder.map(|f| f["group"].clone()).unwrap_or(Value::Null);
    Ok(out)
}

/// A fin set (mm, degrees).
#[derive(Clone, Debug)]
pub struct Fins {
    pub span: f64,
    pub root_chord: f64,
    pub tip_chord: f64,
    pub x: f64,
    pub sweep: f64,
    pub thickness: f64,
    pub layout: String,
}

impl Fins {
    pub fn check(&self) -> Result<(), PluginError> {
        if !(self.span > 0.0 && self.root_chord > 0.0 && self.tip_chord > 0.0) {
            return Err(invalid("span", "fin span and chords must be positive"));
        }
        if !(0.01..=0.4).contains(&self.thickness) {
            return Err(invalid("thickness", "the thickness ratio must be from 0.01 to 0.4"));
        }
        if !(-60.0..=60.0).contains(&self.sweep) {
            return Err(invalid("sweep", "the sweep must be from -60° to 60°"));
        }
        if self.layout != "cruciform" && self.layout != "x" {
            return Err(invalid("layout", "the layout is cruciform or x"));
        }
        Ok(())
    }

    pub fn planform(&self) -> Value {
        let area = self.span * (self.root_chord + self.tip_chord) / 2.0;
        json!({"area": area * 1e-6, "aspect_ratio": self.span * self.span / area,
               "mean_chord": (self.root_chord + self.tip_chord) / 2.0 * 1e-3})
    }
}

/// The points of a NACA section in a sketch on a plane parallel to XY: the leading edge at
/// (x_le, 0), the chord aft (−x). The first and the last point are the trailing edge.
pub fn section_points(t: f64, chord: f64, x_le: f64) -> Vec<[f64; 2]> {
    naca(t).lines().skip(1).filter_map(|l| {
        let v: Vec<f64> = l.split(' ').filter_map(|x| x.parse().ok()).collect();
        (v.len() == 2).then(|| [x_le - chord * v[0], chord * v[1]])
    }).collect()
}

/// A NACA 4-digit symmetric section, Selig form, closed trailing edge (as `subshape.myring.naca`).
pub fn naca(t: f64) -> String {
    let n = 41;
    let pts: Vec<(f64, f64)> = (0..n).map(|i| {
        let beta = std::f64::consts::PI * i as f64 / (n - 1) as f64;
        let x = (1.0 - beta.cos()) / 2.0;
        let y = 5.0 * t * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x * x + 0.2843 * x.powi(3) - 0.1036 * x.powi(4));
        (x, y)
    }).collect();
    let mut out = format!("NACA 00{:02}\n", (t * 100.0).round() as i64);
    for (x, y) in pts.iter().rev() {
        out.push_str(&format!("{x:.6} {y:.6}\n"));
    }
    for (x, y) in pts.iter().skip(1) {
        out.push_str(&format!("{x:.6} {:.6}\n", -y));
    }
    out
}

/// Makes the fins (UW-03) in a new component with the role `fin`, cut by the hull body.
pub fn make_fins(f: &Fins, hull: &str, myring: Option<Myring>, name: &str, component: &str) -> Result<Value, PluginError> {
    f.check()?;
    let m = call("inspect.measure", json!({"bodies": [hull]}))?;
    let Some(hb) = m["bodies"].as_array().and_then(|a| a.first()) else {
        return Err(invalid("hull", format!("no body {hull}")));
    };
    let bb_r = num(&hb["bbox"]["max"][2]);
    let radius = |x: f64| match myring { Some(h) => h.radius_at_x(x), None => bb_r };
    let r_min = (0..=20).map(|i| radius(f.x - f.root_chord + f.root_chord * i as f64 / 20.0)).fold(f64::INFINITY, f64::min);
    if r_min <= 0.0 {
        return Err(invalid("x", "the fin root is past the end of the hull"));
    }
    let z0 = 0.5 * r_min;
    let z1 = radius(f.x - 0.25 * f.root_chord) + f.span;
    let x_tip = f.x - (z1 - z0) * f.sweep.to_radians().tan();
    let comp = call("component.create", json!({"name": component, "activate": true}))?["component"].clone();
    let root_plane = format!("{name} root plane");
    let tip_plane = format!("{name} tip plane");
    let p1 = call("construct.plane.offset", json!({"base": "XY", "offset": format!("{z0} mm"), "name": root_plane}))?;
    let p2 = call("construct.plane.offset", json!({"base": "XY", "offset": format!("{z1} mm"), "name": tip_plane}))?;
    let section = |plane: &str, chord: f64, x_le: f64, label: &str| -> Result<Value, PluginError> {
        let sk = call("sketch.create", json!({"plane": plane, "name": format!("{name} {label} section")}))?;
        call("sketch.spline.fit_point", json!({"points": section_points(f.thickness, chord, x_le), "sketch": sk["sketch"]}))?;
        call("sketch.finish", json!({}))?;
        Ok(sk)
    };
    let s1 = section(&root_plane, f.root_chord, f.x, "root")?;
    let s2 = section(&tip_plane, f.tip_chord, x_tip, "tip")?;
    let first = format!("{name} 1");
    let lo = call("solid.loft", json!({"sections": [{"sketch": s1["sketch"]}, {"sketch": s2["sketch"]}], "body_name": first,
                                       "operation": "new", "name": format!("{name} loft")}))?;
    let mut features = vec![p1["feature"].clone(), p2["feature"].clone(), s1["sketch"].clone(), s2["sketch"].clone(), lo["feature"].clone()];
    if f.layout == "x" {
        let mv = call("solid.move", json!({"bodies": [first], "axis": [1, 0, 0], "angle": "45 deg", "origin": [0, 0, 0]}))?;
        features.push(mv["feature"].clone());
    }
    let pt = call("solid.pattern.circular", json!({"bodies": [first], "axis": "X", "count": 4,
                                                   "body_name_template": format!("{name} {{i}}"), "body_name_start": 2}))?;
    features.push(pt["feature"].clone());
    let bodies: Vec<String> = (1..=4).map(|i| format!("{name} {i}")).collect();
    for b in &bodies {
        let cb = call("solid.combine", json!({"target": b, "tools": [hull], "operation": "cut", "keep_tools": true}))?;
        features.push(cb["feature"].clone());
    }
    let features: Vec<Value> = features.into_iter().filter(|v| !v.is_null()).collect();
    let folder = call("timeline.group", json!({"name": format!("{name}s"), "features": features})).ok();
    call("component.activate.parent", json!({}))?;
    call("component.metadata.set", json!({"component": comp, "properties": {
        "subshape.role": "fin", "subshape.fin_tc": format!("{}", f.thickness),
        "subshape.fin_chord_mm": format!("{}", (f.root_chord + f.tip_chord) / 2.0)}}))?;
    let mut out = f.planform();
    out["bodies"] = json!(bodies);
    out["component"] = json!(component);
    out["root_z_mm"] = json!(z0);
    out["tip_z_mm"] = json!(z1);
    out["folder"] = folder.map(|g| g["group"].clone()).unwrap_or(Value::Null);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    const REMUS: Myring = Myring { a: 191.0, b: 654.0, c: 541.0, d: 191.0, n: 2.0, theta: 0.436 };

    #[test]
    fn remus_integrals() {
        // subshape.myring (Python): volume 0.0317052474 m³, LCB 0.764179 m.
        let i = REMUS.integrals();
        assert!((i["volume"].as_f64().unwrap() / 0.0317052474 - 1.0).abs() < 1e-6, "{i}");
        assert!((i["lcb"].as_f64().unwrap() - 0.764179).abs() < 1e-5, "{i}");
        assert!(REMUS.check().is_ok());
    }

    #[test]
    fn profile_ends() {
        assert!(REMUS.radius(0.0).abs() < 1e-12);
        assert!((REMUS.radius(191.0) - 95.5).abs() < 1e-12);
        assert!(REMUS.radius(REMUS.length()).abs() < 1e-9);
        assert!(Myring { c: 200.0, d: 200.0, theta: 1.0, ..REMUS }.check().is_err());
    }

    #[test]
    fn naca_closed() {
        let s = naca(0.12);
        let lines: Vec<&str> = s.lines().collect();
        assert_eq!(lines[0], "NACA 0012");
        let xy = |l: &str| -> Vec<f64> { l.split(' ').map(|v| v.parse().unwrap()).collect() };
        assert_eq!(xy(lines[1]), vec![1.0, 0.0]);
        assert_eq!(xy(lines.last().unwrap())[0], 1.0);
        assert!(xy(lines.last().unwrap())[1].abs() < 1e-9);
    }
}
