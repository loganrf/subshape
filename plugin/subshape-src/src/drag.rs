//! Drag of a submerged craft (UW-30 to UW-34): the port of `subshape.drag` (Python). The methods
//! and the sources are in that module and in docs/performance.md.

use serde_json::{Value, json};

use crate::design::{CD_AREA_KEY, FIN_CHORD_KEY, FIN_TC_KEY};
use crate::water::Water;

pub const CDC_HULL: f64 = 1.1;
pub const CDC_FIN: f64 = 0.56;
pub const FIN_TC: f64 = 0.12;

/// Dynamic viscosity (Pa·s): Sharqawy, Lienhard and Zubair 2010, eq. 22 and 23.
pub fn viscosity(w: &Water) -> f64 {
    let (t, s) = (w.temperature, w.salinity / 1000.0);
    let mu_w = 4.2844e-5 + 1.0 / (0.157 * (t + 64.993).powi(2) - 91.296);
    let a = 1.541 + 1.998e-2 * t - 9.52e-5 * t * t;
    let b = 7.974 - 7.561e-2 * t + 4.724e-4 * t * t;
    mu_w * (1.0 + a * s + b * s * s)
}

pub fn ittc57(re: f64) -> Result<f64, String> {
    if !(re > 100.0) {
        return Err(format!("Reynolds number {re} is too low for the ITTC-1957 line"));
    }
    Ok(0.075 / (re.log10() - 2.0).powi(2))
}

pub fn hull_form_factor(dl: f64) -> f64 {
    1.0 + 1.5 * dl.powf(1.5) + 7.0 * dl.powi(3)
}

pub fn fin_form_factor(tc: f64) -> f64 {
    1.0 + 2.0 * tc + 60.0 * tc.powi(4)
}

#[derive(Clone, Debug)]
pub struct Hull {
    pub length: f64,
    pub diameter: f64,
    pub area: f64,
    pub names: Vec<String>,
}

impl Hull {
    pub fn frontal(&self) -> f64 {
        std::f64::consts::PI * self.diameter * self.diameter / 4.0
    }
    pub fn projected(&self) -> f64 {
        self.area / std::f64::consts::PI
    }
}

#[derive(Clone, Debug)]
pub struct Fin {
    pub name: String,
    pub area: f64,
    pub chord: f64,
    pub tc: f64,
    pub side: f64,
    pub plan: f64,
    /// m, ship frame: the middle of its box.
    pub centre: [f64; 3],
}

impl Fin {
    pub fn planform(&self) -> f64 {
        self.area / (2.0 * (1.0 + 0.2 * self.tc))
    }
}

#[derive(Clone, Debug)]
pub struct DragModel {
    pub hull: Hull,
    pub fins: Vec<Fin>,
    /// (component, C_D·A m²)
    pub appendages: Vec<(String, f64)>,
    pub margin_pct: f64,
    pub cdc_hull: f64,
    pub cdc_fin: f64,
    pub warnings: Vec<String>,
    /// (1 + k) from a CFD case (entry sub-cfd, UW-52): the hull and fins together have the friction
    /// drag C_F,ITTC(Re_L)·(1 + k) on their wetted area, in place of Hoerner's form factors.
    pub cfd_form_factor: Option<f64>,
}

fn n(v: &Value) -> f64 {
    v.as_f64().unwrap_or(f64::NAN)
}

fn prop(props: &Value, key: &str, at: &str) -> Result<Option<f64>, String> {
    let t = match &props[key] {
        Value::String(s) if !s.trim().is_empty() => s.trim().to_string(),
        Value::Number(x) => x.to_string(),
        _ => return Ok(None),
    };
    let first = t.split_whitespace().next().unwrap_or("");
    match first.parse::<f64>() {
        Ok(x) if x.is_finite() => Ok(Some(x)),
        _ => Err(format!("{at}: {key} {t:?} is not a number")),
    }
}

/// The volume of a body's box (for the choice of a hull when there is no envelope).
fn box_volume(b: &Value) -> f64 {
    (0..3).map(|k| n(&b["hi"][k]) - n(&b["lo"][k])).product()
}

impl DragModel {
    /// From the bodies of a design (`design::read`: name, component, role, closed, area, lo, hi, props).
    pub fn from_bodies(bodies: &[Value], margin_pct: f64, cdc_hull: f64, cdc_fin: f64) -> Result<DragModel, String> {
        let mut warnings = vec![];
        let closed = |b: &&Value| b["closed"].as_bool().unwrap_or(true);
        let mut hull_bodies: Vec<&Value> = bodies.iter().filter(|b| b["role"] == "envelope").filter(closed).collect();
        if hull_bodies.is_empty() {
            let big = bodies.iter().filter(|b| b["role"] == "solid" || b["role"] == "foam").filter(closed)
                .filter(|b| b["lo"].is_array())
                .max_by(|a, b| box_volume(a).total_cmp(&box_volume(b)))
                .ok_or("no hull: give the hull the role envelope (entry Sub role)")?;
            warnings.push(format!("no body with the role envelope: {} is taken as the hull", big["name"].as_str().unwrap_or("")));
            hull_bodies.push(big);
        }
        let lo: Vec<f64> = (0..3).map(|k| hull_bodies.iter().map(|b| n(&b["lo"][k])).fold(f64::INFINITY, f64::min)).collect();
        let hi: Vec<f64> = (0..3).map(|k| hull_bodies.iter().map(|b| n(&b["hi"][k])).fold(f64::NEG_INFINITY, f64::max)).collect();
        let hull = Hull {
            length: hi[0] - lo[0],
            diameter: (hi[1] - lo[1]).max(hi[2] - lo[2]),
            area: hull_bodies.iter().map(|b| n(&b["area"])).sum(),
            names: hull_bodies.iter().map(|b| b["name"].as_str().unwrap_or("").to_string()).collect(),
        };
        let mut fins = vec![];
        for b in bodies.iter().filter(|b| b["role"] == "fin" && b["lo"].is_array()) {
            let name = b["name"].as_str().unwrap_or("").to_string();
            let tc = prop(&b["props"], FIN_TC_KEY, &name)?;
            let chord = prop(&b["props"], FIN_CHORD_KEY, &name)?;
            if tc.is_none() || chord.is_none() {
                warnings.push(format!("{name}: no {FIN_TC_KEY} or {FIN_CHORD_KEY}; t/c {FIN_TC} and the length in x are used"));
            }
            let tc = tc.unwrap_or(FIN_TC);
            let chord = chord.map(|c| c * 1e-3).unwrap_or(n(&b["hi"][0]) - n(&b["lo"][0]));
            if !((0.01..=0.4).contains(&tc) && chord > 0.0) {
                return Err(format!("{name}: fin t/c must be 0.01 to 0.4 and the chord above 0"));
            }
            let centre = [0, 1, 2].map(|k| (n(&b["lo"][k]) + n(&b["hi"][k])) / 2.0);
            let mut f = Fin { name, area: n(&b["area"]), chord, tc, side: 0.0, plan: 0.0, centre };
            let dy = (n(&b["hi"][1]) - n(&b["lo"][1]) - tc * chord).max(0.0);
            let dz = (n(&b["hi"][2]) - n(&b["lo"][2]) - tc * chord).max(0.0);
            let span = if dy.hypot(dz) > 0.0 { dy.hypot(dz) } else { 1.0 };
            f.side = f.planform() * dz / span;
            f.plan = f.planform() * dy / span;
            fins.push(f);
        }
        let mut appendages: Vec<(String, f64)> = vec![];
        for b in bodies {
            let name = b["name"].as_str().unwrap_or("");
            let comp = b["component"].as_str().unwrap_or(name).to_string();
            if let Some(v) = prop(&b["props"], CD_AREA_KEY, name)? {
                if v < 0.0 {
                    return Err(format!("{comp}: {CD_AREA_KEY} must not be below 0"));
                }
                if !appendages.iter().any(|(c, _)| *c == comp) {
                    appendages.push((comp, v));
                }
            }
        }
        let m = DragModel { hull, fins, appendages, margin_pct, cdc_hull, cdc_fin, warnings, cfd_form_factor: None };
        m.check()?;
        Ok(m)
    }

    pub fn check(&self) -> Result<(), String> {
        if !(self.hull.length > 0.0 && self.hull.diameter > 0.0 && self.hull.area > 0.0) {
            return Err("the hull needs a length, a diameter and a wetted area above 0".into());
        }
        if !(0.0..=100.0).contains(&self.margin_pct) {
            return Err("the drag margin must be from 0 to 100 %".into());
        }
        if !(self.cdc_hull > 0.0 && self.cdc_hull <= 3.0 && self.cdc_fin > 0.0 && self.cdc_fin <= 3.0) {
            return Err("the cross-flow drag coefficients must be above 0 and not above 3".into());
        }
        Ok(())
    }

    /// The axial drag at `speed` (m/s), water density `rho` and kinematic viscosity `nu`.
    pub fn at(&self, speed: f64, rho: f64, nu: f64) -> Result<Value, String> {
        if !(speed > 0.0) {
            return Err("speed must be above 0".into());
        }
        let q = 0.5 * rho * speed * speed;
        let re = speed * self.hull.length / nu;
        let cf = ittc57(re)?;
        let (cd_hull, r_hull, mut r_fins);
        if let Some(ff) = self.cfd_form_factor.filter(|x| *x > 0.0) {
            cd_hull = cf * ff;
            r_hull = q * cd_hull * (self.hull.area + self.fins.iter().map(|f| f.area).sum::<f64>());
            r_fins = 0.0;
        } else {
            cd_hull = cf * hull_form_factor(self.hull.diameter / self.hull.length);
            r_hull = q * cd_hull * self.hull.area;
            r_fins = 0.0;
            for f in &self.fins {
                r_fins += q * ittc57(speed * f.chord / nu)? * fin_form_factor(f.tc) * f.area;
            }
        }
        let r_app: f64 = self.appendages.iter().map(|(_, a)| q * a).sum();
        let base = r_hull + r_fins + r_app;
        let m = base * self.margin_pct / 100.0;
        let total = base + m;
        Ok(json!({"speed": speed, "re": re, "cf": cf, "cd_hull": cd_hull, "hull": r_hull, "fins": r_fins,
                  "appendages": r_app, "margin": m, "total": total, "power": total * speed,
                  "cd_frontal": total / (q * self.hull.frontal())}))
    }

    pub fn total(&self, speed: f64, rho: f64, nu: f64) -> Result<f64, String> {
        Ok(n(&self.at(speed, rho, nu)?["total"]))
    }

    pub fn cross_flow(&self, v: f64, rho: f64) -> Value {
        let fs: f64 = self.fins.iter().map(|f| f.side).sum();
        let fp: f64 = self.fins.iter().map(|f| f.plan).sum();
        let side = self.cdc_hull * self.hull.projected() + self.cdc_fin * fs;
        let plan = self.cdc_hull * self.hull.projected() + self.cdc_fin * fp;
        let k = 0.5 * rho * v * v.abs();
        json!({"speed": v, "sway": k * side, "heave": k * plan, "cd_a_side": side, "cd_a_plan": plan,
               "hull_projected": self.hull.projected(), "fin_side": fs, "fin_plan": fp})
    }

    pub fn to_json(&self) -> Value {
        let h = &self.hull;
        json!({
            "hull": {"length": h.length, "diameter": h.diameter, "area": h.area, "names": h.names, "frontal": h.frontal(),
                     "projected": h.projected(), "form_factor": hull_form_factor(h.diameter / h.length)},
            "fins": self.fins.iter().map(|f| json!({"name": f.name, "area": f.area, "chord": f.chord, "tc": f.tc,
                "side": f.side, "plan": f.plan, "planform": f.planform(), "form_factor": fin_form_factor(f.tc)})).collect::<Vec<_>>(),
            "appendages": self.appendages.iter().map(|(c, a)| json!({"name": c, "cd_area": a})).collect::<Vec<_>>(),
            "margin_pct": self.margin_pct, "cdc_hull": self.cdc_hull, "cdc_fin": self.cdc_fin, "warnings": self.warnings,
        })
    }
}

/// ν (m²/s) of a water case at a depth.
pub fn nu(w: &Water, depth: f64) -> (f64, f64) {
    let (_, rho) = w.at_depth(depth);
    (rho, viscosity(w) / rho)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn viscosity_against_ittc() {
        let (_, nu_f) = nu(&Water::fresh(), 0.0);
        let (_, nu_s) = nu(&Water::seawater(), 0.0);
        assert!((nu_f / 1.1386e-6 - 1.0).abs() < 2e-3, "{nu_f}");
        assert!((nu_s / 1.1883e-6 - 1.0).abs() < 2e-3, "{nu_s}");
    }

    #[test]
    fn remus_bare_hull_in_the_prestero_band() {
        // V-33 (see tests/test_v33_drag.py): Myring REMUS L 1.386 m, D 0.191 m, S 0.72709 m².
        let m = DragModel { hull: Hull { length: 1.386, diameter: 0.191, area: 0.7270867, names: vec![] }, fins: vec![],
                            appendages: vec![], margin_pct: 0.0, cdc_hull: CDC_HULL, cdc_fin: CDC_FIN, warnings: vec![], cfd_form_factor: None };
        let (rho, nu) = nu(&Water::fresh(), 0.0);
        let r = m.total(1.5, rho, nu).unwrap();
        let cd = r / (0.5 * rho * 2.25 * 0.0285);
        assert!((0.11..=0.13).contains(&cd), "{cd}");
    }
}
