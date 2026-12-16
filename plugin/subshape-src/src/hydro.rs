//! Submerged hydrostatics (UW-10 to UW-15) and the buoyancy budget at depth (UW-20 to UW-23).
//! The same method and signs as `subshape.hydro` (Python): no host calls here.

use serde_json::{Value, json};

use crate::water::{G, Water};

pub type V3 = [f64; 3];

#[derive(Clone, Debug)]
pub struct Volume {
    pub name: String,
    pub role: String,
    pub volume: f64,                 // m³
    pub centre: V3,                  // m, ship frame
    pub bulk_modulus: Option<f64>,   // Pa
    pub uptake_pct: Option<f64>,
    pub compliance: Option<f64>,     // m³/Pa
}

impl Volume {
    pub fn rigid(name: &str, role: &str, volume: f64, centre: V3) -> Volume {
        Volume { name: name.into(), role: role.into(), volume, centre, bulk_modulus: None, uptake_pct: None, compliance: None }
    }

    /// (volume m³, uptake volume of water m³) at a gauge pressure (Pa).
    pub fn at(&self, p: f64, p_rated: f64) -> (f64, f64) {
        let mut v = self.volume;
        if let Some(k) = self.bulk_modulus.filter(|k| *k > 0.0) {
            v *= 1.0 - p / k;
        }
        if let Some(c) = self.compliance {
            v -= c * p;
        }
        let up = match self.uptake_pct {
            Some(u) if u > 0.0 && p_rated > 0.0 => self.volume.abs() * u / 100.0 * (p / p_rated).min(1.0),
            _ => 0.0,
        };
        (v, up)
    }
}

#[derive(Clone, Debug)]
pub struct Mass {
    pub name: String,
    pub source: String,
    pub mass: f64,      // kg
    pub centre: V3,     // m
}

#[derive(Clone, Debug)]
pub struct Submerged {
    pub density: f64,
    pub volume: f64,
    pub b: V3,
    pub buoyancy: f64,
    pub mass: f64,
    pub g: V3,
    pub weight: f64,
    pub net: f64,
    pub net_kg: f64,
    pub net_pct: f64,
    pub band: (f64, f64),
    pub in_band: bool,
    pub bg: f64,
    pub r: V3,
    pub bg_length: f64,
    pub stable: bool,
    pub heel: f64,
    pub trim: f64,
    pub advice: Value,
    pub warnings: Vec<String>,
}

fn centre(items: &[(f64, V3)]) -> (f64, V3) {
    let tot: f64 = items.iter().map(|(w, _)| w).sum();
    if tot == 0.0 {
        return (0.0, [f64::NAN; 3]);
    }
    let mut c = [0.0; 3];
    for (w, x) in items {
        for k in 0..3 {
            c[k] += w * x[k] / tot;
        }
    }
    (tot, c)
}

/// Heel and trim (deg) at rest from r = B − G.
pub fn rest_angles(r: V3) -> (f64, f64) {
    let phi = r[1].atan2(r[2]);
    let theta = (-r[0]).atan2(r[1].hypot(r[2]));
    (phi.to_degrees(), theta.to_degrees())
}

pub fn submerged(volumes: &[Volume], masses: &[Mass], density: f64, band: (f64, f64), foam_density: f64)
    -> Result<Submerged, String> {
    let (vol, b) = centre(&volumes.iter().map(|v| (v.volume, v.centre)).collect::<Vec<_>>());
    if vol <= 0.0 {
        return Err("the design has no buoyant volume: give bodies a role (solid, envelope, foam ...)".into());
    }
    let (m, g) = centre(&masses.iter().map(|x| (x.mass, x.centre)).collect::<Vec<_>>());
    if m <= 0.0 {
        return Err("the design has no mass: give bodies a material or components the role mass-item".into());
    }
    let mut warnings = vec![];
    let fb = density * G * vol;
    let w = G * m;
    let net = fb - w;
    let net_kg = net / G;
    let pct = 100.0 * net_kg / m;
    let r = [b[0] - g[0], b[1] - g[1], b[2] - g[2]];
    let len = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
    let stable = r[2] > 0.0;
    let (heel, trim) = if stable { rest_angles(r) } else { (f64::NAN, f64::NAN) };
    if !stable {
        warnings.push("G is not below B: the craft is not stable submerged (it turns over)".to_string());
    }
    let in_band = band.0 <= pct && pct <= band.1;
    if !in_band {
        warnings.push(format!("net buoyancy {pct:+.2} % of the mass is outside the band {} to {} %", band.0, band.1));
    }
    let mut s = Submerged { density, volume: vol, b, buoyancy: fb, mass: m, g, weight: w, net, net_kg, net_pct: pct,
                            band, in_band, bg: r[2], r, bg_length: len, stable, heel, trim, advice: Value::Null, warnings };
    s.advice = advice(&s, foam_density);
    Ok(s)
}

/// The trim weight and foam advice (UW-15), as `subshape.hydro.advice`.
pub fn advice(s: &Submerged, foam_density: f64) -> Value {
    let target = (s.band.0 + s.band.1) / 2.0;
    let t = target / 100.0;
    let add = (s.density * s.volume - s.mass * (1.0 + t)) / (1.0 + t);
    let at = if add.abs() > 1e-6 * s.mass {
        json!([(s.b[0] * (s.mass + add) - s.g[0] * s.mass) / add, (s.b[1] * (s.mass + add) - s.g[1] * s.mass) / add])
    } else {
        Value::Null
    };
    let foam = if add < 0.0 && s.density > foam_density { -add * (1.0 + t) / (s.density - foam_density * (1.0 + t)) } else { 0.0 };
    json!({"target_pct": target, "ballast_kg": add, "ballast_at": at,
           "moment_x": s.mass * (s.b[0] - s.g[0]), "moment_y": s.mass * (s.b[1] - s.g[1]),
           "foam_volume": foam, "foam_density": foam_density})
}

impl Submerged {
    pub fn moment(&self, angle_deg: f64) -> f64 {
        self.buoyancy * self.bg_length * angle_deg.to_radians().sin()
    }

    pub fn to_json(&self) -> Value {
        let curve: Vec<Value> = (0..=36).map(|i| {
            let a = 5.0 * i as f64;
            json!({"angle": a, "moment": self.moment(a)})
        }).collect();
        let num = |x: f64| if x.is_finite() { json!(x) } else { Value::Null };
        json!({"density": self.density, "volume": self.volume, "centre_of_buoyancy": self.b, "buoyancy": self.buoyancy,
               "mass": self.mass, "centre_of_gravity": self.g, "weight": self.weight, "net": self.net,
               "net_kg": self.net_kg, "net_pct": self.net_pct, "band": [self.band.0, self.band.1],
               "in_band": self.in_band, "bg": self.bg, "bg_vector": self.r, "bg_length": self.bg_length,
               "stable": self.stable, "heel": num(self.heel), "trim": num(self.trim),
               "righting": self.buoyancy * self.bg_length, "advice": self.advice, "curve": curve,
               "warnings": self.warnings})
    }
}

/// One row of the depth budget.
pub fn depth_budget(volumes: &[Volume], masses: &[Mass], water: &Water, depths: &[f64], rated: f64)
    -> Result<Vec<Value>, String> {
    let (p_rated, _) = water.at_depth(rated);
    let mut rows = vec![];
    for &h in depths {
        let (p, rho) = water.at_depth(h);
        let mut vs = vec![];
        let mut ms: Vec<Mass> = masses.to_vec();
        let mut uptake = 0.0;
        for v in volumes {
            let (vol, up) = v.at(p, p_rated);
            vs.push(Volume::rigid(&v.name, &v.role, vol, v.centre));
            if up > 0.0 {
                ms.push(Mass { name: format!("{} (water uptake)", v.name), source: "uptake".into(), mass: rho * up, centre: v.centre });
                uptake += rho * up;
            }
        }
        let s = submerged(&vs, &ms, rho, (f64::NEG_INFINITY, f64::INFINITY), 0.0)?;
        let num = |x: f64| if x.is_finite() { json!(x) } else { Value::Null };
        rows.push(json!({"water": water.name, "depth": h, "pressure": p, "density": rho, "volume": s.volume,
                         "uptake": uptake, "net": s.net, "net_kg": s.net_kg, "net_pct": s.net_pct,
                         "heel": num(s.heel), "trim": num(s.trim), "stable": s.stable}));
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rest_angles_signs() {
        assert!(rest_angles([0.0, -0.01, 0.05]).0 < 0.0);
        assert!(rest_angles([-0.01, 0.0, 0.05]).1 > 0.0);
    }

    #[test]
    fn advice_balances() {
        let vols = [Volume::rigid("hull", "envelope", 0.02, [0.5, 0.0, 0.1])];
        let masses = [Mass { name: "a".into(), source: "x".into(), mass: 19.0, centre: [0.45, 0.01, 0.07] }];
        let s = submerged(&vols, &masses, 1025.0, (0.0, 2.0), 400.0).unwrap();
        let add = s.advice["ballast_kg"].as_f64().unwrap();
        let at = &s.advice["ballast_at"];
        let mut m2 = masses.to_vec();
        m2.push(Mass { name: "b".into(), source: "x".into(), mass: add, centre: [at[0].as_f64().unwrap(), at[1].as_f64().unwrap(), 0.05] });
        let s2 = submerged(&vols, &m2, 1025.0, (0.0, 2.0), 400.0).unwrap();
        assert!((s2.net_pct - 1.0).abs() < 1e-9);
        assert!(s2.heel.abs() < 1e-9 && s2.trim.abs() < 1e-9);
    }
}
