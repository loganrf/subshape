//! Water cases and density against depth (spec UW-21). The plugin cannot load gsw, so it
//! carries a TEOS-10 table ρ(S, T, p) that the Python package makes (`water_table.rs`) and
//! interpolates it (trilinear; within 2e-5 of gsw on the table's range). The pressure at a depth
//! is the integral of ρ·g down the water column (4th-order Runge-Kutta, steps of at most 5 m), as
//! in `subshape.water`.

use serde_json::{Value, json};

use crate::water_table as tb;

/// Standard gravity (m/s²).
pub const G: f64 = 9.80665;
/// Absolute Salinity (g/kg) of standard seawater of Practical Salinity 35.
pub const SA_STANDARD: f64 = 35.16504;
/// The deepest depth (m) that the table covers with a margin.
pub const MAX_DEPTH: f64 = 6500.0;

#[derive(Clone, Debug, PartialEq)]
pub struct Water {
    pub name: String,
    pub salinity: f64,
    pub temperature: f64,
}

impl Water {
    pub fn new(name: &str, salinity: f64, temperature: f64) -> Result<Water, String> {
        if !(0.0..=42.0).contains(&salinity) {
            return Err(format!("salinity {salinity} g/kg is outside 0 to 42 g/kg"));
        }
        if !(-2.0..=40.0).contains(&temperature) {
            return Err(format!("temperature {temperature} °C is outside -2 to 40 °C"));
        }
        Ok(Water { name: name.to_string(), salinity, temperature })
    }

    pub fn fresh() -> Water {
        Water { name: "fresh water".into(), salinity: 0.0, temperature: 15.0 }
    }

    pub fn seawater() -> Water {
        Water { name: "seawater".into(), salinity: SA_STANDARD, temperature: 15.0 }
    }

    /// A preset by name, or None.
    pub fn preset(name: &str) -> Option<Water> {
        match name.trim().to_lowercase().as_str() {
            "fresh" | "freshwater" | "fresh water" => Some(Water::fresh()),
            "seawater" | "salt" | "sea" => Some(Water::seawater()),
            _ => None,
        }
    }

    /// ρ (kg/m³) at a gauge pressure (Pa).
    pub fn density_at_pressure(&self, p_pa: f64) -> f64 {
        rho(self.salinity, self.temperature, p_pa.max(0.0) / 1.0e4)
    }

    /// (gauge pressure Pa, ρ kg/m³) at a depth (m).
    pub fn at_depth(&self, depth: f64) -> (f64, f64) {
        let depth = depth.max(0.0);
        let n = (depth / 5.0).ceil().max(1.0) as usize;
        let h = depth / n as f64;
        let f = |q: f64| self.density_at_pressure(q) * G;
        let mut p = 0.0;
        for _ in 0..n {
            let k1 = f(p);
            let k2 = f(p + h * k1 / 2.0);
            let k3 = f(p + h * k2 / 2.0);
            let k4 = f(p + h * k3);
            p += h * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0;
        }
        (p, self.density_at_pressure(p))
    }

    pub fn to_json(&self) -> Value {
        json!({"name": self.name, "salinity": self.salinity, "temperature": self.temperature})
    }

    pub fn from_json(v: &Value) -> Result<Water, String> {
        if let Some(s) = v.as_str() {
            return Water::preset(s).ok_or_else(|| format!("unknown water {s:?}; the presets are fresh and seawater"));
        }
        Water::new(v["name"].as_str().unwrap_or("water"), v["salinity"].as_f64().unwrap_or(SA_STANDARD),
                   v["temperature"].as_f64().unwrap_or(15.0))
    }
}

fn locate(a: &[f64], x: f64) -> (usize, f64) {
    let n = a.len();
    let mut i = 0;
    while i + 2 < n && x > a[i + 1] {
        i += 1;
    }
    (i, (x - a[i]) / (a[i + 1] - a[i]))
}

/// ρ (kg/m³) from the table: S g/kg, T °C, p dbar.
pub fn rho(s: f64, t: f64, p: f64) -> f64 {
    let (i, fs) = locate(&tb::S, s);
    let (j, ft) = locate(&tb::T, t);
    let (k, fp) = locate(&tb::P, p);
    let (nt, np) = (tb::T.len(), tb::P.len());
    let at = |a: usize, b: usize, c: usize| tb::RHO[(a * nt + b) * np + c];
    let mut v = 0.0;
    for (di, wi) in [(0, 1.0 - fs), (1, fs)] {
        for (dj, wj) in [(0, 1.0 - ft), (1, ft)] {
            for (dk, wk) in [(0, 1.0 - fp), (1, fp)] {
                v += wi * wj * wk * at(i + di, j + dj, k + dk);
            }
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn surface_values() {
        // The same values as subshape.water (gsw): 999.10 and 1025.98 kg/m³ at 15 °C.
        assert!((Water::fresh().at_depth(0.0).1 - 999.103).abs() < 0.02);
        assert!((Water::seawater().at_depth(0.0).1 - 1025.976).abs() < 0.03);
    }

    #[test]
    fn seawater_at_1000_m() {
        // subshape.water: p = 10083161.79 Pa, ρ = 1030.405 kg/m³.
        let (p, r) = Water::seawater().at_depth(1000.0);
        assert!((p / 10083161.79 - 1.0).abs() < 2e-5, "{p}");
        assert!((r - 1030.405).abs() < 0.03, "{r}");
    }

    #[test]
    fn presets_and_limits() {
        assert_eq!(Water::preset("Fresh"), Some(Water::fresh()));
        assert!(Water::new("x", 50.0, 10.0).is_err());
        assert!(Water::from_json(&json!("lake")).is_err());
    }
}
