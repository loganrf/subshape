//! Speed, power and endurance (UW-40 to UW-45): the port of `subshape.performance` (Python).
//! The thrusters and the battery come from marinekit layer 1 (`marinekit_host::core`).

use serde_json::{Value, json};

use crate::drag::DragModel;
use marinekit_host::core::energy::{Battery, BatteryInput, Drive, MotorEta, battery_range};
use marinekit_host::core::thruster::{KNOT, Thruster, thruster_points};

pub const NM: f64 = 1.852;
pub const T200_V_MAX: f64 = 7.5;
pub const LEVELS: [f64; 5] = [10.0, 25.0, 50.0, 75.0, 100.0];
pub const T200_16V: &str = include_str!("../../../src/subshape/data/t200-16v.csv");
pub const T200_20V: &str = include_str!("../../../src/subshape/data/t200-20v.csv");

fn n(v: &Value) -> f64 {
    v.as_f64().unwrap_or(f64::NAN)
}

/// The thruster of the stored settings (entry `thruster`): source `t200-16`, `t200-20` or `csv`.
pub fn thruster(s: &Value) -> Result<Thruster, String> {
    let count = s["count"].as_f64().unwrap_or(1.0).round().max(0.0) as u32;
    let src = s["source"].as_str().unwrap_or("t200-16");
    let (text, volts, default_vmax) = match src {
        "t200-16" => (T200_16V.to_string(), Some(16.0), Some(T200_V_MAX)),
        "t200-20" => (T200_20V.to_string(), Some(20.0), Some(T200_V_MAX)),
        "csv" => (s["csv"].as_str().unwrap_or("").to_string(), s["voltage"].as_f64(), None),
        t => return Err(format!("unknown thruster source {t:?}")),
    };
    let v_max = s["v_max"].as_f64().or(default_vmax).ok_or("give the pitch speed v_max (kn) for a thruster CSV")?;
    Thruster::from_csv(&text, v_max, count, volts, None).map_err(|e| e.to_string())
}

/// The battery of the stored settings (entry `battery`).
pub fn battery(s: &Value) -> Result<Battery, String> {
    let o = |k: &str| s[k].as_f64();
    let energy = o("energy").ok_or("no battery: run the entry Battery")?;
    Battery::new(&BatteryInput {
        energy, voltage: o("voltage"), chemistry: s["chemistry"].as_str().map(str::to_string), dod: o("dod"),
        soh: o("soh"), temp_factor: o("temp_factor"), eta_bus: o("eta_bus"), c_rate: o("c_rate"), peukert: o("peukert"),
        rated_hours: o("rated_hours"), reserve: o("reserve"),
    }).map_err(|e| e.to_string())
}

fn thrust_net(th: &Thruster, v: f64, p: f64, w: f64, t: f64) -> f64 {
    th.count as f64 * th.thrust_at(v * (1.0 - w), p) * (1.0 - t)
}

/// m/s where the net thrust at `power` (W, each thruster) is equal to the drag (UW-40).
pub fn speed_at_power(m: &DragModel, th: &Thruster, power: f64, rho: f64, nu: f64, w: f64, t: f64) -> Result<f64, String> {
    if power <= 0.0 || th.t0(power) <= 0.0 {
        return Ok(0.0);
    }
    let (mut lo, mut hi) = (0.0, th.vmax_at(power) / (1.0 - w).max(1e-9));
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if thrust_net(th, mid, power, w, t) > m.total(mid, rho, nu)? {
            lo = mid;
        } else {
            hi = mid;
        }
        if hi - lo < 1e-9 {
            break;
        }
    }
    Ok(0.5 * (lo + hi))
}

pub struct Inputs<'a> {
    pub model: &'a DragModel,
    pub thruster: &'a Thruster,
    /// None: no endurance (no battery set).
    pub battery: Option<&'a Battery>,
    pub rho: f64,
    pub nu: f64,
    pub hotel_w: f64,
    pub w: f64,
    pub t: f64,
}

/// The table against speed (m/s), the power levels and the best range, as `Performance.as_dict`
/// in Python.
pub fn performance(i: &Inputs, speeds: &[f64]) -> Result<Value, String> {
    if !(0.0..1.0).contains(&i.w) || !(0.0..1.0).contains(&i.t) {
        return Err("wake fraction w and thrust deduction t: 0 to below 1".into());
    }
    if i.hotel_w < 0.0 {
        return Err("the hotel load must not be below 0".into());
    }
    let mut sp: Vec<f64> = speeds.iter().copied().filter(|v| *v > 0.0).collect();
    sp.sort_by(f64::total_cmp);
    let drags = sp.iter().map(|&v| i.model.at(v, i.rho, i.nu)).collect::<Result<Vec<Value>, String>>()?;
    let rows_in: Vec<(f64, f64, f64)> = sp.iter().zip(&drags).map(|(v, d)| (v / KNOT, n(&d["total"]) / 1000.0, n(&d["power"]) / 1000.0)).collect();
    let tp = thruster_points(&rows_in, i.thruster, i.w, i.t, 0.0).map_err(|e| e.to_string())?;
    let drive = Drive { motor_rated: None, motor_eta: MotorEta::Constant(0.92), ctrl_eta: 0.97, hotel: i.hotel_w / 1000.0,
                        margin: 0.0, electrical: true };
    let pairs: Vec<(f64, Option<f64>)> = tp.iter().map(|q| (q.speed, q.pb_kw)).collect();
    let en = if let (true, Some(b)) = (pairs.iter().any(|p| p.1.is_some()), i.battery) {
        Some(battery_range(&pairs, b, &drive).map_err(|e| e.to_string())?)
    } else {
        None
    };
    let mut rows = vec![];
    for ((v, d), q) in sp.iter().zip(&drags).zip(&tp) {
        let e = en.as_ref().and_then(|en| en.points.iter().find(|p| (p.speed - q.speed).abs() < 1e-9));
        let mut notes: Vec<String> = q.notes.clone();
        if let Some(e) = e {
            notes.extend(e.notes.iter().cloned());
        }
        rows.push(json!({
            "speed": v, "speed_kn": v / KNOT, "drag": n(&d["total"]), "pe": n(&d["power"]), "thrust": q.thrust * 1000.0,
            "power": q.power_w, "p_elec": q.pb_kw.map(|x| x * 1000.0), "load_pct": q.load_pct,
            "p_draw": e.map(|e| e.p_draw_kw * 1000.0), "endurance_h": e.map(|e| e.endurance_h),
            "range_km": e.map(|e| e.range_nm * NM), "wh_per_km": e.map(|e| e.energy_per_nm * 1000.0 / NM), "notes": notes,
        }));
    }
    let best = en.as_ref().and_then(|en| en.best_range.as_ref()).map(|b| json!({
        "speed": b.speed_kn * KNOT, "speed_kn": b.speed_kn, "range_km": b.range_nm * NM,
        "wh_per_km": b.energy_per_nm * 1000.0 / NM, "from_fit": b.from_fit}));
    let mut levels = vec![];
    for pct in LEVELS {
        let p = i.thruster.max_power() * pct / 100.0;
        let v = speed_at_power(i.model, i.thruster, p, i.rho, i.nu, i.w, i.t)?;
        let p_draw = i.battery.map(|b| (i.thruster.count as f64 * p + i.hotel_w) / b.eta_bus);
        let hours = i.battery.zip(p_draw).map(|(b, pd)| b.endurance(pd / 1000.0));
        let drag = if v > 0.0 { i.model.total(v, i.rho, i.nu)? } else { 0.0 };
        levels.push(json!({"pct": pct, "power": p, "speed": v, "drag": drag, "p_draw": p_draw, "endurance_h": hours,
                           "range_km": hours.map(|h| h * v * 3.6)}));
    }
    let mut th = i.thruster.to_json();
    th["max_power"] = json!(i.thruster.max_power());
    th["max_thrust"] = json!(i.thruster.max_thrust());
    Ok(json!({"rows": rows, "levels": levels, "best": best, "battery": i.battery.map(Battery::to_json), "thruster": th,
              "hotel_w": i.hotel_w, "w": i.w, "t": i.t,
              "notes": en.as_ref().map(|e| e.notes.clone()).unwrap_or_default()}))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::drag::{CDC_FIN, CDC_HULL, Hull};

    #[test]
    fn v34_endurance_at_fixed_command() {
        // The 16 V row at 1700 µs; 2 thrusters, 12 W hotel, 0.5 kWh, k = 1, no reserve.
        let row = T200_16V.lines().find(|l| l.starts_with("1700,")).unwrap();
        let p: f64 = row.split(',').nth(4).unwrap().parse().unwrap();
        let th = thruster(&json!({"source": "t200-16", "count": 2})).unwrap();
        let b = battery(&json!({"energy": 0.5, "voltage": 14.8, "chemistry": "nmc", "dod": 100.0, "reserve": 0.0,
                                "peukert": 1.0, "eta_bus": 0.98})).unwrap();
        let hand = 0.5 * 1000.0 / ((2.0 * p + 12.0) / 0.98);
        let p_draw = (2.0 * p + 12.0) / b.eta_bus;
        assert!((b.endurance(p_draw / 1000.0) / hand - 1.0).abs() < 5e-3);
        let m = DragModel { hull: Hull { length: 1.2, diameter: 0.15, area: 0.5, names: vec![] }, fins: vec![], appendages: vec![],
                            margin_pct: 0.0, cdc_hull: CDC_HULL, cdc_fin: CDC_FIN, warnings: vec![], cfd_form_factor: None };
        let v = speed_at_power(&m, &th, p, 1025.0, 1.19e-6, 0.0, 0.0).unwrap();
        assert!((2.0 * th.thrust_at(v, p) / m.total(v, 1025.0, 1.19e-6).unwrap() - 1.0).abs() < 1e-6);
    }
}
