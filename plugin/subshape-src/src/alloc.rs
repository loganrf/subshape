//! Thrust allocation (UW-44) and tether drag (UW-35): the port of `subshape.allocation`.
//!
//! B (6 × n) is in the Fossen body frame (x forward, y starboard, z down) about the origin:
//! column j is [d_j; r_j × d_j]. The largest pure force or moment in each direction is a linear
//! programme (two-phase simplex, Bland's rule), the same as the Python package.

use serde_json::{Value, json};

use marinekit_host::core::thruster::Thruster;

pub type V3 = [f64; 3];
pub const DOF: [&str; 6] = ["X", "Y", "Z", "K", "M", "N"];
pub const DIRS: [&str; 3] = ["surge", "sway", "heave"];
/// The reverse thrust of the built-in T200 tables, as a fraction of the forward thrust.
pub const T200_REVERSE_16: f64 = 4.06948 / 5.24504;
pub const T200_REVERSE_20: f64 = 5.03563 / 6.72223;
pub const CN_TETHER: f64 = 1.2;
const EPS: f64 = 1e-9;

fn t3(v: V3) -> V3 {
    [v[0], -v[1], -v[2]]
}

fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

pub struct Unit {
    pub name: String,
    pub position: V3,
    pub axis: V3,
    pub forward: f64,
    pub reverse: f64,
    pub source: String,
    pub axis_from: String,
    pub thruster: Option<Thruster>,
}

impl Unit {
    /// (reverse, forward) at the advance speed `va` along the axis.
    pub fn limits(&self, va: f64) -> (f64, f64) {
        match &self.thruster {
            None => (self.reverse, self.forward),
            Some(th) => {
                let p = th.max_power();
                let t0 = th.t0(p);
                if t0 <= 0.0 {
                    return (0.0, 0.0);
                }
                (self.reverse * th.thrust_at((-va).max(0.0), p) / t0, self.forward * th.thrust_at(va.max(0.0), p) / t0)
            }
        }
    }

    pub fn to_json(&self) -> Value {
        json!({"name": self.name, "position": self.position, "axis": self.axis, "forward": self.forward,
               "reverse": self.reverse, "source": self.source, "axis_from": self.axis_from})
    }
}

/// B (6 rows of n) about `origin` (ship frame, m).
pub fn matrix(units: &[Unit], origin: V3) -> Vec<[f64; 6]> {
    units.iter().map(|u| {
        let d = t3(u.axis);
        let r = t3([u.position[0] - origin[0], u.position[1] - origin[1], u.position[2] - origin[2]]);
        let m = cross(r, d);
        [d[0], d[1], d[2], m[0], m[1], m[2]]
    }).collect()
}

fn pivot(t: &mut [Vec<f64>], basis: &mut [usize], r: usize, c: usize) {
    let p = t[r][c];
    for x in t[r].iter_mut() {
        *x /= p;
    }
    let row = t[r].clone();
    for (i, ti) in t.iter_mut().enumerate() {
        if i != r && ti[c] != 0.0 {
            let k = ti[c];
            for (a, b) in ti.iter_mut().zip(row.iter()) {
                *a -= k * b;
            }
        }
    }
    basis[r] = c;
}

fn simplex(t: &mut [Vec<f64>], basis: &mut [usize], m: usize, row: usize, allowed: usize) -> Result<bool, String> {
    let last = t[0].len() - 1;
    for _ in 0..10000 {
        let Some(c) = (0..allowed).find(|&j| t[row][j] < -EPS) else { return Ok(true) };
        let mut best: Option<(f64, usize)> = None;
        for i in 0..m {
            if t[i][c] > EPS {
                let q = t[i][last] / t[i][c];
                match best {
                    None => best = Some((q, i)),
                    Some((b, r)) => {
                        if q < b - EPS || ((q - b).abs() <= EPS && basis[i] < basis[r]) {
                            best = Some((q, i));
                        }
                    }
                }
            }
        }
        let Some((_, r)) = best else { return Ok(false) };
        pivot(t, basis, r, c);
    }
    Err("simplex: no convergence".into())
}

/// max c·u with a_eq u = 0 and lo ≤ u ≤ hi. None if not feasible.
pub fn bounded_lp(c: &[f64], a_eq: &[Vec<f64>], b_eq: &[f64], lo: &[f64], hi: &[f64]) -> Result<Option<Vec<f64>>, String> {
    let (n, me) = (c.len(), b_eq.len());
    let m = me + n;
    let nv = 2 * n + me;
    let mut t = vec![vec![0.0; nv + 1]; m + 2];
    let rhs: Vec<f64> = (0..me).map(|i| b_eq[i] - (0..n).map(|j| a_eq[i][j] * lo[j]).sum::<f64>()).collect();
    for i in 0..me {
        let sg = if rhs[i] < 0.0 { -1.0 } else { 1.0 };
        for j in 0..n {
            t[i][j] = sg * a_eq[i][j];
        }
        t[i][2 * n + i] = 1.0;
        t[i][nv] = sg * rhs[i];
    }
    for j in 0..n {
        t[me + j][j] = 1.0;
        t[me + j][n + j] = 1.0;
        t[me + j][nv] = hi[j] - lo[j];
    }
    let mut basis: Vec<usize> = (0..me).map(|i| 2 * n + i).chain((0..n).map(|j| n + j)).collect();
    for j in 0..n {
        t[m][j] = -c[j];
    }
    for i in 0..me {
        for j in 0..2 * n {
            t[m + 1][j] -= t[i][j];
        }
        t[m + 1][nv] -= t[i][nv];
    }
    simplex(&mut t, &mut basis, m, m + 1, nv)?;
    let scale = rhs.iter().fold(1.0f64, |a, x| a.max(x.abs()));
    if t[m + 1][nv] < -1e-9 * scale {
        return Ok(None);
    }
    for i in 0..m {
        if basis[i] >= 2 * n {
            match (0..2 * n).find(|&j| t[i][j].abs() > 1e-9) {
                None => t[i].iter_mut().for_each(|x| *x = 0.0),
                Some(j) => pivot(&mut t, &mut basis, i, j),
            }
        }
    }
    if !simplex(&mut t, &mut basis, m, m, 2 * n)? {
        return Err("the linear programme is unbounded".into());
    }
    let mut v = vec![0.0; nv];
    for (i, &b) in basis.iter().enumerate() {
        v[b] = t[i][nv];
    }
    Ok(Some((0..n).map(|j| lo[j] + v[j]).collect()))
}

/// The degrees of freedom left free: roll and pitch for `dofs` 4 (stable by BG), none for 6.
pub fn free_of(dofs: u32) -> &'static [usize] {
    if dofs == 4 { &[3, 4] } else { &[] }
}

/// The most `sign` · τ_k with the other components at zero (except those in `free`), and u.
pub fn pure_limit(b: &[[f64; 6]], k: usize, sign: f64, lo: &[f64], hi: &[f64], free: &[usize]) -> Result<(f64, Vec<f64>), String> {
    let n = b.len();
    if n == 0 {
        return Ok((0.0, vec![]));
    }
    let c: Vec<f64> = b.iter().map(|col| sign * col[k]).collect();
    let a: Vec<Vec<f64>> = (0..6).filter(|&i| i != k && !free.contains(&i)).map(|i| b.iter().map(|col| col[i]).collect()).collect();
    match bounded_lp(&c, &a, &vec![0.0; a.len()], lo, hi)? {
        None => Ok((0.0, vec![0.0; n])),
        Some(u) => {
            let val: f64 = c.iter().zip(&u).map(|(x, y)| x * y).sum();
            Ok((if val > 1e-9 { val } else { 0.0 }, u))
        }
    }
}

fn bounds(units: &[Unit], va: &dyn Fn(&Unit) -> f64) -> (Vec<f64>, Vec<f64>) {
    let l: Vec<(f64, f64)> = units.iter().map(|u| u.limits(va(u))).collect();
    (l.iter().map(|x| -x.0).collect(), l.iter().map(|x| x.1).collect())
}

pub fn limits(units: &[Unit], origin: V3, dofs: u32) -> Result<Vec<Value>, String> {
    let b = matrix(units, origin);
    let free = free_of(dofs);
    let (lo, hi) = bounds(units, &|_| 0.0);
    let mut out = vec![];
    for (k, name) in DOF.iter().enumerate() {
        for sign in [1.0, -1.0] {
            let fr: Vec<usize> = free.iter().copied().filter(|&f| f != k).collect();
            let (v, u) = pure_limit(&b, k, sign, &lo, &hi, &fr)?;
            let tau: Vec<f64> = (0..6).map(|i| {
                let x: f64 = b.iter().zip(&u).map(|(col, ui)| col[i] * ui).sum();
                if x.abs() > 1e-12 { x } else { 0.0 }
            }).collect();
            out.push(json!({"dof": name, "sign": sign as i32, "value": v, "u": u, "tau": tau}));
        }
    }
    Ok(out)
}

/// The speed in direction `k` (0 surge, 1 sway, 2 heave; body frame) and `sign`.
pub fn direction_speed(units: &[Unit], origin: V3, k: usize, sign: f64, drag_at: &dyn Fn(f64) -> f64, dofs: u32) -> Result<Value, String> {
    let b = matrix(units, origin);
    let mut e = [0.0; 3];
    e[k] = sign;
    let e_ship = t3(e);
    let force = |v: f64| -> Result<f64, String> {
        let (lo, hi) = bounds(units, &|u: &Unit| v * (u.axis[0] * e_ship[0] + u.axis[1] * e_ship[1] + u.axis[2] * e_ship[2]));
        Ok(pure_limit(&b, k, sign, &lo, &hi, free_of(dofs))?.0)
    };
    let dir = DIRS[k];
    if force(0.0)? <= 0.0 {
        return Ok(json!({"direction": dir, "sign": sign as i32, "speed": 0.0, "force": 0.0, "drag": 0.0}));
    }
    let v_hi = 10.0;
    if force(v_hi)? - drag_at(v_hi) > 0.0 {
        return Ok(json!({"direction": dir, "sign": sign as i32, "speed": v_hi, "force": force(v_hi)?, "drag": drag_at(v_hi), "capped": true}));
    }
    let (mut lo, mut hi) = (0.0, v_hi);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if force(mid)? - drag_at(mid) > 0.0 { lo = mid } else { hi = mid }
    }
    let v = 0.5 * (lo + hi);
    Ok(json!({"direction": dir, "sign": sign as i32, "speed": v, "force": force(v)?, "drag": drag_at(v)}))
}

/// The tether drag (N) at a current (m/s) normal to it, and the load at the craft (half).
pub fn tether(diameter: f64, length: f64, cn: f64, current: f64, rho: f64) -> Result<Value, String> {
    if !(diameter > 0.0 && length > 0.0) {
        return Err("the tether diameter and length must be above 0".into());
    }
    let d = 0.5 * rho * cn * diameter * length * current * current.abs();
    Ok(json!({"current": current, "drag": d, "load_at_craft": d / 2.0, "cd_area": cn * diameter * length, "density": rho}))
}

/// The most current from ahead that the craft holds with the tether: pure surge force (with thrust
/// drop) = craft drag + tether load at the craft.
pub fn hold_current(units: &[Unit], origin: V3, craft_drag: &dyn Fn(f64) -> f64, tether_load: &dyn Fn(f64) -> f64,
                    dofs: u32) -> Result<Value, String> {
    let b = matrix(units, origin);
    let margin = |v: f64| -> Result<(f64, f64, f64), String> {
        let (lo, hi) = bounds(units, &|u: &Unit| v * u.axis[0]);
        let f = pure_limit(&b, 0, 1.0, &lo, &hi, free_of(dofs))?.0;
        let need = craft_drag(v) + tether_load(v);
        Ok((f - need, f, need))
    };
    if margin(0.0)?.0 <= 0.0 {
        return Ok(json!({"current": 0.0, "force": 0.0, "need": 0.0}));
    }
    let (mut lo, mut hi) = (0.0, 5.0);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if margin(mid)?.0 > 0.0 { lo = mid } else { hi = mid }
    }
    let v = 0.5 * (lo + hi);
    let (_, f, need) = margin(v)?;
    Ok(json!({"current": v, "force": f, "need": need}))
}

/// The axis of the least moment of inertia (Jacobi), signed to point most to +x, +y or +z.
pub fn principal_axis(t: [[f64; 3]; 3]) -> V3 {
    let mut a = t;
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..100 {
        let (mut p, mut q, mut big) = (0, 1, 0.0);
        for i in 0..3 {
            for j in i + 1..3 {
                if a[i][j].abs() > big {
                    big = a[i][j].abs();
                    p = i;
                    q = j;
                }
            }
        }
        if big < 1e-15 * (a[0][0].abs() + a[1][1].abs() + a[2][2].abs()).max(1e-300) {
            break;
        }
        let th = 0.5 * (2.0 * a[p][q]).atan2(a[q][q] - a[p][p]);
        let (c, s) = (th.cos(), th.sin());
        let mut r = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        r[p][p] = c;
        r[q][q] = c;
        r[p][q] = s;
        r[q][p] = -s;
        // a = rᵀ a r, v = v r
        let mut ar = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                ar[i][j] = (0..3).map(|k| a[i][k] * r[k][j]).sum();
            }
        }
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] = (0..3).map(|k| r[k][i] * ar[k][j]).sum();
            }
        }
        let mut vr = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                vr[i][j] = (0..3).map(|k| v[i][k] * r[k][j]).sum();
            }
        }
        v = vr;
    }
    let k = (0..3).min_by(|&i, &j| a[i][i].partial_cmp(&a[j][j]).unwrap()).unwrap();
    let mut ax = [v[0][k], v[1][k], v[2][k]];
    let n = (ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]).sqrt();
    ax = ax.map(|x| x / n);
    let big = (0..3).max_by(|&i, &j| ax[i].abs().partial_cmp(&ax[j].abs()).unwrap()).unwrap();
    if ax[big] < 0.0 { ax.map(|x| -x) } else { ax }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit(p: V3, d: V3, f: f64, r: f64) -> Unit {
        Unit { name: "t".into(), position: p, axis: d, forward: f, reverse: r, source: "x".into(), axis_from: "property".into(), thruster: None }
    }

    #[test]
    fn v38_frame() {
        let (f, r, a, b, c, h) = (40.0, 30.0, 0.2, 0.15, 0.1, 0.05);
        let s = 0.5f64.sqrt();
        let units = vec![unit([a, b, 0.0], [s, -s, 0.0], f, r), unit([a, -b, 0.0], [s, s, 0.0], f, r),
                         unit([-a, b, 0.0], [s, s, 0.0], f, r), unit([-a, -b, 0.0], [s, -s, 0.0], f, r),
                         unit([0.0, c, h], [0.0, 0.0, 1.0], f, r), unit([0.0, -c, h], [0.0, 0.0, 1.0], f, r)];
        let l = limits(&units, [0.0; 3], 6).unwrap();
        let get = |d: &str, sg: i64| l.iter().find(|x| x["dof"] == d && x["sign"] == sg).unwrap()["value"].as_f64().unwrap();
        assert!((get("X", 1) - 4.0 * f * s).abs() < 1e-9);
        assert!((get("X", -1) - 4.0 * r * s).abs() < 1e-9);
        assert!((get("Y", 1) - 4.0 * r * s).abs() < 1e-9);
        assert!((get("Z", 1) - 2.0 * r).abs() < 1e-9);
        assert!((get("Z", -1) - 2.0 * f).abs() < 1e-9);
        assert!((get("K", 1) - 2.0 * r * c).abs() < 1e-9);
        assert_eq!(get("M", 1), 0.0);
        assert!((get("N", -1) - 4.0 * r * (a + b) * s).abs() < 1e-9);
    }

    #[test]
    fn axis_of_a_long_box() {
        // A box 30 × 30 × 90: the least inertia is about z.
        let t = [[90.0f64 * 90.0 + 900.0, 0.0, 0.0], [0.0, 8100.0 + 900.0, 0.0], [0.0, 0.0, 1800.0]];
        let a = principal_axis(t);
        assert!((a[2] - 1.0).abs() < 1e-12);
        let c = 0.5f64.sqrt();
        // The same tensor turned 45° about z, with the long axis along (1, 1, 0)/√2.
        let (l, s) = (1000.0, 5000.0);
        let t2 = [[0.5 * (l + s), 0.5 * (l - s), 0.0], [0.5 * (l - s), 0.5 * (l + s), 0.0], [0.0, 0.0, s]];
        let a2 = principal_axis(t2);
        assert!((a2[0] - c).abs() < 1e-9 && (a2[1] - c).abs() < 1e-9);
    }
}
