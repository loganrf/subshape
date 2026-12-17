//! The 6-DOF model in the Fossen form (UW-60 to UW-64): the port of `subshape.dof` (Python).
//! The method and the sources are in that module and in docs/dof.md.

use serde_json::{Value, json};

use crate::drag::DragModel;
use crate::panel::{self, Panels, V3};

pub type M3 = [[f64; 3]; 3];
pub type M6 = [[f64; 6]; 6];

const T: [f64; 6] = [1.0, -1.0, -1.0, 1.0, -1.0, -1.0];
pub const CYDB_PER_DEG: f64 = 0.003;
pub const FIN_E: f64 = 0.9;
pub const G: f64 = 9.80665;

fn t3(v: V3) -> V3 {
    [v[0], -v[1], -v[2]]
}

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn skew(v: V3) -> M3 {
    [[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]]
}

fn mm3(a: &M3, b: &M3) -> M3 {
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = (0..3).map(|k| a[i][k] * b[k][j]).sum();
        }
    }
    o
}

/// M → T M T with T = diag(1, −1, −1, 1, −1, −1) (ship frame to body frame).
fn to_body(a: &M6) -> M6 {
    let mut o = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..6 {
            o[i][j] = T[i] * a[i][j] * T[j];
        }
    }
    o
}

pub fn fin_lift_slope(aspect_ratio: f64) -> f64 {
    let are = 2.0 * aspect_ratio;
    1.0 / (1.0 / (2.0 * FIN_E * std::f64::consts::PI) + 1.0 / (std::f64::consts::PI * are))
}

/// Mass (kg), G (m, ship frame), inertia about G (kg·m², ship axes).
#[derive(Clone, Debug)]
pub struct RigidBody {
    pub mass: f64,
    pub cg: V3,
    pub inertia: M3,
}

/// (mass, centre, own inertia about its centre or None) → the whole, about G.
pub fn combine(parts: &[(f64, V3, Option<M3>)]) -> Result<RigidBody, String> {
    let m: f64 = parts.iter().map(|p| p.0).sum();
    if !(m > 0.0) {
        return Err("the design has no mass".into());
    }
    let mut cg = [0.0; 3];
    for p in parts {
        for k in 0..3 {
            cg[k] += p.0 * p.1[k] / m;
        }
    }
    let mut i = [[0.0; 3]; 3];
    for (mass, c, own) in parts {
        let r = sub(*c, cg);
        let rr = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
        for a in 0..3 {
            for b in 0..3 {
                i[a][b] += own.map(|o| o[a][b]).unwrap_or(0.0) + mass * (if a == b { rr } else { 0.0 } - r[a] * r[b]);
            }
        }
    }
    Ok(RigidBody { mass: m, cg, inertia: i })
}

/// M_RB about `origin` (ship frame), in the body frame (Fossen eq. 3.44).
pub fn m_rb(rb: &RigidBody, origin: V3) -> M6 {
    let rg = t3(sub(rb.cg, origin));
    let mut ig = rb.inertia;
    for a in 0..3 {
        for b in 0..3 {
            ig[a][b] *= T[a] * T[b];
        }
    }
    let s = skew(rg);
    let ss = mm3(&s, &s);
    let mut o = [[0.0; 6]; 6];
    for a in 0..3 {
        o[a][a] = rb.mass;
        for b in 0..3 {
            o[a][3 + b] = -rb.mass * s[a][b];
            o[3 + a][b] = rb.mass * s[a][b];
            o[3 + a][3 + b] = ig[a][b] - rb.mass * ss[a][b];
        }
    }
    o
}

/// Flat-plate strips for the fins (ship frame, about `origin`).
fn fin_added_mass(drag: &DragModel, rho: f64, origin: V3) -> M6 {
    let mut a = [[0.0; 6]; 6];
    for f in &drag.fins {
        let span = f.planform() / f.chord;
        let m = rho * std::f64::consts::PI * f.chord * f.chord / 4.0 * span;
        let tot = if f.side.hypot(f.plan) > 0.0 { f.side.hypot(f.plan) } else { 1.0 };
        let u = [0.0, f.side / tot, f.plan / tot];
        let r = sub(f.centre, origin);
        let w = cross(r, u);
        let g = [u[0], u[1], u[2], w[0], w[1], w[2]];
        for i in 0..6 {
            for j in 0..6 {
                a[i][j] += m * g[i] * g[j];
            }
        }
    }
    a
}

pub struct Inputs<'a> {
    pub hull: Vec<[V3; 3]>,
    pub drag: &'a DragModel,
    pub rb: &'a RigidBody,
    pub volume: f64,
    pub cb: V3,
    pub rho: f64,
    pub nu: f64,
    pub speed: f64,
    pub origin: &'a str,
    pub panels: usize,
    pub axis_z: f64,
    /// The `derivatives` of a CFD case (entry sub-cfd, UW-52), or null.
    pub cfd: &'a Value,
}

fn mat(a: &M6) -> Value {
    json!(a.iter().map(|r| r.to_vec()).collect::<Vec<_>>())
}

/// The model as `DofModel.as_dict` in Python.
pub fn model(i: &Inputs) -> Result<Value, String> {
    let mut notes: Vec<String> = vec![];
    let o = match i.origin {
        "cb" => i.cb,
        "cg" => i.rb.cg,
        t => return Err(format!("origin {t:?}: use cb or cg")),
    };
    let first = Panels::new(i.hull.clone());
    let h = panel::panel_size(first.total_area(), i.panels);
    let p = Panels::new(panel::refine(i.hull.clone(), h, 4 * i.panels)?);
    let npan = p.len();
    let a_hull = panel::added_mass(p.clone(), i.rho, o)?;
    let a_fin = fin_added_mass(i.drag, i.rho, o);
    let mut a = [[0.0; 6]; 6];
    for r in 0..6 {
        for c in 0..6 {
            a[r][c] = a_hull[r][c] + a_fin[r][c];
        }
    }
    let ma = to_body(&a);

    let k = 0.5 * i.rho;
    let d = i.drag;
    let (mut side, mut plan, mut side3, mut plan3) = (0.0, 0.0, 0.0, 0.0);
    // Panels with outward normals (as in the solve).
    let sgn = if p.volume() < 0.0 { -1.0 } else { 1.0 };
    let _ = sgn;
    for j in 0..p.len() {
        let x = (p.c[j][0] - o[0]).abs();
        let s = 0.5 * p.n[j][1].abs() * p.area[j];
        let q = 0.5 * p.n[j][2].abs() * p.area[j];
        side += s;
        plan += q;
        side3 += s * x * x * x;
        plan3 += q * x * x * x;
    }
    let (mut fs, mut fp, mut fs3, mut fp3, mut kp, mut fsx, mut fpx) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for f in &d.fins {
        let xf = f.centre[0] - o[0];
        let rf = f.centre[1].hypot(f.centre[2] - i.axis_z);
        fs += f.side;
        fp += f.plan;
        fs3 += f.side * xf.abs().powi(3);
        fp3 += f.plan * xf.abs().powi(3);
        fsx += f.side * xf;
        fpx += f.plan * xf;
        kp += f.planform() * rf.powi(3);
    }
    let rv = d.total(i.speed, i.rho, i.nu)?;
    let dq = json!({
        "X_uu": -rv / (i.speed * i.speed),
        "Y_vv": -k * (d.cdc_hull * side + d.cdc_fin * fs),
        "Z_ww": -k * (d.cdc_hull * plan + d.cdc_fin * fp),
        "K_pp": -k * d.cdc_fin * kp,
        "M_qq": -k * (d.cdc_hull * plan3 + d.cdc_fin * fp3),
        "N_rr": -k * (d.cdc_hull * side3 + d.cdc_fin * fs3),
    });

    let (l, dia) = (d.hull.length, d.hull.diameter);
    let ld = l / dia;
    if !(6.7..=10.0).contains(&ld) {
        notes.push(format!("body lift: l/d {ld:.2} is outside 6.7 to 10 (Hoerner's slope is for that range)"));
    }
    let cydb = CYDB_PER_DEG * ld * 180.0 / std::f64::consts::PI;
    let x_nose = p.tri.iter().flat_map(|t| t.iter().map(|v| v[0])).fold(f64::NEG_INFINITY, f64::max) - o[0];
    let x_cp = x_nose - 0.65 * l;
    let yl = -k * dia * dia * cydb;
    let body = json!({"C_ydbeta": cydb, "x_cp": x_cp, "Y_uv": yl, "Z_uw": yl, "N_uv": x_cp * yl, "M_uw": -x_cp * yl});
    let mut fins = json!({});
    if !d.fins.is_empty() {
        let nf = d.fins.len() as f64;
        let span = d.fins.iter().map(|f| f.planform() / f.chord).sum::<f64>() / nf;
        let mean_pl = d.fins.iter().map(|f| f.planform()).sum::<f64>() / nf;
        let aspect = span * span / mean_pl;
        let cla = fin_lift_slope(aspect);
        let x_s = if fs > 0.0 { fsx / fs } else { 0.0 };
        let x_p = if fp > 0.0 { fpx / fp } else { 0.0 };
        let y_uv = -k * cla * fs;
        let z_uw = -k * cla * fp;
        fins = json!({"C_Lalpha": cla, "aspect_ratio": aspect, "x_side": x_s, "x_plan": x_p,
                      "Y_uv": y_uv, "Y_ur": y_uv * x_s, "N_uv": x_s * y_uv, "N_ur": x_s * x_s * y_uv,
                      "Y_uudr": -y_uv, "N_uudr": -y_uv * x_s,
                      "Z_uw": z_uw, "Z_uq": -x_p * z_uw, "M_uw": -x_p * z_uw, "M_uq": x_p * x_p * z_uw,
                      "Z_uuds": z_uw, "M_uuds": -x_p * z_uw});
    }
    let mrb = m_rb(i.rb, o);
    let mut c = json!({"X_udot": -ma[0][0], "Y_vdot": -ma[1][1], "Z_wdot": -ma[2][2], "K_pdot": -ma[3][3],
                       "M_qdot": -ma[4][4], "N_rdot": -ma[5][5], "Y_rdot": -ma[1][5], "N_vdot": -ma[5][1],
                       "Z_qdot": -ma[2][4], "M_wdot": -ma[4][2]});
    for (key, v) in dq.as_object().into_iter().flatten() {
        c[key] = v.clone();
    }
    for key in ["Y_uv", "Z_uw", "N_uv", "M_uw"] {
        c[key] = json!(body[key].as_f64().unwrap_or(0.0) + fins[key].as_f64().unwrap_or(0.0));
    }
    let mut lift = json!({"body": body, "fins": fins});
    if i.cfd.is_object() {
        // UW-52: the CFD derivatives (about B) of the hull and fins together replace the empirical
        // body and fin lift. Moments move to the origin O: M_O = M_B + (r_B − r_O) × F.
        let dx = i.cb[0] - o[0];
        let mut used = vec![];
        for (fk, mk, sign) in [("Z_uw", "M_uw", -1.0), ("Y_uv", "N_uv", 1.0)] {
            if let (Some(fv), Some(mv)) = (i.cfd[fk].as_f64(), i.cfd[mk].as_f64()) {
                c[fk] = json!(fv);
                c[mk] = json!(mv + sign * dx * fv);
                used.extend([fk, mk]);
            }
        }
        let mut own = json!({});
        for k in ["Z_uw", "M_uw", "Y_uv", "N_uv", "form_factor"] {
            if !i.cfd[k].is_null() {
                own[k] = i.cfd[k].clone();
            }
        }
        lift["cfd"] = own;
        if !used.is_empty() {
            notes.push(format!("{} from the CFD case in place of the empirical lift", used.join(", ")));
        }
    }
    for key in ["Y_ur", "N_ur", "Z_uq", "M_uq", "Y_uudr", "N_uudr", "Z_uuds", "M_uuds"] {
        if !fins[key].is_null() {
            c[key] = fins[key].clone();
        }
    }
    let mut m = [[0.0; 6]; 6];
    for r in 0..6 {
        for cc in 0..6 {
            m[r][cc] = mrb[r][cc] + ma[r][cc];
        }
    }
    notes.push("C(nu) follows from M_RB and M_A (Fossen 2011, eq. 3.57 and 6.43)".into());
    Ok(json!({
        "model": "Fossen 6-DOF: M nu_dot + C(nu) nu + D(nu) nu + g(eta) = tau; M = M_RB + M_A",
        "frame": "body frame: x forward, y starboard, z down",
        "origin": i.origin, "origin_ship_m": o,
        "units": {"mass": "kg", "length": "m", "time": "s", "force": "N", "angle": "rad",
                  "M": "kg, kg*m, kg*m^2", "D_quadratic": "kg/m, kg*m^2/rad^2"},
        "mass": i.rb.mass, "volume": i.volume, "W": i.rb.mass * G, "B": i.rho * G * i.volume,
        "r_g": t3(sub(i.rb.cg, o)), "r_b": t3(sub(i.cb, o)),
        "M_RB": mat(&mrb), "M_A": mat(&ma), "M": mat(&m), "D_linear": mat(&[[0.0; 6]; 6]),
        "D_quadratic": dq, "lift": lift, "coefficients": c,
        "hull": {"panels": npan, "length": l, "diameter": dia, "panel_size": h},
        "water": {"density": i.rho, "nu": i.nu}, "reference_speed": i.speed, "notes": notes,
    }))
}

/// A small YAML writer (as `dof.to_yaml`).
pub fn to_yaml(v: &Value, indent: usize) -> String {
    let pad = " ".repeat(indent);
    let mut out: Vec<String> = vec![];
    let scalar = |x: &Value| -> String {
        match x {
            Value::Number(n) => {
                let f = n.as_f64().unwrap_or(f64::NAN);
                if n.is_f64() { format!("{f:?}") } else { n.to_string() }
            }
            Value::Bool(b) => b.to_string(),
            Value::Null => "null".into(),
            Value::String(s) => serde_json::to_string(s).unwrap_or_default(),
            other => other.to_string(),
        }
    };
    for (k, x) in v.as_object().into_iter().flatten() {
        match x {
            Value::Object(_) => {
                out.push(format!("{pad}{k}:"));
                let inner = to_yaml(x, indent + 2);
                if !inner.is_empty() {
                    out.push(inner);
                }
            }
            Value::Array(a) if a.first().is_some_and(Value::is_array) => {
                out.push(format!("{pad}{k}:"));
                for row in a {
                    let cells: Vec<String> = row.as_array().into_iter().flatten().map(scalar).collect();
                    out.push(format!("{pad}  - [{}]", cells.join(", ")));
                }
            }
            Value::Array(a) => {
                let cells: Vec<String> = a.iter().map(scalar).collect();
                out.push(format!("{pad}{k}: [{}]", cells.join(", ")));
            }
            _ => out.push(format!("{pad}{k}: {}", scalar(x))),
        }
    }
    out.join("\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn m_rb_of_a_point_below_the_origin() {
        // 10 kg, 0.1 m below O (ship z up): in the body frame z_g = +0.1.
        let rb = combine(&[(10.0, [0.0, 0.0, -0.1], None)]).unwrap();
        let m = m_rb(&rb, [0.0; 3]);
        assert!((m[0][4] - 1.0).abs() < 1e-12 && (m[4][0] - 1.0).abs() < 1e-12);
        assert!((m[3][3] - 0.1).abs() < 1e-12 && (m[4][4] - 0.1).abs() < 1e-12);
        for r in 0..6 {
            for c in 0..6 {
                assert!((m[r][c] - m[c][r]).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn fin_slope() {
        assert!((fin_lift_slope(1.105) / 3.12 - 1.0).abs() < 0.01);
    }

    #[test]
    fn yaml_rows() {
        let y = to_yaml(&json!({"a": 1.5, "M": [[1.0, 2.0], [3.0, 4.0]], "s": "x", "o": {"b": [1.0]}}), 0);
        assert!(y.contains("M:\n  - [1.0, 2.0]") && y.contains("o:\n  b: [1.0]"));
    }
}
