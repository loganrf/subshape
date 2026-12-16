//! Added mass by a source panel method (UW-61): the port of `subshape.panel` (Python). The
//! method is in that module. The plugin solves with GMRES (the matrix is of the second kind and
//! well conditioned) and keeps one N × N matrix, for the memory and the time limits of a plugin.

pub type V3 = [f64; 3];

const NEAR: f64 = 4.0;
const LEVELS: u32 = 2;
const PI4: f64 = 4.0 * std::f64::consts::PI;

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn mul(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

#[derive(Clone, Debug, Default)]
pub struct Panels {
    pub tri: Vec<[V3; 3]>,
    pub c: Vec<V3>,
    pub n: Vec<V3>,
    pub area: Vec<f64>,
}

impl Panels {
    pub fn new(tri: Vec<[V3; 3]>) -> Panels {
        let mut p = Panels::default();
        let big = tri.iter().map(|t| norm(cross(sub(t[1], t[0]), sub(t[2], t[0])))).fold(0.0, f64::max);
        for t in tri {
            let cr = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            let a2 = norm(cr);
            if a2 <= 1e-14 * big.max(1e-300) {
                continue;
            }
            p.c.push(mul(add(add(t[0], t[1]), t[2]), 1.0 / 3.0));
            p.n.push(mul(cr, 1.0 / a2));
            p.area.push(a2 / 2.0);
            p.tri.push(t);
        }
        p
    }

    pub fn len(&self) -> usize {
        self.tri.len()
    }

    pub fn is_empty(&self) -> bool {
        self.tri.is_empty()
    }

    pub fn total_area(&self) -> f64 {
        self.area.iter().sum()
    }

    /// Signed volume (positive: outward normals).
    pub fn volume(&self) -> f64 {
        (0..self.len()).map(|i| dot(self.c[i], self.n[i]) * self.area[i]).sum::<f64>() / 3.0
    }

    fn flip(&mut self) {
        for i in 0..self.len() {
            self.n[i] = mul(self.n[i], -1.0);
            self.tri[i].swap(1, 2);
        }
    }
}

/// Splits each triangle at the middle of its longest edge until no edge is longer than `h`
/// (as `panel.refine`).
pub fn refine(tri: Vec<[V3; 3]>, h: f64, max_panels: usize) -> Result<Vec<[V3; 3]>, String> {
    let mut stack = tri;
    let mut out = vec![];
    while let Some(t) = stack.pop() {
        let e: Vec<f64> = (0..3).map(|k| norm(sub(t[(k + 1) % 3], t[k]))).collect();
        let k = (0..3).fold(0, |b, i| if e[i] > e[b] { i } else { b });
        if e[k] <= h {
            out.push(t);
            continue;
        }
        let (a, b, c) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
        let m = mul(add(a, b), 0.5);
        stack.push([a, m, c]);
        stack.push([m, b, c]);
        if out.len() + stack.len() > max_panels {
            return Err(format!("more than {max_panels} panels: use fewer panels"));
        }
    }
    Ok(out)
}

/// The edge length that gives about `panels` panels (as `panel.panel_size`).
pub fn panel_size(area: f64, panels: usize) -> f64 {
    (4.0 * area / (3f64.sqrt() * panels as f64)).sqrt() * 1.8
}

fn subdivide(t: [V3; 3], levels: u32) -> Vec<[V3; 3]> {
    let mut v = vec![t];
    for _ in 0..levels {
        let mut w = Vec::with_capacity(v.len() * 4);
        for [a, b, c] in v {
            let (ab, bc, ca) = (mul(add(a, b), 0.5), mul(add(b, c), 0.5), mul(add(c, a), 0.5));
            w.extend([[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]);
        }
        v = w;
    }
    v
}

/// ∫ dS/r over a flat triangle from its own centroid (exact).
fn self_potential(t: &[V3; 3]) -> f64 {
    let c = mul(add(add(t[0], t[1]), t[2]), 1.0 / 3.0);
    let mut s = 0.0;
    for k in 0..3 {
        let (a, b) = (t[k], t[(k + 1) % 3]);
        let (ra, rb) = (norm(sub(a, c)), norm(sub(b, c)));
        let e = sub(b, a);
        let l = norm(e);
        let tt = dot(sub(c, a), e) / (l * l);
        let d = norm(sub(c, add(a, mul(e, tt))));
        s += d * ((ra + rb + l) / (ra + rb - l)).ln();
    }
    s
}

/// The sub-triangle centroids of each panel (for the near panels).
fn sub_points(p: &Panels) -> Vec<Vec<V3>> {
    p.tri.iter().map(|t| subdivide(*t, LEVELS).iter().map(|s| mul(add(add(s[0], s[1]), s[2]), 1.0 / 3.0)).collect()).collect()
}

/// G_ij (potential) and K_ij (normal velocity) of panel j at the centroid of panel i.
fn gk(p: &Panels, subs: &[Vec<V3>], i: usize, j: usize) -> (f64, f64) {
    if i == j {
        return (-self_potential(&p.tri[i]) / PI4, 0.5);
    }
    let d = sub(p.c[i], p.c[j]);
    let r = norm(d);
    if r >= NEAR * p.area[j].sqrt() {
        return (-p.area[j] / (PI4 * r), p.area[j] * dot(d, p.n[i]) / (PI4 * r * r * r));
    }
    let sa = p.area[j] / subs[j].len() as f64;
    let (mut g, mut k) = (0.0, 0.0);
    for q in &subs[j] {
        let dd = sub(p.c[i], *q);
        let rr = norm(dd);
        g += 1.0 / rr;
        k += dot(dd, p.n[i]) / (rr * rr * rr);
    }
    (-sa * g / PI4, sa * k / PI4)
}

/// Restarted GMRES on a dense row-major matrix.
fn gmres(a: &[f64], n: usize, b: &[f64], tol: f64) -> Result<Vec<f64>, String> {
    let m = 40;
    let mut x = vec![0.0; n];
    let bn = b.iter().map(|v| v * v).sum::<f64>().sqrt();
    if bn == 0.0 {
        return Ok(x);
    }
    let matvec = |v: &[f64]| -> Vec<f64> { (0..n).map(|i| a[i * n..(i + 1) * n].iter().zip(v).map(|(p, q)| p * q).sum()).collect() };
    for _restart in 0..50 {
        let ax = matvec(&x);
        let r: Vec<f64> = (0..n).map(|i| b[i] - ax[i]).collect();
        let beta = r.iter().map(|v| v * v).sum::<f64>().sqrt();
        if beta <= tol * bn {
            return Ok(x);
        }
        let mut v: Vec<Vec<f64>> = vec![r.iter().map(|q| q / beta).collect()];
        let mut h = vec![vec![0.0; m]; m + 1];
        let (mut cs, mut sn) = (vec![0.0; m], vec![0.0; m]);
        let mut g = vec![0.0; m + 1];
        g[0] = beta;
        let mut k_used = 0;
        for k in 0..m {
            let mut w = matvec(&v[k]);
            for j in 0..=k {
                let hj: f64 = w.iter().zip(&v[j]).map(|(p, q)| p * q).sum();
                h[j][k] = hj;
                for (wi, vi) in w.iter_mut().zip(&v[j]) {
                    *wi -= hj * vi;
                }
            }
            let hn = w.iter().map(|q| q * q).sum::<f64>().sqrt();
            h[k + 1][k] = hn;
            for j in 0..k {
                let t = cs[j] * h[j][k] + sn[j] * h[j + 1][k];
                h[j + 1][k] = -sn[j] * h[j][k] + cs[j] * h[j + 1][k];
                h[j][k] = t;
            }
            let d = h[k][k].hypot(h[k + 1][k]);
            cs[k] = h[k][k] / d;
            sn[k] = h[k + 1][k] / d;
            h[k][k] = d;
            h[k + 1][k] = 0.0;
            g[k + 1] = -sn[k] * g[k];
            g[k] *= cs[k];
            k_used = k + 1;
            if g[k + 1].abs() <= tol * bn || hn == 0.0 {
                break;
            }
            v.push(w.iter().map(|q| q / hn).collect());
        }
        let mut y = vec![0.0; k_used];
        for i in (0..k_used).rev() {
            let s: f64 = (i + 1..k_used).map(|j| h[i][j] * y[j]).sum();
            y[i] = (g[i] - s) / h[i][i];
        }
        for (j, yj) in y.iter().enumerate() {
            for (xi, vi) in x.iter_mut().zip(&v[j]) {
                *xi += yj * vi;
            }
        }
    }
    Err("the panel method did not converge".into())
}

/// The 6 × 6 added-mass matrix (kg, kg·m, kg·m²) about `origin`, as `panel.added_mass`.
pub fn added_mass(mut p: Panels, rho: f64, origin: V3) -> Result<[[f64; 6]; 6], String> {
    let n = p.len();
    if n < 20 {
        return Err("the mesh has too few panels".into());
    }
    if p.volume() < 0.0 {
        p.flip();
    }
    let subs = sub_points(&p);
    let mut k = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            k[i * n + j] = gk(&p, &subs, i, j).1;
        }
    }
    let rhs: Vec<[f64; 6]> = (0..n).map(|i| {
        let rr = cross(sub(p.c[i], origin), p.n[i]);
        [p.n[i][0], p.n[i][1], p.n[i][2], rr[0], rr[1], rr[2]]
    }).collect();
    let mut sigma = vec![vec![0.0; n]; 6];
    for (m, s) in sigma.iter_mut().enumerate() {
        let b: Vec<f64> = rhs.iter().map(|r| r[m]).collect();
        *s = gmres(&k, n, &b, 1e-10)?;
    }
    drop(k);
    let mut a = [[0.0; 6]; 6];
    for i in 0..n {
        let mut phi = [0.0; 6];
        for j in 0..n {
            let g = gk(&p, &subs, i, j).0;
            for m in 0..6 {
                phi[m] += g * sigma[m][j];
            }
        }
        for (jj, row) in a.iter_mut().enumerate() {
            for (m, v) in row.iter_mut().enumerate() {
                *v -= rho * rhs[i][jj] * p.area[i] * phi[m];
            }
        }
    }
    let mut s = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..6 {
            s[i][j] = 0.5 * (a[i][j] + a[j][i]);
        }
    }
    Ok(s)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ellipsoid(a: f64, b: f64, c: f64, nt: usize, np: usize) -> Vec<[V3; 3]> {
        let pt = |i: usize, k: usize| -> V3 {
            let t = std::f64::consts::PI * i as f64 / nt as f64;
            let p = 2.0 * std::f64::consts::PI * (k % np) as f64 / np as f64;
            [a * t.cos(), b * t.sin() * p.cos(), c * t.sin() * p.sin()]
        };
        let mut v = vec![];
        for i in 0..nt {
            for k in 0..np {
                let (p00, p01, p10, p11) = (pt(i, k), pt(i, k + 1), pt(i + 1, k), pt(i + 1, k + 1));
                if i + 1 < nt {
                    v.push([p00, p10, p11]);
                }
                if i > 0 {
                    v.push([p00, p11, p01]);
                }
            }
        }
        v
    }

    #[test]
    fn sphere_added_mass() {
        let p = Panels::new(ellipsoid(1.0, 1.0, 1.0, 12, 24));
        let a = added_mass(p, 1000.0, [0.0; 3]).unwrap();
        let m = 0.5 * 1000.0 * 4.0 / 3.0 * std::f64::consts::PI;
        for k in 0..3 {
            assert!((a[k][k] / m - 1.0).abs() < 0.04, "{}", a[k][k] / m);
        }
    }

    #[test]
    fn refine_splits_long_edges() {
        let t = vec![[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.1, 0.0]]];
        let r = refine(t, 0.2, 100).unwrap();
        let area: f64 = r.iter().map(|t| norm(cross(sub(t[1], t[0]), sub(t[2], t[0]))) / 2.0).sum();
        assert!((area - 0.05).abs() < 1e-12);
        assert!(r.iter().all(|t| (0..3).all(|k| norm(sub(t[(k + 1) % 3], t[k])) <= 0.2)));
    }
}
