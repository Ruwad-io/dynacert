//! Wall control of a tube in floating point (search layer, not a proof).
//!
//! Port of `controle` / `controle_tube` (bibliotheque-g/outils/gtubes/tubes.py) and of `tube_margins`
//! (catalogue-cibles/m17/gp_murs.py, research repository), generalised to dimension n. A tube is a chain of nodes; between two nodes,
//! the core curve γ and the n − 1 transverse columns c_j are quintic Hermite interpolants of (value, first and
//! second derivative). The tube is X(s, z) = γ(s) + Σ_j σ_j z_j c_j(s), s ∈ [0, 1], z ∈ [−1, 1]^{n−1}, where σ is
//! a scale per column (the GP factors). On a grid of ng points per axis we solve, by Cramer's rule,
//! V(X) = W_0 ∂_s X + Σ_j W_j σ_j c_j, and report:
//! - D = min det(∂_s X, σ c) (the parametrisation must stay regular),
//! - T = min W_0 · h (the flow must move forward along the tube),
//! - for an unstable column (the first `u`): p = min W_j / h at z_j = +1, m = −max W_j / h at z_j = −1
//!   (the flow must leave through the face),
//! - for a stable column: p = −max W_j / h at z_j = +1, m = min W_j / h at z_j = −1 (it must enter).
//!
//! Positive margins are only an indication; the exact judge (`graph`) decides. Same grid and same formulas as
//! the Python code, so the values agree up to rounding (test: tests/walls.rs).
use crate::input;
use rayon::prelude::*;
use serde_json::{json, Value};

/// Polynomial field with f64 coefficients, sparse (monomials).
#[derive(Clone, Debug)]
pub struct FloatField {
    pub n: usize,
    pub comp: Vec<Vec<(Vec<usize>, f64)>>,
}
impl FloatField {
    pub fn from_json(d: &Value, n: usize) -> Result<Self, String> {
        let c = input::field(d, n)?;
        Ok(FloatField {
            n,
            comp: c.into_iter().map(|m| m.into_iter().map(|(e, q)| (e, q.to_f64())).collect()).collect(),
        })
    }
    pub fn f(&self, u: &[f64], out: &mut [f64]) {
        for (i, m) in self.comp.iter().enumerate() {
            let mut s = 0.0;
            for (e, c) in m {
                let mut t = *c;
                for (v, &k) in e.iter().enumerate() {
                    for _ in 0..k {
                        t *= u[v];
                    }
                }
                s += t;
            }
            out[i] = s;
        }
    }
    /// Jacobian matrix J[i][v] = ∂f_i/∂u_v
    pub fn jac(&self, u: &[f64], out: &mut [Vec<f64>]) {
        for (i, m) in self.comp.iter().enumerate() {
            for o in out[i].iter_mut() {
                *o = 0.0;
            }
            for (e, c) in m {
                for v in 0..self.n {
                    if e[v] == 0 {
                        continue;
                    }
                    let mut t = *c * e[v] as f64;
                    for (w, &k) in e.iter().enumerate() {
                        let k = if w == v { k - 1 } else { k };
                        for _ in 0..k {
                            t *= u[w];
                        }
                    }
                    out[i][v] += t;
                }
            }
        }
    }
}

/// Node of a tube: time t, core (value, derivative, second derivative), columns (same three each).
#[derive(Clone, Debug)]
pub struct Node {
    pub t: f64,
    pub g: [Vec<f64>; 3],
    pub c: Vec<[Vec<f64>; 3]>,
}

fn vector(v: &Value, n: usize) -> Result<Vec<f64>, String> {
    let a = v.as_array().ok_or("vector expected")?;
    if a.len() != n {
        return Err(format!("vector of length {} instead of {n}", a.len()));
    }
    a.iter().map(|x| x.as_f64().ok_or_else(|| "number expected".to_string())).collect()
}
fn triple(v: &Value, n: usize) -> Result<[Vec<f64>; 3], String> {
    let a = v.as_array().ok_or("triple (value, derivative, second derivative) expected")?;
    if a.len() != 3 {
        return Err("triple expected".into());
    }
    Ok([vector(&a[0], n)?, vector(&a[1], n)?, vector(&a[2], n)?])
}
pub fn nodes_json(v: &Value, n: usize) -> Result<Vec<Node>, String> {
    v.as_array()
        .ok_or("nodes: list expected")?
        .iter()
        .map(|x| {
            let c = x.get("c").unwrap_or(&x["C"]).as_array().ok_or("node: c missing")?;
            if c.len() != n - 1 {
                return Err(format!("node: {} columns instead of {}", c.len(), n - 1));
            }
            Ok(Node {
                t: x["t"].as_f64().ok_or("node: t missing")?,
                g: triple(&x["g"], n)?,
                c: c.iter().map(|y| triple(y, n)).collect::<Result<_, _>>()?,
            })
        })
        .collect()
}

/// Quintic Hermite coefficients a_0..a_5 in s ∈ [0, 1] (derivatives given in t, segment length h).
fn hermite5(a: &[Vec<f64>; 3], b: &[Vec<f64>; 3], h: f64) -> Vec<[f64; 6]> {
    (0..a[0].len())
        .map(|i| {
            let (p0, d0, dd0) = (a[0][i], a[1][i] * h, a[2][i] * h * h);
            let (p1, d1, dd1) = (b[0][i], b[1][i] * h, b[2][i] * h * h);
            let (a0, a1, a2) = (p0, d0, dd0 / 2.0);
            let (r0, r1, r2) = (p1 - a0 - a1 - a2, d1 - a1 - 2.0 * a2, dd1 - 2.0 * a2);
            [a0, a1, a2, 10.0 * r0 - 4.0 * r1 + r2 / 2.0, -15.0 * r0 + 7.0 * r1 - r2, 6.0 * r0 - 3.0 * r1 + r2 / 2.0]
        })
        .collect()
}
fn ev(c: &[[f64; 6]], s: f64) -> Vec<f64> {
    c.iter().map(|k| ((((k[5] * s + k[4]) * s + k[3]) * s + k[2]) * s + k[1]) * s + k[0]).collect()
}
fn dev(c: &[[f64; 6]], s: f64) -> Vec<f64> {
    c.iter().map(|k| (((5.0 * k[5] * s + 4.0 * k[4]) * s + 3.0 * k[3]) * s + 2.0 * k[2]) * s + k[1]).collect()
}

/// Determinant of the matrix whose columns are `col` (n columns of length n).
pub fn det(col: &[&[f64]]) -> f64 {
    let n = col.len();
    let mut m = vec![vec![0.0; n]; n];
    det_cols(n, |k| col[k], &mut m)
}

/// Same, with the columns given by a function and a work matrix (no allocation in the inner loop).
/// n = 3: explicit formula (the one numpy's cross/einsum uses); otherwise LU with partial pivoting.
fn det_cols<'a>(n: usize, col: impl Fn(usize) -> &'a [f64], m: &mut [Vec<f64>]) -> f64 {
    if n == 3 {
        let (a, b, c) = (col(0), col(1), col(2));
        return a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0]);
    }
    for j in 0..n {
        let c = col(j);
        for i in 0..n {
            m[i][j] = c[i];
        }
    }
    let mut d = 1.0;
    for k in 0..n {
        let p = (k..n).max_by(|&a, &b| m[a][k].abs().total_cmp(&m[b][k].abs())).unwrap();
        if m[p][k] == 0.0 {
            return 0.0;
        }
        if p != k {
            m.swap(p, k);
            d = -d;
        }
        d *= m[k][k];
        for i in k + 1..n {
            let f = m[i][k] / m[k][k];
            for j in k..n {
                m[i][j] -= f * m[k][j];
            }
        }
    }
    d
}

/// Margins of one tube for one set of column scales.
#[derive(Clone, Debug)]
pub struct Margins {
    pub d: f64,
    pub t: f64,
    /// (p, m) per column, in column order
    pub faces: Vec<(f64, f64)>,
    /// segment index of each worst value: d, t, then (p, m) per column
    pub segments: Vec<usize>,
}

fn segment(ch: &FloatField, n0: &Node, n1: &Node, scale: &[f64], u: usize, ng: usize) -> Margins {
    let n = ch.n;
    let h = n1.t - n0.t;
    let g = hermite5(&n0.g, &n1.g, h);
    let cs: Vec<Vec<[f64; 6]>> = (0..n - 1).map(|j| hermite5(&n0.c[j], &n1.c[j], h)).collect();
    let lin = |k: usize, a: f64, b: f64| if ng == 1 { a } else { a + (b - a) * k as f64 / (ng - 1) as f64 };
    let mut out = Margins {
        d: f64::INFINITY,
        t: f64::INFINITY,
        faces: vec![(f64::INFINITY, f64::INFINITY); n - 1],
        segments: vec![],
    };
    let mut vx = vec![0.0; n];
    let npts = ng.pow((n - 1) as u32);
    let (mut z, mut iz) = (vec![0.0; n - 1], vec![0usize; n - 1]);
    let (mut x, mut dt, mut w) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    let (mut cv, mut dcv) = (vec![vec![0.0; n]; n - 1], vec![vec![0.0; n]; n - 1]);
    let mut m = vec![vec![0.0; n]; n];
    for ks in 0..ng {
        let s = lin(ks, 0.0, 1.0);
        let (gs, dgs) = (ev(&g, s), dev(&g, s));
        for j in 0..n - 1 {
            for (i, v) in ev(&cs[j], s).into_iter().enumerate() {
                cv[j][i] = v * scale[j];
            }
            for (i, v) in dev(&cs[j], s).into_iter().enumerate() {
                dcv[j][i] = v * scale[j];
            }
        }
        for q in 0..npts {
            let mut r = q;
            for j in (0..n - 1).rev() {
                iz[j] = r % ng;
                z[j] = lin(iz[j], -1.0, 1.0);
                r /= ng;
            }
            x.copy_from_slice(&gs);
            dt.copy_from_slice(&dgs);
            for j in 0..n - 1 {
                for i in 0..n {
                    x[i] += cv[j][i] * z[j];
                    dt[i] += dcv[j][i] * z[j];
                }
            }
            ch.f(&x, &mut vx);
            // columns: dt, then the scaled transverse columns; column k replaced by V gives W_k (Cramer)
            let col = |k: usize, rep: Option<usize>| -> &[f64] {
                if rep == Some(k) {
                    &vx
                } else if k == 0 {
                    &dt
                } else {
                    &cv[k - 1]
                }
            };
            let dd = det_cols(n, |k| col(k, None), &mut m);
            out.d = out.d.min(dd);
            for (k, wk) in w.iter_mut().enumerate() {
                *wk = det_cols(n, |c| col(c, Some(k)), &mut m) / dd;
            }
            out.t = out.t.min(w[0] * h);
            for j in 0..n - 1 {
                let wj = w[j + 1];
                let f = &mut out.faces[j];
                if iz[j] == ng - 1 {
                    f.0 = f.0.min(if j < u { wj / h } else { -wj / h });
                }
                if iz[j] == 0 {
                    f.1 = f.1.min(if j < u { -wj / h } else { wj / h });
                }
            }
        }
    }
    out
}

/// Worst margins over the tube (min over segments), with the segment of each worst value.
pub fn tube_margins(ch: &FloatField, nodes: &[Node], scale: &[f64], u: usize, ng: usize) -> Margins {
    let par: Vec<Margins> =
        (0..nodes.len() - 1).into_par_iter().map(|k| segment(ch, &nodes[k], &nodes[k + 1], scale, u, ng)).collect();
    let n1 = ch.n - 1;
    let mut out = Margins {
        d: f64::INFINITY,
        t: f64::INFINITY,
        faces: vec![(f64::INFINITY, f64::INFINITY); n1],
        segments: vec![0; 2 + 2 * n1],
    };
    for (k, m) in par.iter().enumerate() {
        let update = |v: f64, target: &mut f64, idx: usize, seg: &mut Vec<usize>| {
            if v < *target {
                *target = v;
                seg[idx] = k;
            }
        };
        let mut seg = std::mem::take(&mut out.segments);
        update(m.d, &mut out.d, 0, &mut seg);
        update(m.t, &mut out.t, 1, &mut seg);
        for j in 0..n1 {
            update(m.faces[j].0, &mut out.faces[j].0, 2 + 2 * j, &mut seg);
            update(m.faces[j].1, &mut out.faces[j].1, 3 + 2 * j, &mut seg);
        }
        out.segments = seg;
    }
    out
}

/// Fixed rules of the command.
pub struct Rules {
    /// grid points per axis (Python value: 7)
    pub ng: usize,
}
impl Rules {
    pub fn standard() -> Self {
        Rules { ng: 7 }
    }
}

/// Command "walls". Input: n, field (exact terms, as for "graph"), nodes [{t, g: [x, x', x''], c: [[c, c', c''], …]}],
/// optional u (unstable columns, default 1), optional scales (list of scale vectors, default one vector of 1).
/// Output: for each scale vector, D, T, faces [{type, p, m}] and the worst segments.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let n = d["n"].as_u64().ok_or("walls: n missing")? as usize;
    if n < 2 {
        return Err("walls: n ≥ 2 required".into());
    }
    let ch = FloatField::from_json(d, n)?;
    let nodes = nodes_json(&d["nodes"], n)?;
    if nodes.len() < 2 {
        return Err("walls: at least two nodes".into());
    }
    let u = d.get("u").and_then(|x| x.as_u64()).unwrap_or(1) as usize;
    if u > n - 1 {
        return Err("walls: u > n − 1".into());
    }
    let scales: Vec<Vec<f64>> = match d.get("scales") {
        None => vec![vec![1.0; n - 1]],
        Some(e) => e
            .as_array()
            .ok_or("walls: scales must be a list")?
            .iter()
            .map(|x| vector(x, n - 1))
            .collect::<Result<_, _>>()?,
    };
    let r = Rules::standard();
    let res: Vec<Value> = scales
        .iter()
        .map(|scale| {
            let m = tube_margins(&ch, &nodes, scale, u, r.ng);
            json!({
                "D": m.d, "T": m.t,
                "faces": m.faces.iter().enumerate().map(|(j, (p, q))| json!({"type": if j < u {"U"} else {"S"}, "p": p, "m": q})).collect::<Vec<_>>(),
                "segments": m.segments,
            })
        })
        .collect();
    Ok(json!({ "margins": res }))
}
