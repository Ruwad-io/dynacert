//! Tube construction in floating point (search layer, not a proof). Port of the research code
//! catalogue-cibles/sprott/tubes2s.py (`tube2`, straight slices only: `courbe = False`), n = 3.
//!
//! Integration: the generic Taylor jet (`flow::taylor_sparse`, f64) with dense output (one series per step).
//! Tangent vectors are transported backward along a stored forward trajectory: each forward step is replayed
//! backward from its stored state, so the backward flow never runs over long times (it would diverge along the
//! stable directions). The walls of the result are measured by `walls`; the exact judge (`graph`) decides.
use crate::flow::{eval_serie, SparseField};
use crate::orbits::{step_system, tangent_system, Rules as OrbitRules};
use crate::walls::{det, FloatField, Node};
use serde_json::{json, Value};

/// Dense trajectory: steps (t start, signed length, Taylor series of every component in the local time).
pub struct Path {
    steps: Vec<(f64, f64, Vec<Vec<f64>>)>,
}
impl Path {
    pub fn eval(&self, t: f64) -> Vec<f64> {
        // steps are ordered by time (increasing if forward, decreasing if backward)
        let k = match self.steps.binary_search_by(|(t0, h, _)| {
            let (a, b) = if *h >= 0.0 { (*t0, t0 + h) } else { (t0 + h, *t0) };
            if t < a {
                if *h >= 0.0 {
                    std::cmp::Ordering::Greater
                } else {
                    std::cmp::Ordering::Less
                }
            } else if t > b {
                if *h >= 0.0 {
                    std::cmp::Ordering::Less
                } else {
                    std::cmp::Ordering::Greater
                }
            } else {
                std::cmp::Ordering::Equal
            }
        }) {
            Ok(k) => k,
            Err(k) => k.min(self.steps.len() - 1),
        };
        let (t0, _, c) = &self.steps[k];
        c.iter().map(|s| eval_serie(s, t - t0)).collect()
    }
    pub fn end(&self) -> Vec<f64> {
        let (_, h, c) = self.steps.last().unwrap();
        c.iter().map(|s| eval_serie(s, *h)).collect()
    }
}

/// Integrate the system from u0 at time t0 to t1 (t1 < t0 allowed: the system is reversed).
fn integrate(
    sys: &SparseField<f64>,
    sys_rev: &SparseField<f64>,
    nn: usize,
    u0: &[f64],
    t0: f64,
    t1: f64,
    r: &OrbitRules,
) -> Path {
    let dir = if t1 >= t0 { 1.0 } else { -1.0 };
    let s = if dir > 0.0 { sys } else { sys_rev };
    let mut u = u0.to_vec();
    let mut t = t0;
    let mut steps = vec![];
    loop {
        let left = (t1 - t) * dir;
        if left <= 0.0 {
            break;
        }
        let (c, h) = step_system(s, &u, nn, r);
        let hh = h.min(left);
        // series in the local time τ = t − t_k: reversed system has series in −τ
        let cs: Vec<Vec<f64>> = if dir > 0.0 {
            c
        } else {
            c.into_iter()
                .map(|v| v.into_iter().enumerate().map(|(k, x)| if k % 2 == 1 { -x } else { x }).collect())
                .collect()
        };
        u = cs.iter().map(|v| eval_serie(v, dir * hh)).collect();
        steps.push((t, dir * hh, cs));
        t += dir * hh;
        if hh == left {
            break;
        }
    }
    Path { steps }
}

/// Polynomial systems derived from the field: the field and the field with one tangent vector, each with its
/// time reverse.
pub struct Systems {
    pub field: FloatField,
    plain: (SparseField<f64>, SparseField<f64>),
    tangent: (SparseField<f64>, SparseField<f64>),
}
fn reversed(s: &SparseField<f64>) -> SparseField<f64> {
    SparseField {
        n: s.n,
        num: s.num.iter().map(|c| c.iter().map(|(e, co)| (e.clone(), -co)).collect()).collect(),
        den: s.den.clone(),
        aux: s.aux.clone(),
    }
}
impl Systems {
    pub fn new(field: FloatField) -> Self {
        let n = field.n;
        let plain = SparseField { n, num: field.comp.clone(), den: vec![None; n], aux: vec![] };
        let tangent = tangent_system(&field, 1);
        // (forward, reversed): integrate takes the forward system first
        let (plain_rev, tangent_rev) = (reversed(&plain), reversed(&tangent));
        Systems { plain: (plain, plain_rev), tangent: (tangent, tangent_rev), field }
    }
}

/// Transport of a tangent vector along a stored trajectory `x` (field part only), from ta to tb, each step of `x`
/// replayed from its stored state. Returns the dense (x, w) pieces in time order of the transport.
fn transport(sy: &Systems, x: &Path, w0: &[f64], ta: f64, tb: f64, r: &OrbitRules) -> Path {
    let n = sy.field.n;
    let dir = if tb >= ta { 1.0 } else { -1.0 };
    let mut w = w0.to_vec();
    let mut t = ta;
    let mut steps = vec![];
    while (tb - t) * dir > 0.0 {
        // end of the forward step of x containing t in the direction of travel
        let bound = x
            .steps
            .iter()
            .map(|(t0, h, _)| if dir > 0.0 { t0 + h.max(0.0) } else { *t0 + h.min(0.0) })
            .chain(x.steps.iter().map(|(t0, _, _)| *t0))
            .filter(|&b| (b - t) * dir > 1e-15 * (1.0 + t.abs()))
            .fold(tb, |a, b| if (b - a) * dir < 0.0 { b } else { a });
        let mut u = x.eval(t)[..n].to_vec();
        u.extend_from_slice(&w);
        let tr = integrate(&sy.tangent.0, &sy.tangent.1, n, &u, t, bound, r);
        let last = tr.end();
        w = last[n..].to_vec();
        steps.extend(tr.steps);
        t = bound;
    }
    Path { steps }
}

/// Rules of the tube construction (Python PARAM of tubes2s).
#[derive(Clone, Debug)]
pub struct Rules {
    pub kappa: f64,
    pub theta: f64,
    pub bmin_rel: f64,
    pub smooth: f64,
    pub kappa_u: f64,
}
impl Rules {
    pub fn standard() -> Self {
        Rules { kappa: 0.3, theta: 0.5, bmin_rel: 0.02, smooth: 0.5, kappa_u: 0.0 }
    }
}
const TSTABLE: f64 = 4.0;

fn sp(x: f64, s: f64) -> f64 {
    // s · log(1 + e^{x/s}), as numpy.logaddexp(0, x/s)
    let y = x / s;
    s * if y > 0.0 { y + (-y).exp().ln_1p() } else { y.exp().ln_1p() }
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn nrm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

/// Cubic spline with not-a-knot ends on a uniform grid (scipy CubicSpline default), value only.
pub struct Spline {
    x0: f64,
    dx: f64,
    y: Vec<f64>,
    m: Vec<f64>,
}
impl Spline {
    pub fn new(x0: f64, dx: f64, y: Vec<f64>) -> Self {
        let n = y.len();
        assert!(n >= 4);
        // second derivatives M: M_{k−1} + 4 M_k + M_{k+1} = 6 (y_{k+1} − 2 y_k + y_{k−1}) / dx², k = 1..n−2;
        // not-a-knot: M_0 − 2 M_1 + M_2 = 0, M_{n−3} − 2 M_{n−2} + M_{n−1} = 0. Substitute M_0 = 2 M_1 − M_2 and
        // M_{n−1} = 2 M_{n−2} − M_{n−3}: tridiagonal system in M_1..M_{n−2}.
        let k = n - 2;
        let rhs: Vec<f64> = (1..n - 1).map(|j| 6.0 * (y[j + 1] - 2.0 * y[j] + y[j - 1]) / (dx * dx)).collect();
        let mut a = vec![1.0; k];
        let mut b = vec![4.0; k];
        let mut c = vec![1.0; k];
        b[0] = 6.0;
        c[0] = 0.0;
        b[k - 1] = 6.0;
        a[k - 1] = 0.0;
        // Thomas algorithm
        let mut cp = vec![0.0; k];
        let mut dp = vec![0.0; k];
        cp[0] = c[0] / b[0];
        dp[0] = rhs[0] / b[0];
        for j in 1..k {
            let den = b[j] - a[j] * cp[j - 1];
            cp[j] = c[j] / den;
            dp[j] = (rhs[j] - a[j] * dp[j - 1]) / den;
        }
        let mut mm = vec![0.0; n];
        mm[k] = dp[k - 1];
        for j in (0..k - 1).rev() {
            mm[j + 1] = dp[j] - cp[j] * mm[j + 2];
        }
        mm[0] = 2.0 * mm[1] - mm[2];
        mm[n - 1] = 2.0 * mm[n - 2] - mm[n - 3];
        Spline { x0, dx, y, m: mm }
    }
    pub fn eval(&self, x: f64) -> f64 {
        let n = self.y.len();
        let j = (((x - self.x0) / self.dx).floor().max(0.0) as usize).min(n - 2);
        let (xa, h) = (self.x0 + j as f64 * self.dx, self.dx);
        let (t, u) = ((x - xa) / h, 1.0 - (x - xa) / h);
        let (ma, mb) = (self.m[j], self.m[j + 1]);
        u * self.y[j] + t * self.y[j + 1] + h * h / 6.0 * ((u * u * u - u) * ma + (t * t * t - t) * mb)
    }
}

pub struct TubeInfo {
    pub lambda_u: f64,
    pub b_end_rel: f64,
    pub b_max_rel: f64,
}

fn mat_vec(j: &[Vec<f64>], v: &[f64]) -> Vec<f64> {
    j.iter().map(|row| dot(row, v)).collect()
}

/// Port of tube2 (courbe = False). x0 on the section {x_i = c}, eu the entry direction (component i zero).
#[allow(clippy::too_many_arguments)]
pub fn build_tube(
    sy: &Systems,
    i: usize,
    x0: &[f64],
    eu: &[f64],
    tt: f64,
    eta: f64,
    rho: f64,
    b0: f64,
    h: f64,
    p: &Rules,
) -> Result<(Vec<Node>, TubeInfo), String> {
    let n = sy.field.n;
    if n != 3 {
        return Err("tubes: n = 3 only for now".into());
    }
    let r = OrbitRules::standard();
    let f = |x: &[f64]| {
        let mut v = vec![0.0; n];
        sy.field.f(x, &mut v);
        v
    };
    let jac = |x: &[f64]| {
        let mut m = vec![vec![0.0; n]; n];
        sy.field.jac(x, &mut m);
        m
    };
    let mut u0 = x0.to_vec();
    u0.extend_from_slice(eu);
    let sol = integrate(&sy.tangent.0, &sy.tangent.1, n, &u0, 0.0, tt, &r);
    let last = sol.end();
    let (xt, wt) = (last[..n].to_vec(), last[n..].to_vec());
    let vt = f(&xt);
    let c1t: Vec<f64> = (0..n).map(|k| wt[k] - wt[i] / vt[i] * vt[k]).collect();
    let o: Vec<usize> = (0..n).filter(|&j| j != i).collect();
    let ts_ = TSTABLE * tt;
    let mut nt = vec![0.0; n];
    nt[o[0]] = -c1t[o[1]];
    nt[o[1]] = c1t[o[0]];
    let nn = nrm(&nt);
    nt.iter_mut().for_each(|x| *x /= nn);
    if ts_ > 0.0 {
        let fw = integrate(&sy.plain.0, &sy.plain.1, n, &xt, 0.0, ts_, &r);
        let mut g: Vec<f64> = [1.0, 2.0, 3.0].iter().map(|x| x / 14f64.sqrt()).collect();
        let mut t = ts_;
        while t > 0.0 {
            let t1 = (t - 1.0).max(0.0);
            g = transport(sy, &fw, &g, t, t1, &r).end()[n..].to_vec();
            let ng = nrm(&g);
            g.iter_mut().for_each(|x| *x /= ng);
            t = t1;
        }
        let gi = g[i] / vt[i];
        let g2: Vec<f64> = (0..n).map(|k| g[k] - gi * vt[k]).collect();
        let ng = nrm(&g2);
        nt = g2.iter().map(|x| x / ng).collect();
    }
    if det(&[&vt, &c1t, &nt]) < 0.0 {
        nt.iter_mut().for_each(|x| *x = -*x);
    }
    let bw = transport(sy, &sol, &nt, tt, 0.0, &r);
    let nf = 4001;
    let ts_f: Vec<f64> = (0..nf).map(|k| tt * k as f64 / (nf - 1) as f64).collect();
    let ws: Vec<Vec<f64>> = ts_f.iter().map(|&t| bw.eval(t)[n..].to_vec()).collect();
    let xs: Vec<Vec<f64>> = ts_f.iter().map(|&t| sol.eval(t)[..n].to_vec()).collect();
    let lw: Vec<f64> = ws.iter().map(|w| nrm(w).ln()).collect();
    let rr: Vec<f64> = ws.iter().zip(&xs).map(|(w, x)| dot(w, &mat_vec(&jac(x), w)) / dot(w, w)).collect();
    let s = p.smooth;
    let lmin = p.bmin_rel.ln();
    let mut lb = vec![0.0; nf];
    let d = |l: f64, q: f64| (1.0 + p.kappa) * sp(q, s) - p.theta * sp(-q, s) / (1.0 + (-(l - lmin) / 0.2).exp());
    for k in 0..nf - 1 {
        let dt = ts_f[k + 1] - ts_f[k];
        let k1 = d(lb[k], rr[k]);
        let k2 = d(lb[k] + dt * k1, rr[k + 1]);
        lb[k + 1] = lb[k] + dt * (k1 + k2) / 2.0;
    }
    let m: Vec<f64> = (0..nf).map(|k| lb[k] - (lw[k] - lw[0])).collect();
    let dx = tt / (nf - 1) as f64;
    let msp = Spline::new(0.0, dx, m.iter().map(|x| x - m[0]).collect());
    let mut nu = vec![0.0; nf];
    for k in 0..nf - 1 {
        nu[k + 1] = nu[k] + (ts_f[k + 1] - ts_f[k]) * (eta + p.kappa_u * sp(0.5 * (rr[k + 1] + rr[k]), s));
    }
    let nsp = Spline::new(0.0, dx, nu);
    let base = |t: f64| {
        let a = sol.eval(t);
        let x = a[..n].to_vec();
        let v = f(&x);
        let w = [a[n..].to_vec(), bw.eval(t)[n..].to_vec()];
        (x, v, w)
    };
    let (_, v0, w0) = base(0.0);
    let (_, vte, wte) = base(tt);
    let hz0 = [w0[0][i] / v0[i], w0[1][i] / v0[i]];
    let hzt = [wte[0][i] / vte[i], wte[1][i] / vte[i]];
    let or0 = [dot(&w0[0], &v0) / dot(&v0, &v0), dot(&w0[1], &v0) / dot(&v0, &v0)];
    let ort = [dot(&wte[0], &vte) / dot(&vte, &vte), dot(&wte[1], &vte) / dot(&vte, &vte)];
    let nrm0: Vec<f64> = (0..2).map(|k| nrm(&(0..n).map(|c| w0[k][c] - hz0[k] * v0[c]).collect::<Vec<_>>())).collect();
    let tau = (0.1 * tt / 1.5).min(tt / 4.0);
    let bs = |u: f64| {
        if u <= 0.0 {
            0.0
        } else if u >= 1.0 {
            1.0
        } else {
            u * u * u * (10.0 - 15.0 * u + 6.0 * u * u)
        }
    };
    let cols = |t: f64| -> Vec<f64> {
        let (_, v, w) = base(t);
        let vv = dot(&v, &v);
        let al: Vec<f64> = (0..2)
            .map(|k| {
                dot(&w[k], &v) / vv
                    + (hz0[k] - or0[k]) * bs((tau - t) / tau)
                    + (hzt[k] - ort[k]) * bs((t - (tt - tau)) / tau)
            })
            .collect();
        let e1 = rho * (-nsp.eval(t)).exp() / nrm0[0];
        let e2 = b0 * msp.eval(t).exp() / nrm0[1];
        let mut out: Vec<f64> = (0..n).map(|c| e1 * (w[0][c] - al[0] * v[c])).collect();
        out.extend((0..n).map(|c| e2 * (w[1][c] - al[1] * v[c])));
        out
    };
    let nn_ = (tt / h).ceil() as usize;
    let eps = (2e-4f64).min(tt / nn_ as f64 / 20.0);
    let mut nodes = vec![];
    for k in 0..=nn_ {
        let t = tt * k as f64 / nn_ as f64;
        let (x, v, _) = base(t);
        let vd = mat_vec(&jac(&x), &v);
        let (c, d1, d2): (Vec<f64>, Vec<f64>, Vec<f64>);
        let comb = |fv: &[Vec<f64>], w: [f64; 5], div: f64| -> Vec<f64> {
            (0..2 * n).map(|q| (0..5).map(|j| w[j] * fv[j][q]).sum::<f64>() / div).collect()
        };
        if t - 2.0 * eps < 0.0 {
            let fv: Vec<Vec<f64>> = (0..5).map(|j| cols(t + eps * j as f64)).collect();
            d1 = comb(&fv, [-25.0, 48.0, -36.0, 16.0, -3.0], 12.0 * eps);
            d2 = comb(&fv, [35.0, -104.0, 114.0, -56.0, 11.0], 12.0 * eps * eps);
            c = fv[0].clone();
        } else if t + 2.0 * eps > tt {
            let fv: Vec<Vec<f64>> = (0..5).map(|j| cols(t - eps * (4 - j) as f64)).collect();
            d1 = comb(&fv, [3.0, -16.0, 36.0, -48.0, 25.0], 12.0 * eps);
            d2 = comb(&fv, [11.0, -56.0, 114.0, -104.0, 35.0], 12.0 * eps * eps);
            c = fv[4].clone();
        } else {
            let fv: Vec<Vec<f64>> = (0..5).map(|j| cols(t + eps * (j as f64 - 2.0))).collect();
            d1 = comb(&fv, [1.0, -8.0, 0.0, 8.0, -1.0], 12.0 * eps);
            d2 = comb(&fv, [-1.0, 16.0, -30.0, 16.0, -1.0], 12.0 * eps * eps);
            c = fv[2].clone();
        }
        nodes.push(Node {
            t,
            g: [x, v, vd],
            c: vec![
                [c[..n].to_vec(), d1[..n].to_vec(), d2[..n].to_vec()],
                [c[n..].to_vec(), d1[n..].to_vec(), d2[n..].to_vec()],
            ],
        });
    }
    let bt = nrm(&cols(tt)[n..]) / b0;
    let lu = nrm(&(0..n).map(|c| wte[0][c] - hzt[0] * vte[c]).collect::<Vec<_>>()) / nrm0[0];
    let bmax = lb.iter().cloned().fold(f64::NEG_INFINITY, f64::max).exp();
    Ok((nodes, TubeInfo { lambda_u: lu, b_end_rel: bt, b_max_rel: bmax }))
}

fn floats(v: &Value, n: usize, what: &str) -> Result<Vec<f64>, String> {
    let a = v.as_array().ok_or_else(|| format!("tubes: {what} must be a list"))?;
    if a.len() != n {
        return Err(format!("tubes: {what} of length {} instead of {n}", a.len()));
    }
    a.iter().map(|x| x.as_f64().ok_or_else(|| format!("tubes: {what}: number expected"))).collect()
}
fn num(d: &Value, key: &str) -> Result<f64, String> {
    d[key].as_f64().ok_or_else(|| format!("tubes: {key} missing"))
}

/// Command "tubes". Input: n (3), field (exact terms), i (section coordinate), x0 (start, on the section), e_u
/// (entry direction, component i zero), T (duration), eta (contraction rate asked of the unstable column),
/// rho and b0 (initial half-widths of the unstable and stable columns), h (node spacing in time).
/// Output: nodes [{t, g: [x, x', x''], c: [[c1, c1', c1''], [c2, c2', c2'']]}] (the input of "walls") and
/// info {lambda_u, b_end_rel, b_max_rel}.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let n = d["n"].as_u64().ok_or("tubes: n missing")? as usize;
    if n != 3 {
        return Err("tubes: n = 3 only for now".into());
    }
    let i = d["i"].as_u64().ok_or("tubes: i missing")? as usize;
    if i >= n {
        return Err("tubes: i ≥ n".into());
    }
    let (tt, h) = (num(d, "T")?, num(d, "h")?);
    if !(tt > 0.0 && h > 0.0 && h <= tt) {
        return Err("tubes: 0 < h ≤ T required".into());
    }
    let sy = Systems::new(FloatField::from_json(d, n)?);
    let (nodes, info) = build_tube(
        &sy,
        i,
        &floats(&d["x0"], n, "x0")?,
        &floats(&d["e_u"], n, "e_u")?,
        tt,
        num(d, "eta")?,
        num(d, "rho")?,
        num(d, "b0")?,
        h,
        &Rules::standard(),
    )?;
    let tri = |a: &[Vec<f64>; 3]| json!([a[0], a[1], a[2]]);
    Ok(json!({
        "nodes": nodes.iter().map(|x| json!({"t": x.t, "g": tri(&x.g), "c": x.c.iter().map(tri).collect::<Vec<_>>()})).collect::<Vec<_>>(),
        "info": {"lambda_u": info.lambda_u, "b_end_rel": info.b_end_rel, "b_max_rel": info.b_max_rel},
    }))
}
