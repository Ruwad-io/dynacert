//! Orbit search in floating point (search layer, not a proof): Poincaré return, saddle periodic orbits by
//! Newton on P^k − id, homoclinic points by an adaptive unstable curve.
//!
//! Port of the research code bibliotheque-g/outils/gtubes/section.py (Systeme.retour, iterer) and m17.py (selles,
//! homoclines_adapt), generalised to dimension n for the flow and the return map. The eigen-decomposition of the
//! return derivative is written for n − 1 = 2 only (closed form); other dimensions are refused until a dense
//! linear-algebra library is chosen.
//!
//! Integrator: the generic Taylor jet `flow::taylor_sparse` on f64, step from the last two coefficients
//! (Jorba–Zou rule); the variational equation Φ' = J(u) Φ is folded into the same polynomial system. Nothing here
//! is a proof: the exact judge (`graph`) decides.
use crate::flow::{eval_serie, taylor_sparse, SparseField};
use crate::walls::FloatField;
use serde_json::{json, Value};

/// Fixed rules (one value, one reason).
pub struct Rules {
    /// Taylor order: 20 terms give 1e-16 local error at the Jorba–Zou step
    pub order: usize,
    /// local tolerance (relative to max(1, |u|))
    pub tol: f64,
    /// time skipped before looking for a return (Python: tmin = 1e-3)
    pub tmin: f64,
    /// no return before this time: failure (Python: tmax = 200)
    pub tmax: f64,
    /// Newton iterations for P^k − id (Python: 30)
    pub newton_iter: usize,
}
impl Rules {
    pub fn standard() -> Self {
        Rules { order: 20, tol: 1e-16, tmin: 1e-3, tmax: 200.0, newton_iter: 30 }
    }
}

fn deriv_series(c: &[f64], t: f64) -> f64 {
    c.iter().enumerate().skip(1).rev().fold(0.0, |a, (k, &x)| a * t + k as f64 * x)
}

/// One Taylor step: series and step length (Jorba–Zou rule on the first `nn` components).
pub fn step_system(sys: &SparseField<f64>, u: &[f64], nn: usize, r: &Rules) -> (Vec<Vec<f64>>, f64) {
    let p = r.order;
    // a polynomial field (no denominator) never divides by zero: only by k + 1
    let c = taylor_sparse(sys, u, p).expect("polynomial field");
    let scale = u[..nn].iter().fold(1.0f64, |a, x| a.max(x.abs()));
    let norm = |k: usize| c[..nn].iter().fold(0.0f64, |a, s| a.max(s[k].abs()));
    let tol = r.tol * scale;
    let h = [p - 1, p]
        .iter()
        .map(|&k| {
            let a = norm(k);
            if a == 0.0 {
                f64::INFINITY
            } else {
                (tol / a).powf(1.0 / k as f64)
            }
        })
        .fold(f64::INFINITY, f64::min)
        * 0.9;
    (c, h.min(1.0))
}

/// Field augmented with k tangent vectors (columns of an n × k matrix W, W' = J(u) W), W_{ab} at n + a k + b.
pub fn tangent_system(ch: &FloatField, k: usize) -> SparseField<f64> {
    let n = ch.n;
    let pad = |e: &Vec<usize>| -> Vec<usize> { e.iter().copied().chain(std::iter::repeat_n(0, n * k)).collect() };
    let mut num: Vec<Vec<(Vec<usize>, f64)>> =
        ch.comp.iter().map(|cc| cc.iter().map(|(e, co)| (pad(e), *co)).collect()).collect();
    for a in 0..n {
        for b in 0..k {
            let mut l = vec![];
            for (e, co) in &ch.comp[a] {
                for cv in 0..n {
                    if e[cv] == 0 {
                        continue;
                    }
                    let mut ex = pad(e);
                    ex[cv] -= 1;
                    ex[n + cv * k + b] += 1;
                    l.push((ex, co * e[cv] as f64));
                }
            }
            num.push(l);
        }
    }
    let m = n + n * k;
    SparseField { n: m, num, den: vec![None; m] }
}

/// Flow of a polynomial field in dimension n, with optional variational equation.
pub struct Flow {
    pub field: FloatField,
    sys: SparseField<f64>,
    sys_var: SparseField<f64>,
    pub rules: Rules,
}
impl Flow {
    pub fn new(field: FloatField) -> Self {
        let n = field.n;
        let sys = SparseField { n, num: field.comp.clone(), den: vec![None; n] };
        let sys_var = tangent_system(&field, n);
        Flow { field, sys, sys_var, rules: Rules::standard() }
    }
    fn step(&self, u: &[f64], var: bool) -> (Vec<Vec<f64>>, f64) {
        step_system(if var { &self.sys_var } else { &self.sys }, u, self.field.n, &self.rules)
    }
    /// Integrate from u over time t ≥ 0.
    pub fn advance(&self, u: &[f64], t: f64, var: bool) -> Vec<f64> {
        let mut x = u.to_vec();
        let mut left = t;
        while left > 0.0 {
            let (c, h) = self.step(&x, var);
            let hh = h.min(left);
            x = c.iter().map(|s| eval_serie(s, hh)).collect();
            left -= hh;
        }
        x
    }
}

/// Poincaré section {x_i = c}, crossed in the direction `dir` (±1).
pub struct Section {
    pub i: usize,
    pub c: f64,
    pub dir: f64,
}

pub struct ReturnPoint {
    pub q: Vec<f64>,
    pub t: f64,
    /// derivative of the return in section coordinates ((n − 1) × (n − 1), row-major), if asked
    pub dp: Option<Vec<Vec<f64>>>,
}

impl Section {
    pub fn others(&self, n: usize) -> Vec<usize> {
        (0..n).filter(|&j| j != self.i).collect()
    }
    pub fn embed(&self, q: &[f64], n: usize) -> Vec<f64> {
        let mut x = vec![0.0; n];
        for (k, j) in self.others(n).into_iter().enumerate() {
            x[j] = q[k];
        }
        x[self.i] = self.c;
        x
    }
    /// First return to the section (Python Systeme.retour).
    pub fn first_return(&self, fl: &Flow, q: &[f64], var: bool) -> Option<ReturnPoint> {
        let n = fl.field.n;
        let mut u = self.embed(q, n);
        if var {
            for a in 0..n {
                for b in 0..n {
                    u.push(if a == b { 1.0 } else { 0.0 });
                }
            }
        }
        u = fl.advance(&u, fl.rules.tmin, var);
        let mut t = fl.rules.tmin;
        let g = |x: &[f64]| self.dir * (x[self.i] - self.c);
        while t < fl.rules.tmax {
            let (c, h) = fl.step(&u, var);
            let g0 = g(&u);
            let ci: Vec<f64> = c[self.i].iter().map(|x| x * self.dir).collect();
            let g1 = eval_serie(&ci, h) - self.dir * self.c;
            if g0 < 0.0 && g1 >= 0.0 {
                // crossing upward inside the step: Newton on the Taylor polynomial, safeguarded by bisection
                let (mut a, mut b) = (0.0, h);
                let mut s = h * (-g0) / (g1 - g0);
                for _ in 0..60 {
                    let v = eval_serie(&ci, s) - self.dir * self.c;
                    if v == 0.0 {
                        break;
                    }
                    if v < 0.0 {
                        a = s
                    } else {
                        b = s
                    }
                    let d = deriv_series(&ci, s);
                    let s2 = s - v / d;
                    let s_new = if d != 0.0 && s2 >= a && s2 <= b { s2 } else { 0.5 * (a + b) };
                    let done = s_new == s || (b - a) < 1e-17 * (1.0 + t);
                    s = s_new;
                    if done {
                        break;
                    }
                }
                let x: Vec<f64> = c.iter().map(|sr| eval_serie(sr, s)).collect();
                let o = self.others(n);
                let qn: Vec<f64> = o.iter().map(|&j| x[j]).collect();
                let dp = if var {
                    let mut v = vec![0.0; n];
                    fl.field.f(&x[..n], &mut v);
                    let w = |a: usize, b: usize| x[n + a * n + b];
                    // P_j = I − v e_iᵀ / v_i, M = (P_j W)[o, o]
                    Some(
                        o.iter()
                            .map(|&a| o.iter().map(|&b| w(a, b) - v[a] / v[self.i] * w(self.i, b)).collect())
                            .collect(),
                    )
                } else {
                    None
                };
                return Some(ReturnPoint { q: qn, t: t + s, dp });
            }
            u = c.iter().map(|sr| eval_serie(sr, h)).collect();
            t += h;
        }
        None
    }
    /// k returns, with the product of derivatives.
    pub fn iterate(&self, fl: &Flow, q: &[f64], k: usize, var: bool) -> Option<ReturnPoint> {
        let d = q.len();
        let mut q = q.to_vec();
        let mut t = 0.0;
        let mut m: Vec<Vec<f64>> = (0..d).map(|a| (0..d).map(|b| if a == b { 1.0 } else { 0.0 }).collect()).collect();
        for _ in 0..k {
            let r = self.first_return(fl, &q, var)?;
            q = r.q;
            t += r.t;
            if let Some(dp) = r.dp {
                m = (0..d).map(|a| (0..d).map(|b| (0..d).map(|c| dp[a][c] * m[c][b]).sum()).collect()).collect();
            }
        }
        Some(ReturnPoint { q, t, dp: if var { Some(m) } else { None } })
    }
}

/// Real eigen-decomposition of a 2 × 2 matrix, eigenvalues sorted by decreasing modulus; None if complex.
pub fn eigen2(m: &[Vec<f64>]) -> Option<([f64; 2], [[f64; 2]; 2])> {
    let (a, b, c, d) = (m[0][0], m[0][1], m[1][0], m[1][1]);
    let tr = a + d;
    let disc = (a - d) * (a - d) + 4.0 * b * c;
    if disc < 0.0 {
        return None;
    }
    let r = disc.sqrt();
    // stable formula for the two roots
    let l1 = if tr >= 0.0 { (tr + r) / 2.0 } else { (tr - r) / 2.0 };
    let det = a * d - b * c;
    let l2 = if l1 != 0.0 { det / l1 } else { 0.0 };
    let (l1, l2) = if l1.abs() >= l2.abs() { (l1, l2) } else { (l2, l1) };
    let vector = |l: f64| {
        let (x, y) = if (a - l).abs() + b.abs() >= (d - l).abs() + c.abs() { (b, l - a) } else { (l - d, c) };
        let nrm = (x * x + y * y).sqrt();
        if nrm == 0.0 {
            [1.0, 0.0]
        } else {
            [x / nrm, y / nrm]
        }
    };
    // columns: vec[:, 0] = unstable direction, vec[:, 1] = stable
    let (v1, v2) = (vector(l1), vector(l2));
    Some(([l1, l2], [[v1[0], v2[0]], [v1[1], v2[1]]]))
}

fn solve2(m: &[Vec<f64>], f: &[f64]) -> Option<[f64; 2]> {
    let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    if det == 0.0 || !det.is_finite() {
        return None;
    }
    Some([(f[0] * m[1][1] - m[0][1] * f[1]) / det, (m[0][0] * f[1] - m[1][0] * f[0]) / det])
}

pub struct Saddle {
    pub n: usize,
    pub q: Vec<f64>,
    pub lam: [f64; 2],
    pub vec: [[f64; 2]; 2],
    pub t: f64,
    /// distance of the orbit to the sampled attractor, divided by its diameter
    pub dist: f64,
}

fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// Saddle periodic orbits of the return P with period ≤ nmax, from close returns of `pts` (Python m17.selles).
pub fn saddles(fl: &Flow, s: &Section, pts: &[Vec<f64>], nmax: usize, ncand: usize) -> Result<Vec<Saddle>, String> {
    let n = fl.field.n;
    if n != 3 {
        return Err("orbits: saddles need n = 3 for now (2 × 2 eigen-decomposition)".into());
    }
    let d = n - 1;
    let lo: Vec<f64> = (0..d).map(|j| pts.iter().map(|p| p[j]).fold(f64::INFINITY, f64::min)).collect();
    let hi: Vec<f64> = (0..d).map(|j| pts.iter().map(|p| p[j]).fold(f64::NEG_INFINITY, f64::max)).collect();
    let diam = norm(&(0..d).map(|j| hi[j] - lo[j]).collect::<Vec<_>>()) + 1e-12;
    let mut res: Vec<Saddle> = vec![];
    for per in 1..=nmax {
        if pts.len() <= per {
            break;
        }
        let mut idx: Vec<(f64, usize)> = (0..pts.len() - per)
            .map(|k| (norm(&(0..d).map(|j| pts[k + per][j] - pts[k][j]).collect::<Vec<_>>()), k))
            .collect();
        // stable sort, as numpy's argsort (quicksort) may order ties differently: ties are rare in practice
        idx.sort_by(|a, b| a.0.total_cmp(&b.0));
        'cand: for &(_, k) in idx.iter().take(ncand) {
            let mut q = pts[k].clone();
            for _ in 0..fl.rules.newton_iter {
                let Some(r) = s.iterate(fl, &q, per, true) else { continue 'cand };
                let m = r.dp.unwrap();
                if m.iter().flatten().any(|x| !x.is_finite()) {
                    continue 'cand;
                }
                let f: Vec<f64> = (0..d).map(|j| r.q[j] - q[j]).collect();
                if norm(&f) < 1e-12 {
                    break;
                }
                let a: Vec<Vec<f64>> =
                    (0..d).map(|i| (0..d).map(|j| m[i][j] - if i == j { 1.0 } else { 0.0 }).collect()).collect();
                let Some(dq) = solve2(&a, &f) else { continue 'cand };
                if norm(&dq) > 0.2 * diam {
                    continue 'cand;
                }
                for j in 0..d {
                    q[j] -= dq[j];
                }
            }
            let Some(r) = s.iterate(fl, &q, per, true) else { continue };
            let m = r.dp.unwrap();
            if norm(&(0..d).map(|j| r.q[j] - q[j]).collect::<Vec<_>>()) > 1e-9
                || m.iter().flatten().any(|x| !x.is_finite())
            {
                continue;
            }
            let mut v = vec![0.0; n];
            fl.field.f(&s.embed(&q, n), &mut v);
            if norm(&v) < 1e-6 {
                continue; // an equilibrium lying on the section
            }
            let Some((lam, vec)) = eigen2(&m) else { continue };
            if !(lam[0].abs() > 1.05 && lam[1].abs() < 0.95) {
                continue;
            }
            let mut orb = vec![q.clone()];
            let mut x = q.clone();
            for _ in 0..per - 1 {
                let Some(r1) = s.iterate(fl, &x, 1, false) else { continue 'cand };
                x = r1.q;
                orb.push(x.clone());
            }
            if res.iter().any(|r| {
                per % r.n == 0
                    && orb
                        .iter()
                        .map(|o| norm(&(0..d).map(|j| o[j] - r.q[j]).collect::<Vec<_>>()))
                        .fold(f64::INFINITY, f64::min)
                        < 1e-6
            }) {
                continue;
            }
            let dist = orb
                .iter()
                .map(|o| {
                    pts.iter()
                        .map(|p| norm(&(0..d).map(|j| o[j] - p[j]).collect::<Vec<_>>()))
                        .fold(f64::INFINITY, f64::min)
                })
                .fold(0.0, f64::max)
                / diam;
            res.push(Saddle { n: per, q, lam, vec, t: r.t, dist });
        }
    }
    Ok(res)
}

/// Root of f on [a, b] with f(a) f(b) < 0 (Brent's method, as scipy.optimize.brentq), absolute tolerance xtol.
pub fn brent(f: impl Fn(f64) -> Option<f64>, a: f64, b: f64, xtol: f64) -> Option<f64> {
    let (mut a, mut b) = (a, b);
    let (mut fa, mut fb) = (f(a)?, f(b)?);
    if fa * fb > 0.0 {
        return None;
    }
    if fa == 0.0 {
        return Some(a);
    }
    if fb == 0.0 {
        return Some(b);
    }
    let (mut c, mut fc) = (a, fa);
    let (mut d, mut e) = (b - a, b - a);
    for _ in 0..200 {
        if fb * fc > 0.0 {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol = 2.0 * f64::EPSILON * b.abs() + 0.5 * xtol;
        let m = 0.5 * (c - b);
        if m.abs() <= tol || fb == 0.0 {
            return Some(b);
        }
        if e.abs() >= tol && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (mut p, mut q);
            if a == c {
                p = 2.0 * m * s;
                q = 1.0 - s;
            } else {
                let qq = fa / fc;
                let r = fb / fc;
                p = s * (2.0 * m * qq * (qq - r) - (b - a) * (r - 1.0));
                q = (qq - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if p > 0.0 {
                q = -q;
            } else {
                p = -p;
            }
            if 2.0 * p < (3.0 * m * q - (tol * q).abs()).min((e * q).abs()) {
                e = d;
                d = p / q;
            } else {
                d = m;
                e = m;
            }
        } else {
            d = m;
            e = m;
        }
        a = b;
        fa = fb;
        b += if d.abs() > tol { d } else { tol * m.signum() };
        fb = f(b)?;
    }
    Some(b)
}

fn inv2(m: &[[f64; 2]; 2]) -> [[f64; 2]; 2] {
    let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    [[m[1][1] / det, -m[0][1] / det], [-m[1][0] / det, m[0][0] / det]]
}
fn app2(m: &[[f64; 2]; 2], v: [f64; 2]) -> [f64; 2] {
    [m[0][0] * v[0] + m[0][1] * v[1], m[1][0] * v[0] + m[1][1] * v[1]]
}

/// Rules of the homoclinic search (Python homoclines_adapt defaults, with m17auto's values for mmax, npts_max).
pub struct HomoclinicRules {
    pub delta: f64,
    pub mmax: usize,
    pub frac: f64,
    pub rs: Option<f64>,
    pub npts_max: usize,
    pub nmin: usize,
    pub nh_max: usize,
    pub tmax_s: f64,
    /// largest unstable coordinate accepted at a root (a true root gives about 1e-11 on Sprott B)
    pub zero_tol: f64,
}
impl HomoclinicRules {
    pub fn standard() -> Self {
        HomoclinicRules {
            delta: 1e-3,
            mmax: 40,
            frac: 0.01,
            rs: None,
            npts_max: 4000,
            nmin: 24,
            nh_max: 12,
            tmax_s: 900.0,
            zero_tol: 1e-8,
        }
    }
}

/// A homoclinic point: x = p + s e_u (side = sign), after m simple returns on W^s_loc(p_j), b its stable coordinate.
#[derive(Clone, Debug)]
pub struct Homoclinic {
    pub side: f64,
    pub s: f64,
    pub m: usize,
    pub j: usize,
    pub b: f64,
}

/// Homoclinic points of the saddle (Python m17.homoclines_adapt). `lam`, `vec`: eigen-decomposition of DP^per at p
/// (columns of `vec`: unstable, stable), lam[0] > 0. Refused unless n = 3.
pub fn homoclinics(
    fl: &Flow,
    s: &Section,
    per: usize,
    p: &[f64],
    lam: [f64; 2],
    vec: [[f64; 2]; 2],
    r: &HomoclinicRules,
) -> Result<Vec<Homoclinic>, String> {
    use rayon::prelude::*;
    if fl.field.n != 3 {
        return Err("orbits: homoclinics need n = 3 for now".into());
    }
    if !(lam[0] > 0.0) {
        return Err("orbits: homoclinics need λ_u > 0 (take P^2)".into());
    }
    let t0 = std::time::Instant::now();
    let mut orb = vec![[p[0], p[1]]];
    let mut reps = vec![vec];
    let mut q = p.to_vec();
    for _ in 1..per {
        q = s.first_return(fl, &q, false).ok_or("orbits: no return along the periodic orbit")?.q;
        orb.push([q[0], q[1]]);
        let mj = s.iterate(fl, &q, per, true).ok_or("orbits: no return along the periodic orbit")?.dp.unwrap();
        let (_, w) = eigen2(&mj).ok_or("orbits: complex eigenvalues along the periodic orbit")?;
        let nc = |c: usize| (w[0][c] * w[0][c] + w[1][c] * w[1][c]).sqrt();
        let (n0, n1) = (nc(0), nc(1));
        reps.push([[w[0][0] / n0, w[0][1] / n1], [w[1][0] / n0, w[1][1] / n1]]);
    }
    let duals: Vec<[[f64; 2]; 2]> = reps.iter().map(inv2).collect();
    let eu = [vec[0][0], vec[1][0]];
    let ll = lam[0].ln();
    let nan = [f64::NAN, f64::NAN];
    let image = |x: [f64; 2], m: usize| -> [f64; 2] {
        match s.iterate(fl, &x, m, false) {
            Some(rr) => [rr.q[0], rr.q[1]],
            None => nan,
        }
    };
    let start = |side: f64, u: f64| -> [f64; 2] {
        let sc = side * r.delta * (ll * u).exp();
        [p[0] + sc * eu[0], p[1] + sc * eu[1]]
    };
    let finite = |v: &[f64; 2]| v[0].is_finite() && v[1].is_finite();
    let nrm = |a: [f64; 2]| (a[0] * a[0] + a[1] * a[1]).sqrt();
    let norm_p = nrm([p[0], p[1]]);
    let mut out: Vec<Homoclinic> = vec![];
    for side in [1.0, -1.0] {
        let mut uu: Vec<f64> = (0..r.nmin).map(|k| k as f64 / (r.nmin - 1) as f64).collect();
        let mut qq: Vec<Vec<[f64; 2]>> = uu.iter().map(|&u| vec![start(side, u)]).collect();
        for m in 1..=r.mmax {
            if t0.elapsed().as_secs_f64() > r.tmax_s {
                break;
            }
            let new_pts: Vec<[f64; 2]> =
                qq.par_iter().map(|q| if finite(&q[m - 1]) { image(q[m - 1], 1) } else { nan }).collect();
            for (k, x) in new_pts.into_iter().enumerate() {
                qq[k].push(x);
            }
            let ok: Vec<[f64; 2]> = qq.iter().map(|q| q[m]).filter(finite).collect();
            if ok.len() < 2 {
                break;
            }
            let mx = [
                ok.iter().map(|x| x[0]).fold(f64::NEG_INFINITY, f64::max),
                ok.iter().map(|x| x[1]).fold(f64::NEG_INFINITY, f64::max),
            ];
            let mn = [
                ok.iter().map(|x| x[0]).fold(f64::INFINITY, f64::min),
                ok.iter().map(|x| x[1]).fold(f64::INFINITY, f64::min),
            ];
            let diam = nrm([mx[0] - mn[0], mx[1] - mn[1]]) + 1e-12;
            let tol = r.frac * diam.max(norm_p * 0.05 + 1e-3);
            let mut full = false;
            let gap =
                |qq: &Vec<Vec<[f64; 2]>>, k: usize| nrm([qq[k + 1][m][0] - qq[k][m][0], qq[k + 1][m][1] - qq[k][m][1]]);
            for _ in 0..30 {
                let mut bad: Vec<usize> = (0..uu.len() - 1)
                    .filter(|&k| {
                        let g = gap(&qq, k);
                        (!g.is_finite() || g > tol) && uu[k + 1] - uu[k] > 1e-13
                    })
                    .collect();
                if bad.is_empty() {
                    break;
                }
                if uu.len() + bad.len() > r.npts_max {
                    full = true;
                    bad.truncate(r.npts_max.saturating_sub(uu.len()));
                }
                if bad.is_empty() {
                    break;
                }
                let um: Vec<f64> = bad.iter().map(|&k| 0.5 * (uu[k] + uu[k + 1])).collect();
                // images of the new points: m returns, kept at each level (same as the Python, one return at a time)
                let ims: Vec<Vec<[f64; 2]>> = um
                    .par_iter()
                    .map(|&u| {
                        let mut v = vec![start(side, u)];
                        for _ in 0..m {
                            let x = *v.last().unwrap();
                            v.push(if finite(&x) { image(x, 1) } else { nan });
                        }
                        v
                    })
                    .collect();
                let mut order: Vec<(usize, usize)> = bad.iter().copied().enumerate().collect();
                order.sort_by(|a, b| b.1.cmp(&a.1));
                for (t, k) in order {
                    uu.insert(k + 1, um[t]);
                    qq.insert(k + 1, ims[t].clone());
                }
                if full {
                    break;
                }
            }
            let rs = r.rs.unwrap_or(0.1 * diam.max(1e-3));
            for (j, (o, du)) in orb.iter().zip(&duals).enumerate() {
                let ab: Vec<[f64; 2]> = qq.iter().map(|q| app2(du, [q[m][0] - o[0], q[m][1] - o[1]])).collect();
                let found: Vec<Homoclinic> = (0..uu.len() - 1)
                    .into_par_iter()
                    .filter_map(|k| {
                        let (a0, a1) = (ab[k][0], ab[k + 1][0]);
                        if !(a0.is_finite() && a1.is_finite()) || a0 * a1 >= 0.0 {
                            return None;
                        }
                        if gap(&qq, k) > 2.0 * tol || ab[k][1].abs() > rs {
                            return None;
                        }
                        let f = |u: f64| {
                            let x = image(start(side, u), m);
                            if finite(&x) {
                                Some(app2(du, [x[0] - o[0], x[1] - o[1]])[0])
                            } else {
                                None
                            }
                        };
                        let u_ = brent(f, uu[k], uu[k + 1], 1e-15)?;
                        let s_ = side * r.delta * (ll * u_).exp();
                        let x = image([p[0] + s_ * eu[0], p[1] + s_ * eu[1]], m);
                        if !finite(&x) {
                            return None;
                        }
                        let ab_ = app2(du, [x[0] - o[0], x[1] - o[1]]);
                        // a sign change across a jump of the return map (an orbit grazing the section or an
                        // equilibrium) is not a zero: keep the root only if the unstable coordinate is really zero
                        if ab_[0].abs() > r.zero_tol * (1.0 + ab_[1].abs()) {
                            return None;
                        }
                        let b = ab_[1];
                        Some(Homoclinic { side, s: s_, m, j, b })
                    })
                    .collect();
                out.extend(found);
            }
            if full || out.len() >= r.nh_max {
                break;
            }
        }
    }
    out.sort_by(|a, b| a.m.cmp(&b.m).then(a.b.abs().total_cmp(&b.b.abs())));
    let mut res: Vec<Homoclinic> = vec![];
    for h in out {
        if !res.iter().any(|g| h.m == g.m && h.j == g.j && (h.s - g.s).abs() < 1e-10 * h.s.abs().max(1e-300)) {
            res.push(h);
        }
    }
    Ok(res)
}

fn vector(v: &Value, d: usize, what: &str) -> Result<Vec<f64>, String> {
    let a = v.as_array().ok_or_else(|| format!("orbits: {what} must be a list"))?;
    if a.len() != d {
        return Err(format!("orbits: {what} of length {} instead of {d}", a.len()));
    }
    a.iter().map(|x| x.as_f64().ok_or_else(|| format!("orbits: {what}: number expected"))).collect()
}
fn points(v: &Value, d: usize) -> Result<Vec<Vec<f64>>, String> {
    v.as_array().ok_or("orbits: points must be a list")?.iter().map(|p| vector(p, d, "point")).collect()
}
fn usize_or(d: &Value, key: &str, default: usize) -> usize {
    d.get(key).and_then(|x| x.as_u64()).map_or(default, |x| x as usize)
}

/// Command "orbits". Input: n, field (exact terms), section {i, c, dir (±1)}, task:
/// - "returns": points (section coordinates), k (default 1): k-th return, time and derivative of each point;
/// - "saddles": points (an orbit sampled on the section), nmax (default 2), ncand (default 12): saddle periodic
///   orbits of period ≤ nmax, by Newton from the ncand closest returns of each period;
/// - "homoclinics": period, p, lam [λ_u, λ_s], vec (2 × 2, columns unstable then stable) of a saddle: homoclinic
///   points (side, s, m, j, b), with the rules of `HomoclinicRules::standard` (mmax may be given).
pub fn call_json(d: &Value) -> Result<Value, String> {
    let n = d["n"].as_u64().ok_or("orbits: n missing")? as usize;
    if n < 2 {
        return Err("orbits: n ≥ 2 required".into());
    }
    let fl = Flow::new(FloatField::from_json(d, n)?);
    let sec = &d["section"];
    let i = sec["i"].as_u64().ok_or("orbits: section.i missing")? as usize;
    if i >= n {
        return Err("orbits: section.i ≥ n".into());
    }
    let s = Section {
        i,
        c: sec["c"].as_f64().ok_or("orbits: section.c missing")?,
        dir: sec["dir"].as_f64().ok_or("orbits: section.dir missing")?.signum(),
    };
    match d["task"].as_str().ok_or("orbits: task missing (returns | saddles | homoclinics)")? {
        "returns" => {
            let k = usize_or(d, "k", 1);
            let out: Vec<Value> = points(&d["points"], n - 1)?
                .iter()
                .map(|q| match s.iterate(&fl, q, k, true) {
                    Some(r) => json!({"q": r.q, "t": r.t, "dp": r.dp}),
                    None => Value::Null,
                })
                .collect();
            Ok(json!({ "returns": out }))
        }
        "saddles" => {
            let pts = points(&d["points"], n - 1)?;
            let found = saddles(&fl, &s, &pts, usize_or(d, "nmax", 2), usize_or(d, "ncand", 12))?;
            Ok(
                json!({ "saddles": found.iter().map(|r| json!({"period": r.n, "q": r.q, "lam": r.lam, "vec": r.vec, "t": r.t, "dist": r.dist})).collect::<Vec<_>>() }),
            )
        }
        "homoclinics" => {
            let per = usize_or(d, "period", 0);
            if per == 0 {
                return Err("orbits: period ≥ 1 required".into());
            }
            let p = vector(&d["p"], n - 1, "p")?;
            let lam = vector(&d["lam"], 2, "lam")?;
            let v = points(&d["vec"], 2)?;
            let mut r = HomoclinicRules::standard();
            r.mmax = usize_or(d, "mmax", r.mmax);
            let h = homoclinics(&fl, &s, per, &p, [lam[0], lam[1]], [[v[0][0], v[0][1]], [v[1][0], v[1][1]]], &r)?;
            Ok(
                json!({ "homoclinics": h.iter().map(|h| json!({"side": h.side, "s": h.s, "m": h.m, "j": h.j, "b": h.b})).collect::<Vec<_>>() }),
            )
        }
        t => Err(format!("orbits: unknown task \"{t}\" (returns | saddles | homoclinics)")),
    }
}
