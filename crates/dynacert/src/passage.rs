//! Tube along a trajectory arc (lemma TL of pistes/pont-mesures-tubes/THEORIE-PONT.md): search layer, the exact judge
//! (`graph`, contract §8 tests 1–4, 6, 7, 9, 10) decides.
//!
//! Given a start point x0 and a target region (box or ellipsoid), the arc of V from x0 to its first entry into the
//! target scaled by 3/4 is cut into K slices. On each slice the core γ and the frame E are quintic Hermite interpolants
//! (value, first and second derivative at both ends, exact rationals) of the trajectory and of the **projected**
//! variational frame Ŷ = Y − V (VᵀY)/|V|² (Y' = DV(x) Y; the projection on V^⊥ is the linear Poincaré flow, without
//! it every column turns towards the flow direction and the slice degenerates). At each node the frame is
//! re-orthonormalised by Gram–Schmidt inside the span of the arriving frame (exact rational change of basis M, upper
//! triangular, unstable column first: it follows the least contracted transverse direction, which every column
//! approaches), so the faces glue exactly.
//!
//! Widths follow the rule of lemma TL ("artificial hyperbolicity"): on every slice the unstable width shrinks by the
//! factor (1 − c t) and the stable widths grow by (1 + 2 c t), c = rate/K. At a node the new widths absorb the change
//! of frame: the unstable width is the largest allowed by (J1) (minus the coupling of the stable columns), the stable
//! widths the smallest allowed by (J2) but at least `aspect` times the unstable one (a needle-thin stable side would
//! let the rounding of the core dominate), each with the relative slack `slack`. The rounding of the data follows the
//! smallest width of the slice. Nothing here is a proof; every number goes to the exact judge.
//! Written on 2026-12-20 for THEORIE-PONT (bench: Lorenz r = 10, O → C±).
use crate::flow::eval_serie;
use crate::orbits::{step_system, tangent_system, Rules as OrbitRules};
use crate::slice::{PolyT, Slice};
use crate::walls::FloatField;
use rug::Rational;
use serde_json::{json, Value};

/// Fixed internal settings (REGLES-CODE §2); the report returns them.
#[derive(Clone, Debug)]
pub struct Rules {
    /// dyadic rounding of every datum sent to the judge: 2^-bits · (smallest width of the slice) / h
    pub rounding_bits: u32,
    /// relative slack of the widths at a junction (J1 at most (1 − slack), J2 at least (1 + slack))
    pub slack: f64,
    /// lower bound of (stable width) / (unstable width) at each node
    pub aspect: f64,
    /// artificial rate over the whole arc: on each of the K slices the unstable width loses the fraction rate / K
    /// (profile 1 − c t, c = rate / K) and the stable ones gain 2c; rate 1/2 is the profile 1 − τ/2 of lemma TL
    pub rate: f64,
    /// judge: interval subdivision depth, then exact depth
    pub depth: usize,
    pub exact_depth: usize,
    /// no entry into the target box before this time: failure
    pub tmax: f64,
}
impl Rules {
    pub fn standard() -> Self {
        Rules { rounding_bits: 40, slack: 1e-3, aspect: 0.5, rate: 0.5, depth: 10, exact_depth: 4, tmax: 100.0 }
    }
}

fn dyadic(x: f64, bits: u32) -> Rational {
    let s = (x * 2f64.powi(bits as i32)).round();
    Rational::from((rug::Integer::from_f64(s).expect("finite"), rug::Integer::from(1u64) << bits))
}

/// Integrate the augmented system over a duration `dt` from `u` (forward), with the Taylor jets of `flow`.
fn advance(sys: &crate::flow::SparseField<f64>, u: &[f64], nn: usize, dt: f64, r: &OrbitRules) -> Vec<f64> {
    let mut u = u.to_vec();
    let mut t = 0.0;
    while t < dt {
        let (c, h) = step_system(sys, &u, nn, r);
        let hh = h.min(dt - t);
        u = c.iter().map(|s| eval_serie(s, hh)).collect();
        t += hh;
    }
    u
}

/// Target or source region: a box, or an ellipsoid {(x − c)ᵀ P (x − c) ≤ level} (P symmetric positive definite), both
/// with rational data. Both are convex, so a rectangle lies inside as soon as its vertices do (exact test).
#[derive(Clone, Debug)]
pub enum Region {
    Box(Vec<(Rational, Rational)>),
    Ellipsoid { center: Vec<Rational>, p: Vec<Vec<Rational>>, level: Rational },
}
impl Region {
    /// JSON: a list of n intervals [[lo, hi], ..], or {"center": [..], "P": [[..], ..], "level": ℓ}.
    pub fn from_json(v: &Value, n: usize) -> Result<Self, String> {
        if v.is_array() {
            return Ok(Region::Box(boxq(v, n)?));
        }
        let q = crate::input::q;
        let center: Vec<Rational> =
            v["center"].as_array().ok_or("region: center missing")?.iter().map(q).collect::<Result<_, _>>()?;
        let p: Vec<Vec<Rational>> = v["P"]
            .as_array()
            .ok_or("region: P missing")?
            .iter()
            .map(|row| row.as_array().ok_or_else(|| "region: P rows".to_string())?.iter().map(q).collect())
            .collect::<Result<_, _>>()?;
        if center.len() != n || p.len() != n || p.iter().any(|r| r.len() != n) {
            return Err("region: dimension".into());
        }
        Ok(Region::Ellipsoid { center, p, level: q(&v["level"])? })
    }
    fn form(c: &[Rational], p: &[Vec<Rational>], x: &[Rational]) -> Rational {
        let e: Vec<Rational> = x.iter().zip(c).map(|(a, b)| a.clone() - b).collect();
        let mut s = Rational::new();
        for i in 0..e.len() {
            for j in 0..e.len() {
                s += e[i].clone() * &p[i][j] * &e[j];
            }
        }
        s
    }
    /// Exact membership of a point.
    pub fn contains(&self, x: &[Rational]) -> bool {
        match self {
            Region::Box(b) => x.iter().zip(b).all(|(v, (lo, hi))| lo <= v && v <= hi),
            Region::Ellipsoid { center, p, level } => Self::form(center, p, x) <= *level,
        }
    }
    /// The region scaled by 3/4 about its centre (default place where the arc stops, so that the exit face, of
    /// small width, falls inside the region itself).
    pub fn shrunk(&self) -> Self {
        match self {
            Region::Box(b) => Region::Box(
                b.iter()
                    .map(|(lo, hi)| {
                        let m = (lo.clone() + hi) / 2u32;
                        let w = (hi.clone() - lo) * Rational::from((3, 8));
                        (m.clone() - &w, m + w)
                    })
                    .collect(),
            ),
            Region::Ellipsoid { center, p, level } => Region::Ellipsoid {
                center: center.clone(),
                p: p.clone(),
                level: level.clone() * Rational::from((9, 16)),
            },
        }
    }
    /// Floating-point membership (search layer only).
    fn inside_f64(&self, x: &[f64]) -> bool {
        let xq: Vec<Rational> = x.iter().map(|&v| Rational::from_f64(v).expect("finite")).collect();
        self.contains(&xq)
    }
}

/// First entry time into the region (bisection inside the step that enters).
fn entry_time(ff: &FloatField, x0: &[f64], target: &Region, r: &Rules, orr: &OrbitRules) -> Option<f64> {
    let n = ff.n;
    let sys = crate::flow::SparseField { n, num: ff.comp.clone(), den: vec![None; n], aux: vec![] };
    let mut u = x0.to_vec();
    let mut t = 0.0;
    while t < r.tmax {
        let (c, h) = step_system(&sys, &u, n, orr);
        // sample the step finely: entry is detected on a sub-grid, then bisected
        let ns = 64;
        let mut prev = 0.0;
        for k in 1..=ns {
            let s = h * k as f64 / ns as f64;
            let p: Vec<f64> = c.iter().map(|q| eval_serie(q, s)).collect();
            if target.inside_f64(&p) {
                let (mut a, mut b) = (prev, s);
                for _ in 0..60 {
                    let mid = 0.5 * (a + b);
                    let pm: Vec<f64> = c.iter().map(|q| eval_serie(q, mid)).collect();
                    if target.inside_f64(&pm) {
                        b = mid
                    } else {
                        a = mid
                    }
                }
                return Some(t + b);
            }
            prev = s;
        }
        u = c.iter().map(|q| eval_serie(q, h)).collect();
        t += h;
    }
    None
}

/// Quintic Hermite on [0, 1] from value, first and second derivative at both ends (in slice time), exact; increasing
/// coefficients. The value at t = 1 is exactly p1, so consecutive slices glue exactly.
fn hermite(p0: &Rational, v0: &Rational, a0: &Rational, p1: &Rational, v1: &Rational, a1: &Rational) -> PolyT {
    let r = |n: i64, d: i64| Rational::from((n, d));
    let c2 = a0.clone() * r(1, 2);
    let c3 = r(-10, 1) * p0 - r(6, 1) * v0.clone() - r(3, 2) * a0.clone() + r(10, 1) * p1 - r(4, 1) * v1.clone()
        + r(1, 2) * a1.clone();
    let c4 =
        r(15, 1) * p0 + r(8, 1) * v0.clone() + r(3, 2) * a0.clone() - r(15, 1) * p1 + r(7, 1) * v1.clone() - a1.clone();
    let c5 = r(-6, 1) * p0 - r(3, 1) * v0.clone() - r(1, 2) * a0.clone() + r(6, 1) * p1 - r(3, 1) * v1.clone()
        + r(1, 2) * a1.clone();
    vec![p0.clone(), v0.clone(), c2, c3, c4, c5]
}

/// Jet of order 2 at u = (x, Y) of the core x(t) and of the transverse frame Ŷ = Y − V (VᵀY)/|V|², the projection
/// of the variational frame on V(x)^⊥ (linear Poincaré flow). Returns [value, first, second time derivative] for x
/// (n entries) followed by Ŷ (n × m entries, row-major). The projection keeps the frame transverse: without it the
/// variational frame aligns with the flow direction and the slice degenerates.
fn jet(sys: &crate::flow::SparseField<f64>, u: &[f64], n: usize, m: usize) -> [Vec<f64>; 3] {
    let c = crate::flow::taylor_sparse(sys, u, 3).expect("polynomial field");
    let d = |i: usize, k: usize| -> f64 { c[i][k] * [1.0, 1.0, 2.0, 6.0][k] };
    let dot = |a: &dyn Fn(usize) -> f64, b: &dyn Fn(usize) -> f64| -> f64 { (0..n).map(|i| a(i) * b(i)).sum() };
    let v = |k: usize| move |i: usize| d(i, k + 1); // V, V', V'' along the core
    let qq = dot(&v(0), &v(0));
    let q1 = 2.0 * dot(&v(0), &v(1));
    let q2 = 2.0 * (dot(&v(1), &v(1)) + dot(&v(0), &v(2)));
    let mut out = [vec![0.0; n + n * m], vec![0.0; n + n * m], vec![0.0; n + n * m]];
    for i in 0..n {
        for k in 0..3 {
            out[k][i] = d(i, k);
        }
    }
    for b in 0..m {
        let y = |k: usize| move |i: usize| d(n + i * m + b, k);
        let p0 = dot(&v(0), &y(0));
        let p1 = dot(&v(1), &y(0)) + dot(&v(0), &y(1));
        let p2 = dot(&v(2), &y(0)) + 2.0 * dot(&v(1), &y(1)) + dot(&v(0), &y(2));
        let s0 = p0 / qq;
        let s1 = (p1 - s0 * q1) / qq;
        let s2 = (p2 - 2.0 * s1 * q1 - s0 * q2) / qq;
        for i in 0..n {
            let (v0, v1, v2) = (d(i, 1), d(i, 2), d(i, 3));
            let k = n + i * m + b;
            out[0][k] = d(k, 0) - v0 * s0;
            out[1][k] = d(k, 1) - v1 * s0 - v0 * s1;
            out[2][k] = d(k, 2) - v2 * s0 - 2.0 * v1 * s1 - v0 * s2;
        }
    }
    out
}

/// Inverse of an upper-triangular-by-blocks change of basis, in f64 (only used to propose widths).
fn inverse(m: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let k = m.len();
    let mut a: Vec<Vec<f64>> =
        (0..k).map(|i| m[i].iter().copied().chain((0..k).map(|j| if i == j { 1.0 } else { 0.0 })).collect()).collect();
    for c in 0..k {
        let p = (c..k).max_by(|&x, &y| a[x][c].abs().partial_cmp(&a[y][c].abs()).unwrap()).unwrap();
        a.swap(c, p);
        let d = a[c][c];
        for v in a[c].iter_mut() {
            *v /= d;
        }
        for i in 0..k {
            if i != c {
                let f = a[i][c];
                let row = a[c].clone();
                for (x, y) in a[i].iter_mut().zip(row) {
                    *x -= f * y;
                }
            }
        }
    }
    a.into_iter().map(|r| r[k..].to_vec()).collect()
}

pub struct Built {
    pub slices: Vec<Slice>,
    pub duration: f64,
    pub report: Value,
}

/// Build the tube of lemma TL from x0 to the first entry into `target`, with K slices and initial width h.
#[allow(clippy::too_many_arguments)]
pub fn build(
    field: &crate::input::Field,
    ff: &FloatField,
    x0: &[f64],
    target: &Region,
    k_slices: usize,
    h: f64,
    r: &Rules,
) -> Result<Built, String> {
    let n = ff.n;
    let m = n - 1;
    let orr = OrbitRules::standard();
    let tt = entry_time(ff, x0, target, r, &orr).ok_or("passage: no entry into the target box before tmax")?;
    let dt = tt / k_slices as f64;
    let c = r.rate / k_slices as f64;
    let bits = r.rounding_bits;
    let q = |x: f64| dyadic(x, bits);
    let tsys = tangent_system(ff, m);
    // initial frame: orthonormal complement of V(x0), unstable column first = the largest component of the
    // transported growth is unknown here, so take the complement basis ordered as given by Gram–Schmidt on e_1..e_n
    let mut v0 = vec![0.0; n];
    ff.f(x0, &mut v0);
    let nv = v0.iter().map(|x| x * x).sum::<f64>().sqrt();
    let v0: Vec<f64> = v0.iter().map(|x| x / nv).collect();
    let mut basis: Vec<Vec<f64>> = vec![];
    for i in 0..n {
        let mut e = vec![0.0; n];
        e[i] = 1.0;
        let pv: f64 = e.iter().zip(&v0).map(|(a, b)| a * b).sum();
        for (x, y) in e.iter_mut().zip(&v0) {
            *x -= pv * y;
        }
        for b in &basis {
            let pb: f64 = e.iter().zip(b).map(|(a, b): (&f64, &f64)| a * b).sum();
            for (x, y) in e.iter_mut().zip(b) {
                *x -= pb * y;
            }
        }
        let ne = e.iter().map(|x| x * x).sum::<f64>().sqrt();
        if ne > 0.3 && basis.len() < m {
            basis.push(e.iter().map(|x| x / ne).collect());
        }
    }
    // unstable column first: the direction of the frame that the flow stretches most over the arc
    let full = advance(
        &tsys,
        &x0.iter().copied().chain((0..n * m).map(|i| basis[i % m][i / m])).collect::<Vec<_>>(),
        n,
        tt,
        &orr,
    );
    let growth: Vec<f64> = (0..m).map(|b| (0..n).map(|a| full[n + a * m + b].powi(2)).sum::<f64>().sqrt()).collect();
    let iu = (0..m).max_by(|&a, &b| growth[a].partial_cmp(&growth[b]).unwrap()).unwrap();
    basis.swap(0, iu);
    // orientation det[V | E] > 0
    let det3 = |cols: &[Vec<f64>]| -> f64 {
        let mut mm: Vec<Vec<f64>> = (0..n).map(|i| cols.iter().map(|c| c[i]).collect()).collect();
        let mut d = 1.0;
        for cc in 0..n {
            let p = (cc..n).max_by(|&x, &y| mm[x][cc].abs().partial_cmp(&mm[y][cc].abs()).unwrap()).unwrap();
            if p != cc {
                mm.swap(cc, p);
                d = -d;
            }
            d *= mm[cc][cc];
            if mm[cc][cc] == 0.0 {
                return 0.0;
            }
            for i in cc + 1..n {
                let f = mm[i][cc] / mm[cc][cc];
                let row = mm[cc].clone();
                for (x, y) in mm[i].iter_mut().zip(row) {
                    *x -= f * y;
                }
            }
        }
        d
    };
    let mut cols = vec![v0.clone()];
    cols.extend(basis.iter().cloned());
    if det3(&cols) < 0.0 {
        let last = basis.len() - 1;
        for x in basis[last].iter_mut() {
            *x = -*x;
        }
    }
    // node data, exact
    let mut xq: Vec<Rational> = x0.iter().map(|&x| q(x)).collect();
    let mut fq: Vec<Vec<Rational>> = (0..n).map(|i| (0..m).map(|j| q(basis[j][i])).collect()).collect(); // n × m
    let mut widths: Vec<f64> = vec![h; m];
    let mut slices = vec![];
    let mut min_unstable_width = h;
    let mut max_stable_width: f64 = h;
    for _k in 0..k_slices {
        // rounding relative to the slice: 2^-bits times the ratio of the smallest width to h, so that the rounding of
        // the core stays a fixed fraction of the width however thin the tube becomes
        let wmin = widths.iter().cloned().fold(f64::INFINITY, f64::min);
        let bits = r.rounding_bits + (h / wmin).log2().ceil().max(0.0) as u32;
        let q = |x: f64| dyadic(x, bits);
        let xf: Vec<f64> = xq.iter().map(|x| x.to_f64()).collect();
        let ff0: Vec<Vec<f64>> = fq.iter().map(|r| r.iter().map(|x| x.to_f64()).collect()).collect();
        let mut u: Vec<f64> = xf.clone();
        for a in 0..n {
            for b in 0..m {
                u.push(ff0[a][b]);
            }
        }
        let end = advance(&tsys, &u, n, dt, &orr);
        let [_, ja1, ja2] = jet(&tsys, &u, n, m);
        let [jb0, jb1, jb2] = jet(&tsys, &end, n, m);
        let x1: Vec<f64> = jb0[..n].to_vec();
        let x1q: Vec<Rational> = x1.iter().map(|&x| q(x)).collect();
        let y1q: Vec<Vec<Rational>> = (0..n).map(|a| (0..m).map(|b| q(jb0[n + a * m + b])).collect()).collect();
        // derivatives in slice time (factors dt, dt²)
        let (d1a, d2a, d1b, d2b) = (&ja1, &ja2, &jb1, &jb2);
        let (dt2, idx) = (dt * dt, |a: usize, b: usize| n + a * m + b);
        let gamma: Vec<PolyT> = (0..n)
            .map(|i| hermite(&xq[i], &q(dt * d1a[i]), &q(dt2 * d2a[i]), &x1q[i], &q(dt * d1b[i]), &q(dt2 * d2b[i])))
            .collect();
        let mut e: Vec<Vec<PolyT>> = vec![vec![vec![]; m]; n];
        for b in 0..m {
            for a in 0..n {
                let k = idx(a, b);
                e[a][b] = hermite(
                    &fq[a][b],
                    &q(dt * d1a[k]),
                    &q(dt2 * d2a[k]),
                    &y1q[a][b],
                    &q(dt * d1b[k]),
                    &q(dt2 * d2b[k]),
                );
            }
        }
        // widths: unstable (1 − c t), stable (1 + 2 c t)
        let a: Vec<PolyT> = (0..m)
            .map(|j| {
                let w = q(widths[j]);
                let s = if j == 0 { q(-c * widths[j]) } else { q(2.0 * c * widths[j]) };
                vec![w, s]
            })
            .collect();
        let a_end: Vec<f64> = a.iter().map(|p| p[0].to_f64() + p[1].to_f64()).collect();
        slices.push(Slice { n, field: field.clone(), gamma, e, a, c_min: None });
        // next frame: Gram–Schmidt inside span(Ŷ(1)) = V^⊥, unstable column first (it follows the least contracted
        // transverse direction, which every column approaches), then the stable ones: F = Y M, M upper triangular
        let col = |mat: &Vec<Vec<f64>>, j: usize| -> Vec<f64> { (0..n).map(|i| mat[i][j]).collect() };
        let y1r: Vec<Vec<f64>> = y1q.iter().map(|r| r.iter().map(|x| x.to_f64()).collect()).collect();
        let order: Vec<usize> = (0..m).collect();
        // mm[j][col] coefficients of the new column `col` on the old columns j
        let mut mm = vec![vec![0.0; m]; m];
        let mut done: Vec<(usize, Vec<f64>, Vec<f64>)> = vec![]; // (index, vector, coefficients)
        for &j in &order {
            let mut v = col(&y1r, j);
            let mut coef = vec![0.0; m];
            coef[j] = 1.0;
            for (_, w, cw) in &done {
                let p: f64 = v.iter().zip(w).map(|(a, b)| a * b).sum();
                for (x, y) in v.iter_mut().zip(w) {
                    *x -= p * y;
                }
                for (x, y) in coef.iter_mut().zip(cw) {
                    *x -= p * y;
                }
            }
            let nn = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            let v: Vec<f64> = v.iter().map(|x| x / nn).collect();
            let coef: Vec<f64> = coef.iter().map(|x| x / nn).collect();
            for i in 0..m {
                mm[i][j] = coef[i];
            }
            done.push((j, v, coef));
        }
        // exact: M rounded keeping its zero pattern; F = Y1 M (exact product)
        let mq: Vec<Vec<Rational>> =
            mm.iter().map(|r| r.iter().map(|&x| if x == 0.0 { Rational::new() } else { q(x) }).collect()).collect();
        let mut fnew: Vec<Vec<Rational>> = vec![vec![Rational::new(); m]; n];
        for a in 0..n {
            for jn in 0..m {
                let mut s = Rational::new();
                for jo in 0..m {
                    s += y1q[a][jo].clone() * &mq[jo][jn];
                }
                fnew[a][jn] = s;
            }
        }
        // widths after the change of frame: old coordinates z ↦ new z' = diag(a')^{-1} M^{-1} diag(a_end) z
        let mf: Vec<Vec<f64>> = mq.iter().map(|r| r.iter().map(|x| x.to_f64()).collect()).collect();
        let mi = inverse(&mf);
        let mut nw = vec![0.0; m];
        let coupling: f64 = (1..m).map(|j| mi[0][j].abs() * a_end[j]).sum();
        nw[0] = (mi[0][0] * a_end[0] - coupling) * (1.0 - r.slack);
        for j in 1..m {
            let s: f64 = (0..m).map(|i| mi[j][i].abs() * a_end[i]).sum();
            // the stable width may exceed what the junction needs: keep it comparable to the unstable width so that the
            // slice stays well shaped (a needle-thin stable side makes the error of the exact core dominant)
            nw[j] = (s * (1.0 + r.slack)).max(r.aspect * nw[0]);
        }
        if !(nw[0] > 0.0) {
            return Err("passage: unstable width not positive after a junction".into());
        }
        min_unstable_width = min_unstable_width.min(nw[0]);
        max_stable_width = nw.iter().skip(1).fold(max_stable_width, |a, &b| a.max(b));
        widths = nw;
        xq = x1q;
        fq = fnew;
    }
    let report = json!({"duration": tt, "slices": k_slices, "c": c, "h": h,
        "min_unstable_width": min_unstable_width, "max_stable_width": max_stable_width,
        "rules": {"rounding_bits": r.rounding_bits, "slack": r.slack, "aspect": r.aspect, "rate": r.rate, "depth": r.depth,
                  "exact_depth": r.exact_depth, "tmax": r.tmax}});
    Ok(Built { slices, duration: tt, report })
}

fn rect_vertices(s: &Slice, t1: bool) -> Vec<Vec<Rational>> {
    // Φ(t, z) at t = 0 or 1, z ∈ {±1}^m: exact
    let n = s.n;
    let m = n - 1;
    let ev = |p: &PolyT| -> Rational {
        if t1 {
            p.iter().fold(Rational::new(), |a, c| a + c)
        } else {
            p.first().cloned().unwrap_or_default()
        }
    };
    let mut out = vec![];
    for mask in 0..(1usize << m) {
        let z: Vec<i32> = (0..m).map(|j| if mask >> j & 1 == 1 { 1 } else { -1 }).collect();
        let v: Vec<Rational> = (0..n)
            .map(|i| {
                let mut x = ev(&s.gamma[i]);
                for j in 0..m {
                    x += ev(&s.e[i][j]) * ev(&s.a[j]) * Rational::from(z[j]);
                }
                x
            })
            .collect();
        out.push(v);
    }
    out
}

fn boxq(v: &Value, n: usize) -> Result<Vec<(Rational, Rational)>, String> {
    let b = v.as_array().ok_or("box expected")?;
    if b.len() != n {
        return Err("box: dimension".into());
    }
    b.iter().map(|iv| Ok((crate::input::q(&iv[0])?, crate::input::q(&iv[1])?))).collect()
}

/// JSON command `passage_tube`: {n, field, x0: [..], target: region, source: optional region, stop: optional region
/// where the arc stops (default: target scaled by 3/4), slices: K, h: width}; a region is a box [[lo, hi], ..] or an
/// ellipsoid {center, P, level} (rationals). Builds the tube of lemma TL and judges it exactly (one vertex, internal junctions).
pub fn call_json(d: &Value) -> Result<Value, String> {
    let r = Rules::standard();
    let n = d["n"].as_u64().ok_or("n missing")? as usize;
    if n < 2 {
        return Err("passage_tube: n ≥ 2".into());
    }
    let field = crate::input::field(d, n)?;
    let ff = FloatField::from_json(d, n)?;
    let x0: Vec<f64> = d["x0"]
        .as_array()
        .ok_or("x0 missing")?
        .iter()
        .map(|v| crate::input::q(v).map(|x| x.to_f64()))
        .collect::<Result<_, _>>()?;
    if x0.len() != n {
        return Err("x0: dimension".into());
    }
    let target = Region::from_json(&d["target"], n)?;
    // the arc stops at its first entry into `stop` (default: the target scaled by 3/4 about its centre); the exit
    // face is then tested exactly in `target`
    let stop = match d.get("stop") {
        Some(s) if !s.is_null() => Region::from_json(s, n)?,
        _ => target.shrunk(),
    };
    let k = d["slices"].as_u64().ok_or("slices missing")? as usize;
    let h = crate::input::q(&d["h"])?.to_f64();
    let b = build(&field, &ff, &x0, &stop, k, h, &r)?;
    let g = crate::graph::Graph { vertices: vec![b.slices], edges: vec![] };
    let t0 = std::time::Instant::now();
    let rep = crate::graph::verify_graph(&g, r.depth, r.exact_depth);
    let ok = rep.failing_slices.is_empty() && rep.failing_junctions.is_empty();
    let entry = rect_vertices(&g.vertices[0][0], false);
    let exit = rect_vertices(g.vertices[0].last().unwrap(), true);
    let exit_in_target = exit.iter().all(|p| target.contains(p));
    let entry_in_source = match d.get("source") {
        Some(s) if !s.is_null() => {
            let src = Region::from_json(s, n)?;
            Some(entry.iter().all(|p| src.contains(p)))
        }
        _ => None,
    };
    let f = |pts: &Vec<Vec<Rational>>| -> Value {
        json!(pts.iter().map(|p| p.iter().map(|x| x.to_f64()).collect::<Vec<_>>()).collect::<Vec<_>>())
    };
    let slices_json: Vec<Value> = g.vertices[0]
        .iter()
        .map(|s| {
            let pt = |p: &PolyT| json!(p.iter().map(|c| c.to_string()).collect::<Vec<_>>());
            json!({"gamma": s.gamma.iter().map(pt).collect::<Vec<_>>(),
                   "E": s.e.iter().map(|row| row.iter().map(pt).collect::<Vec<_>>()).collect::<Vec<_>>(),
                   "a": s.a.iter().map(pt).collect::<Vec<_>>()})
        })
        .collect();
    Ok(json!({"ok": ok, "build": b.report, "judge": crate::graph::report_json(&rep),
              "judge_seconds": t0.elapsed().as_secs_f64(),
              "entry_rectangle": f(&entry), "exit_rectangle": f(&exit),
              "exit_in_target": exit_in_target, "entry_in_source": entry_in_source,
              "certificate": {"n": n, "field": d["field"], "vertices": [{"slices": slices_json}], "edges": []}}))
}
