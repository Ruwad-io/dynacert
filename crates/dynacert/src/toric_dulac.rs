//! Toric Dulac certificates (THEORIE-DT, pistes/banaji-cycle): no periodic orbit of a planar polynomial field in
//! the open quadrant Q = ]0, ∞[².
//!
//! Certificate class 𝒯_d: g = a log x + b log y + q(x, y), q of degree ≤ d without constant term, h = e^g. Then
//!   P_g = xy·div(e^g f)/e^g = ψ + 𝔏g,   ψ = xy div f,   𝔏g = xy L_f g,
//! a polynomial whose coefficients are affine in θ = (a, b, coefficients of q). If s·P_g ≥ 0 on Q (s = ±1) and
//! P_g ≢ 0, Bendixson–Dulac excludes every periodic orbit in Q.
//!
//! Three levels, strongest first (THEORIE-DT §0): **robust** (s·P̂_g > 0 on the toric compactification X_S: every
//! face polynomial > 0 on Q), **strict** (s·P_g > 0 on Q), **closed** (s·P_g ≥ 0 on Q, P_g ≢ 0).
//!
//! Layers. Search (proves nothing): the SAGE cone program of Chandrasekaran–Shah, one AGE term per monomial,
//! maximise the margin t with s·c(θ) − t·1 ∈ SAGE, |θ_i| ≤ bound, solved by Clarabel (exponential cones,
//! `lp::conic`). When the margin is ≤ 0 the dual of the coefficient equalities is returned: a vector of
//! pseudo-moments (side (D_𝒞) of THEORIE-DT DT-5). Judge (exact, rationals): θ is rounded, P_g is recomputed in
//! exact arithmetic, every AGE term is split into circuits (≤ 3 outer points, exact barycentric weights w = p/N),
//! and each weighted AM-GM inequality u ≤ Π (t_j/w_j)^{w_j} is checked as u^N ≤ Π (t_j/w_j)^{p_j} in rationals.
use crate::dulac::PolyXQ;
use crate::lp::conic::{self, Cone, ConicProblem};
use crate::lp::Status;
use rug::ops::Pow;
use rug::{Integer, Rational};
use serde_json::{json, Value};
use std::collections::BTreeMap;

/// Internal settings on a fixed scale; the report returns the values used.
#[derive(Clone, Debug)]
pub struct Rules {
    /// bound on |θ_i| in the search (normalisation of the cone program)
    pub theta_bound: f64,
    /// Clarabel tolerance
    pub tolerance: f64,
    pub max_iterations: u32,
    /// θ and the shares are rounded to the grid 2^−grid_bits before the exact judge
    pub grid_bits: u32,
    /// a weight of the dual vector below this fraction of the total is dropped when splitting into circuits
    pub weight_floor: f64,
    /// largest common denominator N of the circuit weights accepted by the exact power test
    pub max_weight_denominator: u64,
}

impl Rules {
    pub fn standard() -> Self {
        Rules {
            theta_bound: 1.0e3,
            tolerance: 1.0e-9,
            max_iterations: 500,
            grid_bits: 30,
            weight_floor: 1.0e-10,
            max_weight_denominator: 10_000,
        }
    }
}

pub type Mono = (usize, usize);
pub type Poly2 = BTreeMap<Mono, Rational>;

/// Planar polynomial field (f₁, f₂), exact coefficients.
#[derive(Clone, Debug)]
pub struct Field {
    pub f1: PolyXQ,
    pub f2: PolyXQ,
}

fn mono(i: usize, j: usize, c: Rational) -> PolyXQ {
    PolyXQ::from_affine(0, &[((i, j), vec![c])])
}

fn to_poly2(p: &PolyXQ) -> Poly2 {
    p.t.iter().map(|((i, j, _), c)| ((*i, *j), c.clone())).collect()
}

/// Monomials x^i y^j of the polynomial part of 𝒯_d, 1 ≤ i + j ≤ d, by total degree then decreasing i
/// (d = 1: x, y, so θ = (a, b, μ, ν) as in THEORIE.md).
pub fn basis_monomials(d: usize) -> Vec<Mono> {
    let mut v = vec![];
    for t in 1..=d {
        for i in (0..=t).rev() {
            v.push((i, t - i));
        }
    }
    v
}

/// ψ and the ℓ_i = 𝔏e_i (THEORIE-DT DT-1), as exact polynomials.
pub fn dulac_parts(f: &Field, d: usize) -> (Poly2, Vec<Poly2>) {
    let one = Rational::from(1);
    let xy = mono(1, 1, one.clone());
    let div = f.f1.derive(0).plus(&f.f2.derive(1));
    let psi = to_poly2(&xy.times(&div));
    let mut ls = vec![to_poly2(&mono(0, 1, one.clone()).times(&f.f1)), to_poly2(&mono(1, 0, one.clone()).times(&f.f2))];
    for (i, j) in basis_monomials(d) {
        // xy L_f(x^i y^j) = x^i y^j (i y f₁ + j x f₂)
        let inner =
            mono(0, 1, Rational::from(i as u32)).times(&f.f1).plus(&mono(1, 0, Rational::from(j as u32)).times(&f.f2));
        ls.push(to_poly2(&mono(i, j, one.clone()).times(&inner)));
    }
    (psi, ls)
}

/// Exact P_θ = ψ + Σ θ_i ℓ_i.
pub fn dulac_polynomial(psi: &Poly2, ls: &[Poly2], theta: &[Rational]) -> Poly2 {
    let mut p = psi.clone();
    for (l, th) in ls.iter().zip(theta) {
        for (k, c) in l {
            *p.entry(*k).or_default() += Rational::from(c * th);
        }
    }
    p.retain(|_, c| *c != 0);
    p
}

fn cross(o: Mono, a: Mono, b: Mono) -> i64 {
    let (ox, oy) = (o.0 as i64, o.1 as i64);
    (a.0 as i64 - ox) * (b.1 as i64 - oy) - (a.1 as i64 - oy) * (b.0 as i64 - ox)
}

/// Vertices of conv S (exact, integer points; collinear points are not vertices).
pub fn hull_vertices(s: &[Mono]) -> Vec<Mono> {
    let mut p: Vec<Mono> = s.to_vec();
    p.sort();
    p.dedup();
    if p.len() <= 2 {
        return p;
    }
    let mut lower: Vec<Mono> = vec![];
    for &q in &p {
        while lower.len() >= 2 && cross(lower[lower.len() - 2], lower[lower.len() - 1], q) <= 0 {
            lower.pop();
        }
        lower.push(q);
    }
    let mut upper: Vec<Mono> = vec![];
    for &q in p.iter().rev() {
        while upper.len() >= 2 && cross(upper[upper.len() - 2], upper[upper.len() - 1], q) <= 0 {
            upper.pop();
        }
        upper.push(q);
    }
    lower.pop();
    upper.pop();
    lower.extend(upper);
    lower
}

/// Exact barycentric weights of β in the simplex spanned by `pts` (1 to 3 points), all > 0, or None.
pub fn barycentric(beta: Mono, pts: &[Mono]) -> Option<Vec<Rational>> {
    let r = |v: usize| Rational::from(v as i64);
    match pts.len() {
        2 => {
            let (a, b) = (pts[0], pts[1]);
            if cross(a, b, beta) != 0 || a == b {
                return None;
            }
            let s = if a.0 != b.0 {
                (r(beta.0) - r(a.0)) / (r(b.0) - r(a.0))
            } else {
                (r(beta.1) - r(a.1)) / (r(b.1) - r(a.1))
            };
            let w = vec![Rational::from(1) - s.clone(), s];
            w.iter().all(|x| *x > 0).then_some(w)
        }
        3 => {
            let (a, b, c) = (pts[0], pts[1], pts[2]);
            let d = cross(a, b, c);
            if d == 0 {
                return None;
            }
            let lb = Rational::from((cross(a, beta, c), d)); // det(β−a, c−a)/det(b−a, c−a)
            let lc = Rational::from((cross(a, b, beta), d));
            let la = Rational::from(1) - lb.clone() - lc.clone();
            let w = vec![la, lb, lc];
            w.iter().all(|x| *x > 0).then_some(w)
        }
        _ => None,
    }
}

/// One circuit: outer monomials with shares t_j and exact weights w_j (Σ w_j α_j = β), covering u at β.
#[derive(Clone, Debug)]
pub struct Circuit {
    pub beta: Mono,
    pub outer: Vec<Mono>,
    pub weights: Vec<Rational>,
    pub shares: Vec<Rational>,
    pub cover: Rational,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Level {
    Robust,
    Strict,
    Closed,
}

impl Level {
    fn name(&self) -> &'static str {
        match self {
            Level::Robust => "robust",
            Level::Strict => "strict",
            Level::Closed => "closed",
        }
    }
}

/// Exact AM-GM test u ≤ Π (t_j/w_j)^{w_j}; returns (holds, strict).
pub fn amgm_exact(
    u: &Rational,
    shares: &[Rational],
    weights: &[Rational],
    max_den: u64,
) -> Result<(bool, bool), String> {
    if *u <= 0 {
        return Ok((true, *u < 0 || shares.iter().any(|t| *t > 0)));
    }
    if shares.iter().any(|t| *t <= 0) {
        return Ok((false, false));
    }
    let mut n = Integer::from(1);
    for w in weights {
        n.lcm_mut(w.denom());
    }
    if n > max_den {
        return Err(format!("circuit weights with common denominator {n} > {max_den}"));
    }
    let nn = n.to_u32().ok_or("weight denominator")?;
    let lhs = Rational::from(u.pow(nn));
    let mut rhs = Rational::from(1);
    for (t, w) in shares.iter().zip(weights) {
        let p = Rational::from(w * &n);
        let pe = p.numer().to_u32().ok_or("weight exponent")?;
        rhs *= Rational::from(t / w).pow(pe);
    }
    Ok((lhs <= rhs, lhs < rhs))
}

/// Exact judge of a circuit certificate for s·P (THEORIE-DT §4). Returns the level, or an explanation.
pub fn judge(p: &Poly2, sign: i32, circuits: &[Circuit], max_den: u64) -> Result<(Level, Poly2), String> {
    if p.is_empty() {
        return Err("P is identically zero: no conclusion".into());
    }
    let sp: Poly2 = p.iter().map(|(k, c)| (*k, if sign < 0 { Rational::from(-c) } else { c.clone() })).collect();
    let mut left = sp.clone(); // leftover r_γ
    let mut any_strict = false;
    for c in circuits {
        if c.outer.len() != c.weights.len() || c.outer.len() != c.shares.len() {
            return Err("circuit: outer, weights and shares of different lengths".into());
        }
        let w = barycentric(c.beta, &c.outer).ok_or("circuit: β is not inside the outer simplex")?;
        if w != c.weights {
            return Err("circuit: weights differ from the exact barycentric weights".into());
        }
        if c.shares.iter().any(|t| *t < 0) || c.cover < 0 {
            return Err("circuit: negative share or cover".into());
        }
        let (ok, strict) = amgm_exact(&c.cover, &c.shares, &c.weights, max_den)?;
        if !ok {
            return Err(format!("circuit at {:?}: AM-GM inequality fails", c.beta));
        }
        any_strict |= (strict && c.cover > 0) || (c.cover == 0 && c.shares.iter().any(|t| *t > 0));
        for (a, t) in c.outer.iter().zip(&c.shares) {
            *left.entry(*a).or_default() -= t.clone();
        }
        *left.entry(c.beta).or_default() += c.cover.clone();
    }
    if let Some((k, r)) = left.iter().find(|(_, r)| **r < 0) {
        return Err(format!("leftover coefficient at {k:?} is negative ({r})"));
    }
    let support: Vec<Mono> = sp.keys().cloned().collect();
    let robust = hull_vertices(&support).iter().all(|v| left.get(v).is_some_and(|r| *r > 0));
    let level = if robust {
        Level::Robust
    } else if any_strict || left.values().any(|r| *r > 0) {
        Level::Strict
    } else {
        Level::Closed
    };
    Ok((level, left))
}

fn grid(x: f64, bits: u32) -> Rational {
    let s = (x * f64::powi(2.0, bits as i32)).floor();
    Rational::from((Integer::from_f64(s).unwrap_or_default(), Integer::from(1) << bits))
}

/// Split a weight vector (float, Σ w α = β) into a convex combination of circuits with exact weights.
fn split_circuits(beta: Mono, pts: &[Mono], w: &[f64]) -> Vec<(f64, Vec<Mono>, Vec<Rational>)> {
    let mut rest: Vec<f64> = w.to_vec();
    let mut out = vec![];
    let total: f64 = w.iter().sum();
    for _ in 0..(4 * pts.len() + 4) {
        let live: Vec<usize> = (0..pts.len()).filter(|&i| rest[i] > 1e-14 * total).collect();
        if live.len() < 2 {
            break;
        }
        let mut best: Option<(f64, Vec<usize>, Vec<Rational>)> = None;
        let mut consider = |idx: Vec<usize>| {
            let sub: Vec<Mono> = idx.iter().map(|&i| pts[i]).collect();
            if let Some(v) = barycentric(beta, &sub) {
                let pi = idx.iter().zip(&v).map(|(&i, vi)| rest[i] / vi.to_f64()).fold(f64::INFINITY, f64::min);
                if best.as_ref().is_none_or(|b| pi > b.0) {
                    best = Some((pi, idx, v));
                }
            }
        };
        for a in 0..live.len() {
            for b in a + 1..live.len() {
                consider(vec![live[a], live[b]]);
                for c in b + 1..live.len() {
                    consider(vec![live[a], live[b], live[c]]);
                }
            }
        }
        let Some((pi, idx, v)) = best else { break };
        if pi <= 1e-14 * total {
            break;
        }
        for (&i, vi) in idx.iter().zip(&v) {
            rest[i] = (rest[i] - pi * vi.to_f64()).max(0.0);
        }
        out.push((pi, idx.iter().map(|&i| pts[i]).collect(), v));
    }
    out
}

/// Result of a search.
#[derive(Clone, Debug)]
pub struct Found {
    pub sign: i32,
    pub margin: f64,
    pub theta: Vec<Rational>,
    pub polynomial: Poly2,
    pub circuits: Vec<Circuit>,
    pub outcome: Result<Level, String>,
    pub pseudo_moments: Option<Vec<(Mono, f64)>>,
    pub seconds: f64,
}

/// Options of the SAGE search. `nonneg`: θ ≥ 0 (cone classes, THEORIE-CHERKAS 𝒰_A). `margin_interior`: the margin t
/// is asked only on the monomials that are not vertices of conv S (closed or strict certificates whose vertex
/// coefficients may be small or zero), instead of on every monomial (robust level).
#[derive(Clone, Copy, Debug, Default)]
pub struct SearchOpts {
    pub nonneg: bool,
    pub margin_interior: bool,
}

/// SAGE search for one sign, then rounding and exact judge.
pub fn search(psi: &Poly2, ls: &[Poly2], sign: i32, r: &Rules) -> Found {
    search_with(psi, ls, sign, r, SearchOpts::default())
}

/// `search` with options.
pub fn search_with(psi: &Poly2, ls: &[Poly2], sign: i32, r: &Rules, opts: SearchOpts) -> Found {
    let mut sset: Vec<Mono> = psi.keys().cloned().collect();
    for l in ls {
        sset.extend(l.keys().cloned());
    }
    sset.sort();
    sset.dedup();
    let n = sset.len();
    let k = ls.len();
    let mask = margin_mask(&sset, opts.margin_interior);
    if n == 0 {
        return Found {
            sign,
            margin: f64::NAN,
            theta: vec![],
            polynomial: Poly2::new(),
            circuits: vec![],
            outcome: Err("ψ and 𝔏 are identically zero".into()),
            pseudo_moments: None,
            seconds: 0.0,
        };
    }
    let sg = sign as f64;
    let coef = |p: &Poly2, m: &Mono| p.get(m).map_or(0.0, |c| c.to_f64());
    // variables
    let v_theta = |i: usize| i;
    let v_t = k;
    let base = k + 1;
    let per = n + 2 * (n - 1);
    let v_c = |b: usize, a: usize| base + b * per + a;
    let other = |b: usize, a: usize| if a < b { a } else { a - 1 }; // position of α ≠ β among n − 1
    let v_nu = |b: usize, a: usize| base + b * per + n + other(b, a);
    let v_r = |b: usize, a: usize| base + b * per + n + (n - 1) + other(b, a);
    let n_vars = base + n * per;
    let (mut a, mut bvec, mut cones) = (vec![], vec![], vec![]);
    let mut row = 0;
    // E1: Σ_b c^(b)_γ − s Σ θ_i ℓ_iγ + t = s ψ_γ
    for (g, m) in sset.iter().enumerate() {
        for b in 0..n {
            a.push((row, v_c(b, g), 1.0));
        }
        for (i, l) in ls.iter().enumerate() {
            let c = coef(l, m);
            if c != 0.0 {
                a.push((row, v_theta(i), -sg * c));
            }
        }
        if mask[g] {
            a.push((row, v_t, 1.0));
        }
        bvec.push(sg * coef(psi, m));
        row += 1;
    }
    // E2: Σ_{α≠β} ν_α (α − β) = 0
    for (b, beta) in sset.iter().enumerate() {
        for coord in 0..2 {
            for (al, alpha) in sset.iter().enumerate() {
                if al == b {
                    continue;
                }
                let d = if coord == 0 { alpha.0 as f64 - beta.0 as f64 } else { alpha.1 as f64 - beta.1 as f64 };
                if d != 0.0 {
                    a.push((row, v_nu(b, al), d));
                }
            }
            bvec.push(0.0);
            row += 1;
        }
    }
    cones.push(Cone::Zero(n + 2 * n));
    // I: c^(b)_b − Σ r ≥ 0 ;  B: θ_i ≤ R, −θ_i ≤ R
    for b in 0..n {
        a.push((row, v_c(b, b), -1.0));
        for al in 0..n {
            if al != b {
                a.push((row, v_r(b, al), 1.0));
            }
        }
        bvec.push(0.0);
        row += 1;
    }
    for i in 0..k {
        a.push((row, v_theta(i), 1.0));
        bvec.push(r.theta_bound);
        a.push((row + 1, v_theta(i), -1.0));
        bvec.push(if opts.nonneg { 0.0 } else { r.theta_bound });
        row += 2;
    }
    cones.push(Cone::Nonnegative(n + 2 * k));
    // X: (−r, ν, e c^(b)_α) ∈ K_exp
    for b in 0..n {
        for al in 0..n {
            if al == b {
                continue;
            }
            a.push((row, v_r(b, al), 1.0));
            a.push((row + 1, v_nu(b, al), -1.0));
            a.push((row + 2, v_c(b, al), -std::f64::consts::E));
            bvec.extend([0.0, 0.0, 0.0]);
            row += 3;
            cones.push(Cone::Exponential);
        }
    }
    let mut q = vec![0.0; n_vars];
    q[v_t] = -1.0;
    let prob = ConicProblem { n_vars, q, a, b: bvec, cones };
    let sol = conic::solve(&prob, r.tolerance, r.max_iterations);
    let empty = |msg: String, margin: f64, pm: Option<Vec<(Mono, f64)>>| Found {
        sign,
        margin,
        theta: vec![],
        polynomial: Poly2::new(),
        circuits: vec![],
        outcome: Err(msg),
        pseudo_moments: pm,
        seconds: sol.seconds,
    };
    if sol.status != Status::Optimal {
        return empty(format!("search: {:?}", sol.status), f64::NAN, None);
    }
    let margin = sol.x[v_t];
    // dual of the coefficient equalities: pseudo-moments (DT-5), normalised to total mass 1
    let ysum: f64 = sol.z[..n].iter().sum();
    let pm: Vec<(Mono, f64)> = sset.iter().enumerate().map(|(g, m)| (*m, sol.z[g] / ysum)).collect();
    if margin <= 0.0 {
        return empty(format!("no robust certificate found: margin {margin:.3e} ≤ 0"), margin, Some(pm));
    }
    // rounding and exact polynomial
    let theta: Vec<Rational> = (0..k)
        .map(|i| {
            let t = sol.x[v_theta(i)];
            grid(if opts.nonneg { t.max(0.0) } else { t }, r.grid_bits)
        })
        .collect();
    let p = dulac_polynomial(psi, ls, &theta);
    // circuits: one AGE term per monomial γ whose own coefficient c^(γ)_γ is negative; shares t = c^(γ)_α (α ≠ γ),
    // split into circuits with exact weights, each cover set just below its AM-GM bound. The exact judge then
    // checks the AM-GM inequalities and that every leftover c'_γ + covers − shares is ≥ 0.
    let slack = 1.0 - 1.0e-12;
    let mut circuits = vec![];
    for (b, beta) in sset.iter().enumerate() {
        if sol.x[v_c(b, b)] >= 0.0 {
            continue;
        }
        let pts: Vec<usize> =
            (0..n).filter(|&al| al != b && sol.x[v_nu(b, al)] > 0.0 && sol.x[v_c(b, al)] > 0.0).collect();
        let tot: f64 = pts.iter().map(|&al| sol.x[v_nu(b, al)]).sum();
        if tot <= 0.0 {
            continue;
        }
        let kept: Vec<usize> = pts.into_iter().filter(|&al| sol.x[v_nu(b, al)] > r.weight_floor * tot).collect();
        let w: Vec<f64> = kept.iter().map(|&al| sol.x[v_nu(b, al)] / tot).collect();
        let mons: Vec<Mono> = kept.iter().map(|&al| sset[al]).collect();
        for (pi, outer, wts) in split_circuits(*beta, &mons, &w) {
            let mut shares = vec![];
            for (m, wj) in outer.iter().zip(&wts) {
                let pos = mons.iter().position(|x| x == m).unwrap();
                let al = kept[pos];
                shares.push(grid(sol.x[v_c(b, al)] * pi * wj.to_f64() / w[pos], r.grid_bits));
            }
            if shares.iter().any(|t| *t <= 0) {
                continue;
            }
            let bound: f64 =
                wts.iter().zip(&shares).map(|(wj, t)| wj.to_f64() * (t.to_f64() / wj.to_f64()).ln()).sum::<f64>().exp();
            let cover = grid(bound * slack, r.grid_bits);
            circuits.push(Circuit { beta: *beta, outer, weights: wts, shares, cover });
        }
    }
    let outcome = judge(&p, sign, &circuits, r.max_weight_denominator).map(|x| x.0);
    if outcome.is_err() && !circuits.is_empty() {
        if let Some((theta2, circuits2, seconds)) = polish(psi, ls, sign, &sset, &circuits, r, opts, &mask) {
            let p2 = dulac_polynomial(psi, ls, &theta2);
            if let Ok((level, _)) = judge(&p2, sign, &circuits2, r.max_weight_denominator) {
                return Found {
                    sign,
                    margin,
                    theta: theta2,
                    polynomial: p2,
                    circuits: circuits2,
                    outcome: Ok(level),
                    pseudo_moments: None,
                    seconds: sol.seconds + seconds,
                };
            }
        }
    }
    Found { sign, margin, theta, polynomial: p, circuits, outcome, pseudo_moments: None, seconds: sol.seconds }
}

/// Second pass when the rounded SAGE certificate fails the exact judge (thin margin: the rounding of the circuit
/// weights costs more than the margin). The circuits keep their shape (β, outer points, exact weights, shares t,
/// cover u); AM-GM is homogeneous of degree 1, so (s·u, s·t) is valid for every scale s ≥ 0. With the shapes
/// fixed the leftovers are affine in (θ, s): a linear program maximises the smallest leftover δ over the
/// support (the SAGE margin, same normalisation). Its solution is rounded and goes back to the exact judge.
fn polish(
    psi: &Poly2,
    ls: &[Poly2],
    sign: i32,
    sset: &[Mono],
    circuits: &[Circuit],
    r: &Rules,
    opts: SearchOpts,
    mask: &[bool],
) -> Option<(Vec<Rational>, Vec<Circuit>, f64)> {
    let (k, m) = (ls.len(), circuits.len());
    let sg = sign as f64;
    let coef = |p: &Poly2, g: &Mono| p.get(g).map_or(0.0, |c| c.to_f64());
    let v_delta = k + m;
    let n_vars = k + m + 1;
    let (mut a, mut b) = (vec![], vec![]);
    // leftover_γ(θ, s) ≥ δ, i.e. −s·Σθℓ + Σ s_c t_cγ − Σ_{β_c = γ} s_c u_c + δ ≤ s·ψ_γ
    for (gi, g) in sset.iter().enumerate() {
        let row = b.len();
        for (i, l) in ls.iter().enumerate() {
            let c = coef(l, g);
            if c != 0.0 {
                a.push((row, i, -sg * c));
            }
        }
        for (ci, c) in circuits.iter().enumerate() {
            let mut v = 0.0;
            for (o, t) in c.outer.iter().zip(&c.shares) {
                if o == g {
                    v += t.to_f64();
                }
            }
            if c.beta == *g {
                v -= c.cover.to_f64();
            }
            if v != 0.0 {
                a.push((row, k + ci, v));
            }
        }
        if mask[gi] {
            a.push((row, v_delta, 1.0));
        }
        b.push(sg * coef(psi, g));
    }
    // δ ≤ 1, |θ_i| ≤ bound, 0 ≤ s_c ≤ bound
    let bound_row = |a: &mut Vec<(usize, usize, f64)>, b: &mut Vec<f64>, var: usize, sgn: f64, rhs: f64| {
        a.push((b.len(), var, sgn));
        b.push(rhs);
    };
    bound_row(&mut a, &mut b, v_delta, 1.0, 1.0);
    for i in 0..k {
        bound_row(&mut a, &mut b, i, 1.0, r.theta_bound);
        bound_row(&mut a, &mut b, i, -1.0, if opts.nonneg { 0.0 } else { r.theta_bound });
    }
    for ci in 0..m {
        bound_row(&mut a, &mut b, k + ci, 1.0, r.theta_bound);
        bound_row(&mut a, &mut b, k + ci, -1.0, 0.0);
    }
    let mut q = vec![0.0; n_vars];
    q[v_delta] = -1.0;
    let rows = b.len();
    let prob = ConicProblem { n_vars, q, a, b, cones: vec![Cone::Nonnegative(rows)] };
    let sol = conic::solve(&prob, r.tolerance, r.max_iterations);
    if sol.status != Status::Optimal || sol.x[v_delta] < 0.0 {
        return None;
    }
    let theta: Vec<Rational> =
        (0..k).map(|i| grid(if opts.nonneg { sol.x[i].max(0.0) } else { sol.x[i] }, r.grid_bits)).collect();
    let scaled = circuits
        .iter()
        .enumerate()
        .filter_map(|(ci, c)| {
            let s = grid(sol.x[k + ci].max(0.0), r.grid_bits);
            (s > 0).then(|| Circuit {
                beta: c.beta,
                outer: c.outer.clone(),
                weights: c.weights.clone(),
                shares: c.shares.iter().map(|t| Rational::from(t * &s)).collect(),
                cover: Rational::from(&c.cover * &s),
            })
        })
        .collect();
    Some((theta, scaled, sol.seconds))
}

/// Monomials of S that carry the margin: all of them, or (interior) those that are not vertices of conv S.
fn margin_mask(sset: &[Mono], interior: bool) -> Vec<bool> {
    if !interior {
        return vec![true; sset.len()];
    }
    let v = hull_vertices(sset);
    sset.iter().map(|m| !v.contains(m)).collect()
}

// ---------------------------------------------------------------- Dulac–Cherkas (THEORIE-CHERKAS)

/// Laurent exponent.
pub type LMono = (i64, i64);
type Laurent = BTreeMap<LMono, Rational>;

fn laurent_of(p: &PolyXQ) -> Laurent {
    let mut l = Laurent::new();
    for ((i, j, _), c) in &p.t {
        *l.entry((*i as i64, *j as i64)).or_default() += c;
    }
    l
}

/// xy·M_β for V = z^β: z^β (β₁ y f₁ + β₂ x f₂ + κ xy div f), M = ⟨∇V, f⟩ + κ V div f (THEORIE-CHERKAS §1, h = 1;
/// a weight x^a y^b is absorbed in V, (V, h) ≡ (h^κ V, 1)).
///
/// Exponents are on the lattice (1/q)Z²: `beta` holds q·β, and the result holds q·(exponents), i.e. the condition
/// written in u = x^{1/q}, v = y^{1/q}, which leaves positivity on Q unchanged.
fn cherkas_term(f1: &Laurent, f2: &Laurent, div: &Laurent, kappa: &Rational, beta: LMono, q: i64) -> Laurent {
    let mut out = Laurent::new();
    let (b0, b1) = (Rational::from((beta.0, q)), Rational::from((beta.1, q)));
    let mut add = |e: LMono, c: Rational| {
        if c != 0 {
            *out.entry((q * e.0 + beta.0, q * e.1 + beta.1)).or_default() += c;
        }
    };
    for (e, c) in f1 {
        add((e.0, e.1 + 1), Rational::from(c * &b0));
    }
    for (e, c) in f2 {
        add((e.0 + 1, e.1), Rational::from(c * &b1));
    }
    for (e, c) in div {
        add((e.0 + 1, e.1 + 1), Rational::from(c * kappa));
    }
    out.retain(|_, c| *c != 0);
    out
}

/// Parts of the Cherkas condition for V = Σ_{α∈A} θ_α z^α − z^γ (γ given) or V = Σ θ_α z^α (no γ):
/// xy·z^{−s}·M = ψ + Σ θ_α ℓ_α with natural exponents; s (returned) is the shift that clears negative exponents.
/// `support` and `gamma` are given as q·α (exponents in (1/q)Z²); the parts are polynomials in (x^{1/q}, y^{1/q}).
/// Positivity on Q is unchanged by the factor xy·z^{−s} > 0.
pub fn cherkas_parts(
    f: &Field,
    kappa: &Rational,
    support: &[LMono],
    gamma: Option<LMono>,
    q: i64,
) -> (Poly2, Vec<Poly2>, LMono) {
    let f1 = laurent_of(&f.f1);
    let f2 = laurent_of(&f.f2);
    let div = laurent_of(&f.f1.derive(0).plus(&f.f2.derive(1)));
    let mut psi = Laurent::new();
    if let Some(g) = gamma {
        for (e, c) in cherkas_term(&f1, &f2, &div, kappa, g, q) {
            psi.insert(e, -c);
        }
    }
    let ls: Vec<Laurent> = support.iter().map(|&b| cherkas_term(&f1, &f2, &div, kappa, b, q)).collect();
    let all = psi.keys().chain(ls.iter().flat_map(|l| l.keys()));
    let shift = all.fold((0i64, 0i64), |s, e| (s.0.min(e.0), s.1.min(e.1)));
    let nat = |l: &Laurent| -> Poly2 {
        l.iter().map(|(e, c)| (((e.0 - shift.0) as usize, (e.1 - shift.1) as usize), c.clone())).collect()
    };
    (nat(&psi), ls.iter().map(nat).collect(), shift)
}

// ---------------------------------------------------------------- JSON interface

fn q(v: &Value) -> Result<Rational, String> {
    crate::api::q(v)
}

fn poly_json(v: &Value, name: &str) -> Result<PolyXQ, String> {
    let arr = v.as_array().ok_or(format!("{name}: list of [i, j, coefficient] expected"))?;
    let mut mon = vec![];
    for t in arr {
        let t = t.as_array().filter(|t| t.len() == 3).ok_or(format!("{name}: entry [i, j, coefficient] expected"))?;
        let i = t[0].as_u64().ok_or(format!("{name}: exponent i must be a natural number"))? as usize;
        let j = t[1].as_u64().ok_or(format!("{name}: exponent j must be a natural number"))? as usize;
        mon.push(((i, j), vec![q(&t[2])?]));
    }
    Ok(PolyXQ::from_affine(0, &mon))
}

fn mono_json(m: &Mono) -> Value {
    json!([m.0, m.1])
}

fn poly_out(p: &Poly2) -> Value {
    Value::Array(p.iter().map(|(m, c)| json!([m.0, m.1, c.to_string()])).collect())
}

fn circuit_json(c: &Circuit) -> Value {
    json!({
        "beta": mono_json(&c.beta),
        "outer": c.outer.iter().map(mono_json).collect::<Vec<_>>(),
        "weights": c.weights.iter().map(|w| w.to_string()).collect::<Vec<_>>(),
        "shares": c.shares.iter().map(|w| w.to_string()).collect::<Vec<_>>(),
        "cover": c.cover.to_string(),
    })
}

fn circuit_from_json(v: &Value) -> Result<Circuit, String> {
    let m = |x: &Value| -> Result<Mono, String> {
        let a = x.as_array().filter(|a| a.len() == 2).ok_or("circuit: monomial [i, j] expected")?;
        Ok((a[0].as_u64().ok_or("exponent")? as usize, a[1].as_u64().ok_or("exponent")? as usize))
    };
    let list = |k: &str| v[k].as_array().ok_or(format!("circuit: field \"{k}\" missing"));
    Ok(Circuit {
        beta: m(&v["beta"])?,
        outer: list("outer")?.iter().map(m).collect::<Result<_, _>>()?,
        weights: list("weights")?.iter().map(q).collect::<Result<_, _>>()?,
        shares: list("shares")?.iter().map(q).collect::<Result<_, _>>()?,
        cover: q(&v["cover"])?,
    })
}

fn found_json(f: &Found) -> Value {
    let (verdict, reason) = match &f.outcome {
        Ok(l) => (l.name(), Value::Null),
        Err(e) => ("not_concluded", json!(e)),
    };
    json!({
        "verdict": verdict,
        "reason": reason,
        "sign": if f.sign < 0 { "-" } else { "+" },
        "margin": f.margin,
        "theta": f.theta.iter().map(|t| t.to_string()).collect::<Vec<_>>(),
        "polynomial": poly_out(&f.polynomial),
        "circuits": f.circuits.iter().map(circuit_json).collect::<Vec<_>>(),
        "pseudo_moments": f.pseudo_moments.as_ref().map(|pm| pm.iter().map(|(m, y)| json!([m.0, m.1, y])).collect::<Vec<_>>()),
        "seconds": f.seconds,
    })
}

/// Command `toric_dulac`. Input: {"field": {"f1": [[i, j, c]…], "f2": […]}, "degree": d (default 1),
/// "mode": "search" (default) | "judge" | "polynomial", "sign": "+" | "-" | "auto" (search, default "auto"),
/// "theta": [...] (judge, polynomial), "circuits": [...] (judge)}.
/// Mode "cherkas" (THEORIE-CHERKAS): {"kappa": q, "support": [[i, j]…] (integers, may be negative),
/// "gamma": [i, j] (V = Σ θ_α z^α − z^γ, class "log_convex", θ ≥ 0) or null (class "free"),
/// "margin": "all" | "interior", "denominator": q (exponents of support and gamma are q·α; default 1)}; searches M = ⟨∇V, f⟩ + κ V div f > 0 on Q (positivity of xy·z^{−shift}·M).
pub fn call_json(d: &Value, r: &Rules) -> Result<Value, String> {
    let fv = d.get("field").ok_or("toric_dulac: field \"field\" missing")?;
    let field = Field { f1: poly_json(&fv["f1"], "f1")?, f2: poly_json(&fv["f2"], "f2")? };
    let deg = d.get("degree").map_or(Ok(1), |v| v.as_u64().filter(|&x| x >= 1).ok_or("degree: integer ≥ 1"))? as usize;
    let (psi, ls) = dulac_parts(&field, deg);
    let rules = json!({"theta_bound": r.theta_bound, "tolerance": r.tolerance, "grid_bits": r.grid_bits,
        "weight_floor": r.weight_floor, "max_weight_denominator": r.max_weight_denominator});
    let theta_in = || -> Result<Vec<Rational>, String> {
        let t = d["theta"].as_array().ok_or("toric_dulac: field \"theta\" missing")?;
        if t.len() != ls.len() {
            return Err(format!("theta: {} values expected for degree {deg}", ls.len()));
        }
        t.iter().map(q).collect()
    };
    let sign_of = |s: &str| match s {
        "+" => Ok(1),
        "-" => Ok(-1),
        x => Err(format!("sign: \"+\" or \"-\", not \"{x}\"")),
    };
    match d.get("mode").and_then(|m| m.as_str()).unwrap_or("search") {
        "polynomial" => {
            let p = dulac_polynomial(&psi, &ls, &theta_in()?);
            Ok(json!({"polynomial": poly_out(&p), "psi": poly_out(&psi),
                "l": ls.iter().map(poly_out).collect::<Vec<_>>(), "basis": basis_monomials(deg)}))
        }
        "judge" => {
            let sign = sign_of(d["sign"].as_str().ok_or("judge: field \"sign\" missing")?)?;
            let p = dulac_polynomial(&psi, &ls, &theta_in()?);
            let circuits: Vec<Circuit> = d["circuits"]
                .as_array()
                .ok_or("judge: field \"circuits\" missing")?
                .iter()
                .map(circuit_from_json)
                .collect::<Result<_, _>>()?;
            let (verdict, reason, left) = match judge(&p, sign, &circuits, r.max_weight_denominator) {
                Ok((l, left)) => (l.name(), Value::Null, poly_out(&left)),
                Err(e) => ("not_concluded", json!(e), Value::Null),
            };
            Ok(
                json!({"verdict": verdict, "reason": reason, "polynomial": poly_out(&p), "leftover": left, "rules": rules}),
            )
        }
        "search" => {
            let signs: Vec<i32> = match d.get("sign").and_then(|s| s.as_str()).unwrap_or("auto") {
                "auto" => vec![-1, 1],
                s => vec![sign_of(s)?],
            };
            let found: Vec<Found> = signs.iter().map(|&s| search(&psi, &ls, s, r)).collect();
            let best = found
                .iter()
                .find(|f| f.outcome.is_ok())
                .or_else(|| found.iter().max_by(|a, b| a.margin.total_cmp(&b.margin)))
                .ok_or("search: no sign")?;
            let mut out = found_json(best);
            out["tried"] = Value::Array(found.iter().map(|f| json!({"sign": f.sign, "margin": f.margin})).collect());
            out["rules"] = rules;
            Ok(out)
        }
        "cherkas" => {
            let kappa = q(d.get("kappa").ok_or("cherkas: field \"kappa\" missing")?)?;
            if kappa == 0 {
                return Err("cherkas: kappa must be non-zero".into());
            }
            let lmono = |v: &Value| -> Result<LMono, String> {
                let a = v.as_array().filter(|a| a.len() == 2).ok_or("cherkas: exponent [i, j] expected")?;
                Ok((
                    a[0].as_i64().ok_or("cherkas: integer exponent")?,
                    a[1].as_i64().ok_or("cherkas: integer exponent")?,
                ))
            };
            let support: Vec<LMono> = d["support"]
                .as_array()
                .ok_or("cherkas: field \"support\" missing")?
                .iter()
                .map(lmono)
                .collect::<Result<_, _>>()?;
            let gamma = match d.get("gamma") {
                None | Some(Value::Null) => None,
                Some(v) => Some(lmono(v)?),
            };
            let class =
                d.get("class").and_then(|c| c.as_str()).unwrap_or(if gamma.is_some() { "log_convex" } else { "free" });
            let nonneg = match class {
                "log_convex" => {
                    let g = gamma.ok_or("cherkas: class log_convex needs gamma")?;
                    if support.contains(&g) {
                        return Err("cherkas: gamma must not belong to the support".into());
                    }
                    true
                }
                "free" => false,
                c => return Err(format!("cherkas: class \"log_convex\" or \"free\", not \"{c}\"")),
            };
            let margin_interior = match d.get("margin").and_then(|m| m.as_str()).unwrap_or("all") {
                "all" => false,
                "interior" => true,
                m => return Err(format!("cherkas: margin \"all\" or \"interior\", not \"{m}\"")),
            };
            let qd = d
                .get("denominator")
                .map_or(Ok(1), |v| v.as_i64().filter(|&x| x >= 1).ok_or("cherkas: denominator ≥ 1"))?;
            let (cpsi, cls, shift) = cherkas_parts(&field, &kappa, &support, gamma, qd);
            let f = search_with(&cpsi, &cls, 1, r, SearchOpts { nonneg, margin_interior });
            let mut out = found_json(&f);
            out["shift"] = json!([shift.0, shift.1]);
            out["denominator"] = json!(qd);
            out["class"] = json!(class);
            out["kappa"] = json!(kappa.to_string());
            out["rules"] = rules;
            Ok(out)
        }
        m => Err(format!("toric_dulac: mode \"search\", \"judge\", \"polynomial\" or \"cherkas\", not \"{m}\"")),
    }
}
