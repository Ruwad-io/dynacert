//! Exact sign certificate of a polynomial H(x, λ) on a two-dimensional semi-algebraic set
//! {λ > 0, s·c(λ) > 0, x > a(λ)} by a cylindrical algebraic decomposition (CAD) over λ.
//!
//! Projection: the leading coefficient of H in x, the resultant Res_x(H, ∂H/∂x) (discriminant up to that leading
//! coefficient), the value of H on the boundary x = a(λ) (numerator), and the numerator and denominator of the
//! condition c(λ). On each open λ-cell between consecutive positive roots of these polynomials, the number of real
//! roots of H(·, λ) in ]a(λ), ∞[ is constant; one rational λ per cell is enough. For that λ, H(·, λ) is tested at one
//! rational point of each open interval cut out by its roots in ]a(λ), ∞[. All roots are isolated by Sturm sequences
//! over ℚ (rug rationals), never by floating point. The critical λ themselves are covered by continuity, so the
//! certificate is for H ≥ 0 (closed condition).
//!
//! A projection polynomial that is identically zero is a refusal (the decomposition would not be valid), not a pass.
//!
//! Used by THEORIE-CHERKAS §10–§11 (Liénard reduction of planar mass-action networks; monotonicity of f/g for
//! Zhang's theorem and f + α g ≥ 0 for lemma B). Ported from pistes/banaji-cycle/code/zhang_cad.py, after the
//! referee report RAPPORT-LIENARD-1 (point S2: sample points chosen from isolating intervals only).
use rug::Rational;
use serde_json::{json, Value};
use std::cmp::Ordering;

/// Univariate polynomial over ℚ, coefficients from degree 0 upwards, no trailing zero.
pub type U = Vec<Rational>;

/// Fixed rules (no hand-set parameter): the only constant is the Cauchy root bound, which is exact.
pub struct Rules;

impl Rules {
    pub fn standard() -> Self {
        Rules
    }
}

fn zero() -> Rational {
    Rational::new()
}

pub fn trim(mut p: U) -> U {
    while p.last().is_some_and(|c| c.cmp0() == Ordering::Equal) {
        p.pop();
    }
    p
}

pub fn eval(p: &[Rational], t: &Rational) -> Rational {
    let mut r = zero();
    for c in p.iter().rev() {
        r *= t;
        r += c;
    }
    r
}

fn deriv(p: &[Rational]) -> U {
    trim(p.iter().enumerate().skip(1).map(|(k, c)| Rational::from(c * k as u32)).collect())
}

fn add(a: &[Rational], b: &[Rational]) -> U {
    let n = a.len().max(b.len());
    trim((0..n).map(|i| Rational::from(a.get(i).unwrap_or(&zero()) + b.get(i).unwrap_or(&zero()))).collect())
}

fn mul(a: &[Rational], b: &[Rational]) -> U {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut r = vec![zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            r[i + j] += Rational::from(x * y);
        }
    }
    trim(r)
}

fn neg(a: &[Rational]) -> U {
    a.iter().map(|c| Rational::from(-c)).collect()
}

/// Euclidean division over ℚ: (quotient, remainder).
fn divrem(a: &[Rational], b: &[Rational]) -> (U, U) {
    let b = trim(b.to_vec());
    assert!(!b.is_empty(), "division by the zero polynomial");
    let mut r = trim(a.to_vec());
    if r.len() < b.len() {
        return (vec![], r);
    }
    let mut q = vec![zero(); r.len() - b.len() + 1];
    let lb = b.last().unwrap().clone();
    while r.len() >= b.len() && !r.is_empty() {
        let k = r.len() - b.len();
        let c = Rational::from(r.last().unwrap() / &lb);
        for (i, bi) in b.iter().enumerate() {
            r[k + i] -= Rational::from(&c * bi);
        }
        q[k] = c;
        r.pop();
        r = trim(r);
    }
    (trim(q), r)
}

fn monic(p: U) -> U {
    match p.last() {
        None => p,
        Some(l) => {
            let l = l.clone();
            p.into_iter().map(|c| c / &l).collect()
        }
    }
}

fn gcd(a: &[Rational], b: &[Rational]) -> U {
    let (mut a, mut b) = (trim(a.to_vec()), trim(b.to_vec()));
    while !b.is_empty() {
        let (_, r) = divrem(&a, &b);
        a = b;
        b = r;
    }
    monic(a)
}

/// Square-free part p / gcd(p, p').
pub fn squarefree(p: &[Rational]) -> U {
    let p = trim(p.to_vec());
    if p.len() <= 2 {
        return p;
    }
    let g = gcd(&p, &deriv(&p));
    divrem(&p, &g).0
}

/// Sturm sequence of a square-free polynomial.
fn sturm(p: &[Rational]) -> Vec<U> {
    let mut s = vec![trim(p.to_vec()), deriv(p)];
    while !s.last().unwrap().is_empty() {
        let n = s.len();
        let (_, r) = divrem(&s[n - 2], &s[n - 1]);
        s.push(neg(&r));
    }
    s.pop();
    s
}

fn variations(signs: impl Iterator<Item = Ordering>) -> usize {
    let mut last = Ordering::Equal;
    let mut v = 0;
    for s in signs.filter(|s| *s != Ordering::Equal) {
        if last != Ordering::Equal && s != last {
            v += 1;
        }
        last = s;
    }
    v
}

fn var_at(seq: &[U], t: &Rational) -> usize {
    variations(seq.iter().map(|p| eval(p, t).cmp0()))
}

/// Number of distinct real roots in ]lo, hi] of the square-free polynomial with Sturm sequence `seq`.
fn count(seq: &[U], lo: &Rational, hi: &Rational) -> usize {
    var_at(seq, lo) - var_at(seq, hi)
}

/// Cauchy bound: every real root has |t| < 1 + max |c_i / c_d|.
fn cauchy(p: &[Rational]) -> Rational {
    let l = p.last().unwrap().clone().abs();
    let mut m = zero();
    for c in &p[..p.len() - 1] {
        let r = Rational::from(c / &l).abs();
        if r > m {
            m = r;
        }
    }
    m + 1u32
}

/// Disjoint rational isolating intervals ]u, v] of the real roots of p in ]lo, ∞[, increasing, with u ≥ lo. An exact
/// rational root is returned as a degenerate interval [r, r].
pub fn isolate(p: &[Rational], lo: &Rational) -> Vec<(Rational, Rational)> {
    let p = squarefree(p);
    if p.len() <= 1 {
        return vec![];
    }
    let seq = sturm(&p);
    let hi = cauchy(&p);
    if hi <= *lo {
        return vec![];
    }
    let mut out = vec![];
    let mut stack = vec![(lo.clone(), hi)];
    while let Some((u, v)) = stack.pop() {
        let n = count(&seq, &u, &v);
        if n == 0 {
            continue;
        }
        if n == 1 {
            if eval(&p, &v).cmp0() == Ordering::Equal {
                out.push((v.clone(), v));
            } else {
                out.push((u, v));
            }
            continue;
        }
        let m = Rational::from(&u + &v) / 2u32;
        stack.push((u, m.clone()));
        stack.push((m, v));
    }
    out.sort_by(|a, b| a.0.cmp(&b.0));
    out
}

/// One rational point in each open interval cut out by the roots of p in ]lo, ∞[ (lo excluded), plus one beyond.
pub fn sample_points(p: &[Rational], lo: &Rational) -> Vec<Rational> {
    let pf = squarefree(p);
    if pf.len() <= 1 {
        return vec![Rational::from(lo + 1u32)];
    }
    let seq = sturm(&pf);
    let mut pts = vec![];
    let mut left = lo.clone();
    for (u, v) in isolate(&pf, lo) {
        // the root r lies in ]u, v] (or r = u = v) and r > left; shrink until a rational point of ]left, r[ is known
        let (mut u, mut v) = (u, v);
        while u <= left && u != v {
            let m = Rational::from(&u + &v) / 2u32;
            if count(&seq, &u, &m) >= 1 {
                v = m;
            } else {
                u = m;
            }
        }
        let below = u.clone(); // r > u, or r = u = v : every point of ]left, below[ is < r
        if below > left {
            pts.push(Rational::from(&left + &below) / 2u32);
        }
        left = v;
    }
    pts.push(left + 1u32);
    pts
}

/// Bivariate polynomial H(x, λ) = Σ_i h_i(λ) x^i.
pub type B = Vec<U>;

fn b_trim(mut h: B) -> B {
    for c in h.iter_mut() {
        *c = trim(std::mem::take(c));
    }
    while h.last().is_some_and(|c| c.is_empty()) {
        h.pop();
    }
    h
}

fn b_deriv_x(h: &B) -> B {
    b_trim(
        h.iter().enumerate().skip(1).map(|(k, c)| c.iter().map(|q| Rational::from(q * k as u32)).collect()).collect(),
    )
}

/// Exact division in ℚ[λ] (panics if not exact: only called by the Bareiss algorithm, where it is).
fn exact_div(a: &[Rational], b: &[Rational]) -> U {
    let (q, r) = divrem(a, b);
    assert!(r.is_empty(), "Bareiss: inexact division");
    q
}

/// Determinant over ℚ[λ] by fraction-free Bareiss elimination.
fn det(mut m: Vec<Vec<U>>) -> U {
    let n = m.len();
    if n == 0 {
        return vec![Rational::from(1)];
    }
    let mut sign = 1i32;
    let mut prev: U = vec![Rational::from(1)];
    for k in 0..n - 1 {
        if m[k][k].is_empty() {
            match (k + 1..n).find(|&i| !m[i][k].is_empty()) {
                Some(i) => {
                    m.swap(k, i);
                    sign = -sign;
                }
                None => return vec![],
            }
        }
        for i in k + 1..n {
            for j in k + 1..n {
                let a = mul(&m[i][j], &m[k][k]);
                let b = mul(&m[i][k], &m[k][j]);
                m[i][j] = exact_div(&add(&a, &neg(&b)), &prev);
            }
            m[i][k] = vec![];
        }
        prev = m[k][k].clone();
    }
    let d = m[n - 1][n - 1].clone();
    if sign < 0 {
        neg(&d)
    } else {
        d
    }
}

/// Resultant in x of two bivariate polynomials (Sylvester matrix over ℚ[λ]).
pub fn resultant_x(a: &B, b: &B) -> U {
    let (a, b) = (b_trim(a.clone()), b_trim(b.clone()));
    let (m, n) = (a.len().saturating_sub(1), b.len().saturating_sub(1));
    if m == 0 || n == 0 {
        return vec![Rational::from(1)];
    }
    let size = m + n;
    let mut s = vec![vec![U::new(); size]; size];
    for i in 0..n {
        for (k, c) in a.iter().rev().enumerate() {
            s[i][i + k] = c.clone();
        }
    }
    for i in 0..m {
        for (k, c) in b.iter().rev().enumerate() {
            s[n + i][i + k] = c.clone();
        }
    }
    det(s)
}

fn pow(p: &[Rational], e: usize) -> U {
    (0..e).fold(vec![Rational::from(1)], |acc, _| mul(&acc, p))
}

/// Numerator of H(a(λ), λ) with a = an/ad: Σ h_i an^i ad^{d−i}.
fn boundary(h: &B, an: &[Rational], ad: &[Rational]) -> U {
    let d = h.len() - 1;
    h.iter().enumerate().fold(vec![], |acc, (i, hi)| add(&acc, &mul(hi, &mul(&pow(an, i), &pow(ad, d - i)))))
}

/// Specialise λ = s: H(·, s) ∈ ℚ[x].
fn at_lambda(h: &B, s: &Rational) -> U {
    trim(h.iter().map(|c| eval(c, s)).collect())
}

/// Region {λ > 0, sign(c_num(λ)·c_den(λ)) = c_sign, x > an(λ)/ad(λ)} (an = [] means x > 0).
pub struct Region {
    pub an: U,
    pub ad: U,
    pub c_num: U,
    pub c_den: U,
    pub c_sign: Ordering,
}

pub enum Outcome {
    /// H ≥ 0 on the region; number of λ-cells that meet the region.
    Nonnegative { cells: usize },
    /// H(x, λ) < 0 at this rational point of the region.
    Negative { lambda: Rational, x: Rational },
}

pub fn certify(h: &B, reg: &Region, _rules: &Rules) -> Result<Outcome, String> {
    let h = b_trim(h.clone());
    if h.is_empty() {
        return Ok(Outcome::Nonnegative { cells: 0 });
    }
    let lc = h.last().unwrap().clone();
    let disc = if h.len() >= 3 { resultant_x(&h, &b_deriv_x(&h)) } else { vec![Rational::from(1)] };
    let (an, ad) = if reg.an.is_empty() { (vec![], vec![Rational::from(1)]) } else { (reg.an.clone(), reg.ad.clone()) };
    // boundary value: H(0, λ) = h_0(λ) when a = 0, else the numerator of H(a(λ), λ)
    let bord = if an.is_empty() { h[0].clone() } else { boundary(&h, &an, &ad) };
    let mut proj: Vec<U> = vec![lc, disc, bord, reg.c_num.clone(), reg.c_den.clone()];
    if !an.is_empty() {
        proj.push(ad.clone());
    }
    let mut prod: U = vec![Rational::from(1)];
    for (i, p) in proj.iter().enumerate() {
        let p = trim(p.clone());
        if p.is_empty() {
            return Err(format!("cad2: projection polynomial number {i} is identically zero"));
        }
        prod = mul(&prod, &squarefree(&p));
    }
    // sample λ: one rational point in each open interval of ]0, ∞[ minus the critical roots
    let samples = sample_points(&prod, &zero());
    let mut cells = 0;
    for s in samples {
        if s.cmp0() != Ordering::Greater || eval(&prod, &s).cmp0() == Ordering::Equal {
            continue;
        }
        let c = eval(&reg.c_num, &s) * eval(&reg.c_den, &s);
        if c.cmp0() != reg.c_sign {
            continue;
        }
        cells += 1;
        let av = if an.is_empty() { zero() } else { eval(&an, &s) / eval(&ad, &s) };
        let hs = at_lambda(&h, &s);
        if hs.is_empty() {
            continue;
        }
        for p in sample_points(&hs, &av) {
            if eval(&hs, &p).cmp0() == Ordering::Less {
                return Ok(Outcome::Negative { lambda: s, x: p });
            }
        }
    }
    Ok(Outcome::Nonnegative { cells })
}

fn upoly(v: &Value, what: &str) -> Result<U, String> {
    let mut p: U = vec![];
    for t in v.as_array().ok_or_else(|| format!("cad2: {what}: list of [degree, coefficient] expected"))? {
        let j = t[0].as_u64().ok_or_else(|| format!("cad2: {what}: degree expected"))? as usize;
        let c = crate::api::q(&t[1])?;
        if p.len() <= j {
            p.resize(j + 1, zero());
        }
        p[j] += c;
    }
    Ok(trim(p))
}

/// JSON mode. Input: {"h": [[i, j, "p/q"], …] (coefficient of x^i λ^j), "a": null | {"num": [[j, c]…],
/// "den": [[j, c]…]}, "condition": {"num": [[j, c]…], "den": [[j, c]…], "sign": -1 | 1}}.
/// Output: {"verdict": "nonnegative", "cells": n} or {"verdict": "negative", "lambda": "p/q", "x": "p/q"}.
pub fn call_json(d: &Value, rules: &Rules) -> Result<Value, String> {
    let mut h: B = vec![];
    for t in d["h"].as_array().ok_or("cad2: field \"h\" (list of [i, j, coefficient]) missing")? {
        let i = t[0].as_u64().ok_or("cad2: h: degree in x expected")? as usize;
        let j = t[1].as_u64().ok_or("cad2: h: degree in λ expected")? as usize;
        let c = crate::api::q(&t[2])?;
        if h.len() <= i {
            h.resize(i + 1, vec![]);
        }
        if h[i].len() <= j {
            h[i].resize(j + 1, zero());
        }
        h[i][j] += c;
    }
    let (an, ad) = if d["a"].is_null() {
        (vec![], vec![Rational::from(1)])
    } else {
        (upoly(&d["a"]["num"], "a.num")?, upoly(&d["a"]["den"], "a.den")?)
    };
    if !d["a"].is_null() && ad.is_empty() {
        return Err("cad2: a.den is zero".into());
    }
    let cond = &d["condition"];
    let c_sign = match cond["sign"].as_i64() {
        Some(1) => Ordering::Greater,
        Some(-1) => Ordering::Less,
        _ => return Err("cad2: condition.sign must be 1 or -1".into()),
    };
    let reg = Region {
        an,
        ad,
        c_num: upoly(&cond["num"], "condition.num")?,
        c_den: upoly(&cond["den"], "condition.den")?,
        c_sign,
    };
    Ok(match certify(&h, &reg, rules)? {
        Outcome::Nonnegative { cells } => json!({"verdict": "nonnegative", "cells": cells}),
        Outcome::Negative { lambda, x } => {
            json!({"verdict": "negative", "lambda": lambda.to_string(), "x": x.to_string()})
        }
    })
}
