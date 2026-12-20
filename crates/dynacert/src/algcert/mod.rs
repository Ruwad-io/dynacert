//! Algebraic certificates (THEORIE-CERTIFICATS-ALGEBRIQUES, statements CA-*).
//!
//! Generic: no equation name appears here; families are tests. Every judge in this module does exact rational
//! algebra only (products, derivatives, exact divisions, determinants, resultants by norms) followed by Bernstein
//! sign certificates (`verdict::positive_auto`). Witnesses come from any proposer and are never trusted.
//!
//! Submodules:
//! * `chebyshev`: Wronskian certificates of extended complete Chebyshev (ECT) systems: polynomial families with
//!   exact normalisation at the end point (CA-T1), with bounded remainders (CA-T2), Abelian integrals by divided
//!   differences on the involution arc A(x) = A(z) (CA-T3);
//! * `logpoly`: sign of log-polynomials Σ c x^k (log x)^j on ]0, δ] × Π, and Chebyshev for them (Euler Wronskian);
//! * `centre`: centre certificates (Darboux inverse integrating factor CA-D, linear reversibility, composition on a
//!   rational curve CG-COMP), on a parameter box or modulo an ideal (CA-D/J);
//! * `bautin`: exact focal values in Q[λ], ideal cofactor certificates, and the finite certificate "the centre
//!   variety is V(V_1..V_N)" (CA-BN).
//!
//! Sparse polynomials (`SPoly`) are used for the algebra (Wronskians and focal values have many variables and few
//! monomials); they are converted to the dense tensor `Poly` only for the Bernstein sign test. No Rust crate offers
//! exact multivariate polynomials over GMP rationals with a compatible licence (symbolica is not open source;
//! feanor-math has no GMP rationals); the operations needed here are simple.
//! Added on 2026-12-20 (thread "Ajouter à G des certificats algébriques"). AI-written, not yet reviewed.
use crate::poly::{BoxDomain, Poly};
use crate::verdict::{positive_auto, Issue};
use rug::Rational;
use serde_json::{json, Value};
use std::cmp::Ordering;
use std::collections::BTreeMap;

pub mod bautin;
pub mod centre;
pub(crate) mod chart;
pub mod chebyshev;
pub(crate) mod contact_matrix;
pub mod cycle;
pub(crate) mod dulac_chain;
pub(crate) mod dulac_rolle;
pub mod fold;
pub(crate) mod homogeneous;
pub mod ideal;
pub mod logpoly;
pub(crate) mod polycycle;
pub(crate) mod polycycle_blocks;
pub(crate) mod polycycle_identity;
pub(crate) mod polycycle_partial;
pub(crate) mod polycycle_split;
pub(crate) mod polycycle_upper;
pub(crate) mod rings;
pub mod torus;

/// Internal settings (zero-settings rule).
pub struct Rules {
    /// Subdivision depth of the interval pass of the Bernstein sign test (same default as the `api` commands).
    pub depth: usize,
    /// Extra exact subdivision levels on the cells left open.
    pub exact_depth: usize,
    /// Largest Wronskian order accepted (n! growth of the expansion; 8 covers every bench of the project).
    pub max_order: usize,
    /// Bits of the MPFR enclosures of log (logpoly).
    pub log_bits: u32,
    /// Halvings of the end cell ]0, u] tried by logpoly before giving up.
    pub max_halvings: usize,
    /// Depth of the x-subdivision of logpoly on [u, δ] (correlation L = log x kept by hand).
    pub log_depth: usize,
    /// Bernstein depth inside one x-cell of logpoly (the x-bisection does the rest).
    pub cell_depth: usize,
}
impl Rules {
    pub fn standard() -> Self {
        Rules {
            depth: 24,
            exact_depth: 6,
            max_order: 8,
            log_bits: 128,
            max_halvings: 40,
            log_depth: 14,
            cell_depth: 10,
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Sparse polynomials over Q
// ---------------------------------------------------------------------------------------------------------------

/// Sparse polynomial in `nv` variables: exponent vector ↦ non-zero rational coefficient.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SPoly {
    pub nv: usize,
    pub t: BTreeMap<Vec<u32>, Rational>,
}

impl SPoly {
    pub fn zero(nv: usize) -> Self {
        SPoly { nv, t: BTreeMap::new() }
    }
    pub fn constant(nv: usize, q: Rational) -> Self {
        let mut p = SPoly::zero(nv);
        if q.cmp0() != Ordering::Equal {
            p.t.insert(vec![0; nv], q);
        }
        p
    }
    pub fn one(nv: usize) -> Self {
        SPoly::constant(nv, Rational::from(1))
    }
    pub fn var(nv: usize, i: usize) -> Self {
        let mut e = vec![0; nv];
        e[i] = 1;
        let mut p = SPoly::zero(nv);
        p.t.insert(e, Rational::from(1));
        p
    }
    pub fn is_zero(&self) -> bool {
        self.t.is_empty()
    }
    fn add_term(&mut self, e: Vec<u32>, c: Rational) {
        if c.cmp0() == Ordering::Equal {
            return;
        }
        match self.t.get_mut(&e) {
            Some(v) => {
                *v += c;
                if v.cmp0() == Ordering::Equal {
                    self.t.remove(&e);
                }
            }
            None => {
                self.t.insert(e, c);
            }
        }
    }
    pub fn add(&self, o: &SPoly) -> SPoly {
        let mut r = self.clone();
        for (e, c) in &o.t {
            r.add_term(e.clone(), c.clone());
        }
        r
    }
    pub fn sub(&self, o: &SPoly) -> SPoly {
        let mut r = self.clone();
        for (e, c) in &o.t {
            r.add_term(e.clone(), Rational::from(-c));
        }
        r
    }
    pub fn neg(&self) -> SPoly {
        self.scale(&Rational::from(-1))
    }
    pub fn scale(&self, q: &Rational) -> SPoly {
        if q.cmp0() == Ordering::Equal {
            return SPoly::zero(self.nv);
        }
        SPoly { nv: self.nv, t: self.t.iter().map(|(e, c)| (e.clone(), Rational::from(c * q))).collect() }
    }
    pub fn mul(&self, o: &SPoly) -> SPoly {
        let mut r = SPoly::zero(self.nv);
        for (ea, ca) in &self.t {
            for (eb, cb) in &o.t {
                let e: Vec<u32> =
                    ea.iter().zip(eb).map(|(a, b)| a.checked_add(*b).expect("polynomial exponent overflow")).collect();
                r.add_term(e, Rational::from(ca * cb));
            }
        }
        r
    }
    pub fn pow(&self, k: u32) -> SPoly {
        let mut r = SPoly::one(self.nv);
        for _ in 0..k {
            r = r.mul(self);
        }
        r
    }
    /// ∂/∂x_i
    pub fn deriv(&self, i: usize) -> SPoly {
        let mut r = SPoly::zero(self.nv);
        for (e, c) in &self.t {
            if e[i] > 0 {
                let mut f = e.clone();
                f[i] -= 1;
                r.add_term(f, Rational::from(c * e[i]));
            }
        }
        r
    }
    /// Substitute x_i = q (the variable stays, with degree 0).
    pub fn subst(&self, i: usize, q: &Rational) -> SPoly {
        let mut r = SPoly::zero(self.nv);
        for (e, c) in &self.t {
            let mut f = e.clone();
            let k = f[i];
            f[i] = 0;
            let mut t = c.clone();
            for _ in 0..k {
                t *= q;
            }
            r.add_term(f, t);
        }
        r
    }
    /// Substitute x_i = p (a polynomial in the same variables).
    pub fn compose(&self, i: usize, p: &SPoly) -> SPoly {
        let mut by_power: BTreeMap<u32, SPoly> = BTreeMap::new();
        for (e, c) in &self.t {
            let mut f = e.clone();
            let k = f[i];
            f[i] = 0;
            by_power.entry(k).or_insert_with(|| SPoly::zero(self.nv)).add_term(f, c.clone());
        }
        let mut r = SPoly::zero(self.nv);
        let mut pk = SPoly::one(self.nv);
        let mut k = 0;
        for (kk, q) in by_power {
            while k < kk {
                pk = pk.mul(p);
                k += 1;
            }
            r = r.add(&q.mul(&pk));
        }
        r
    }
    /// Rename variables: variable i of self becomes variable map[i] of a ring with nv2 variables.
    pub fn remap(&self, nv2: usize, map: &[usize]) -> SPoly {
        let mut r = SPoly::zero(nv2);
        for (e, c) in &self.t {
            let mut f = vec![0u32; nv2];
            for (i, &k) in e.iter().enumerate() {
                f[map[i]] = f[map[i]].checked_add(k).expect("polynomial exponent overflow");
            }
            r.add_term(f, c.clone());
        }
        r
    }
    pub fn degree_in(&self, i: usize) -> u32 {
        self.t.keys().map(|e| e[i]).max().unwrap_or(0)
    }
    /// Largest k with x_i^k dividing self (0 for the zero polynomial).
    pub fn valuation_in(&self, i: usize) -> u32 {
        self.t.keys().map(|e| e[i]).min().unwrap_or(0)
    }
    /// self / x_i^k (exact: k ≤ valuation).
    pub fn div_var_power(&self, i: usize, k: u32) -> SPoly {
        assert!(k <= self.valuation_in(i) || self.is_zero());
        SPoly {
            nv: self.nv,
            t: self
                .t
                .iter()
                .map(|(e, c)| {
                    let mut f = e.clone();
                    f[i] -= k;
                    (f, c.clone())
                })
                .collect(),
        }
    }
    /// Coefficients in variable i: k ↦ polynomial (variable i set to degree 0).
    pub fn coeffs_in(&self, i: usize) -> BTreeMap<u32, SPoly> {
        let mut m: BTreeMap<u32, SPoly> = BTreeMap::new();
        for (e, c) in &self.t {
            let mut f = e.clone();
            let k = f[i];
            f[i] = 0;
            m.entry(k).or_insert_with(|| SPoly::zero(self.nv)).add_term(f, c.clone());
        }
        m
    }
    /// Exact evaluation at a rational point.
    pub fn eval(&self, x: &[Rational]) -> Rational {
        let mut s = Rational::new();
        for (e, c) in &self.t {
            let mut t = c.clone();
            for (k, xi) in e.iter().zip(x) {
                for _ in 0..*k {
                    t *= xi;
                }
            }
            s += t;
        }
        s
    }
    /// Constant term if the polynomial is constant.
    pub fn as_constant(&self) -> Option<Rational> {
        if self.is_zero() {
            return Some(Rational::new());
        }
        if self.t.len() == 1 {
            let (e, c) = self.t.iter().next().unwrap();
            if e.iter().all(|&k| k == 0) {
                return Some(c.clone());
            }
        }
        None
    }
    /// Division by `d` with respect to variable i (d's leading coefficient in x_i must be a non-zero constant):
    /// self = q·d + r with deg_i r < deg_i d. Exact over Q[other variables].
    pub fn divrem_in(&self, d: &SPoly, i: usize) -> (SPoly, SPoly) {
        let dd = d.degree_in(i);
        let lc = d.coeffs_in(i).remove(&dd).and_then(|p| p.as_constant()).expect("divrem_in: leading coefficient");
        assert!(lc.cmp0() != Ordering::Equal);
        let mut r = self.clone();
        let mut q = SPoly::zero(self.nv);
        loop {
            let rd = r.degree_in(i);
            if r.is_zero() || rd < dd {
                break;
            }
            let top = r.coeffs_in(i).remove(&rd).unwrap();
            let mut f = vec![0; self.nv];
            f[i] = rd - dd;
            let mono = SPoly { nv: self.nv, t: [(f, Rational::from(1) / lc.clone())].into_iter().collect() };
            let t = top.mul(&mono);
            q = q.add(&t);
            r = r.sub(&t.mul(d));
        }
        (q, r)
    }
    /// Exact quotient by x_i − x_j (None if not divisible).
    pub fn div_by_difference(&self, i: usize, j: usize) -> Option<SPoly> {
        let mut d = SPoly::var(self.nv, i);
        d = d.sub(&SPoly::var(self.nv, j));
        let (q, r) = self.divrem_in(&d, i);
        if r.is_zero() {
            Some(q)
        } else {
            None
        }
    }
    /// Dense tensor polynomial on the variables `keep` (all others must have degree 0).
    pub fn to_dense(&self, keep: &[usize]) -> Poly<Rational> {
        // soundness guard: a variable left out of `keep` must not occur (it would be silently dropped)
        for i in 0..self.nv {
            assert!(keep.contains(&i) || self.degree_in(i) == 0, "to_dense: variable {i} occurs but is not kept");
        }
        let deg: Vec<usize> = keep.iter().map(|&i| self.degree_in(i) as usize).collect();
        let mon: Vec<(Vec<usize>, Rational)> =
            self.t.iter().map(|(e, c)| (keep.iter().map(|&i| e[i] as usize).collect(), c.clone())).collect();
        Poly::from_monomials(deg, &mon)
    }
    pub fn to_json(&self, names: &[String]) -> Value {
        json!(display(self, names))
    }
}

/// Readable form, the same syntax as the parser accepts.
pub fn display(p: &SPoly, names: &[String]) -> String {
    if p.is_zero() {
        return "0".into();
    }
    let mut s = String::new();
    for (e, c) in p.t.iter().rev() {
        let neg = c.cmp0() == Ordering::Less;
        let a = Rational::from(c.abs_ref());
        if s.is_empty() {
            if neg {
                s.push('-');
            }
        } else {
            s.push_str(if neg { " - " } else { " + " });
        }
        let mut parts: Vec<String> = vec![];
        if a != 1 || e.iter().all(|&k| k == 0) {
            parts.push(a.to_string());
        }
        for (k, n) in e.iter().zip(names) {
            match k {
                0 => {}
                1 => parts.push(n.clone()),
                _ => parts.push(format!("{n}^{k}")),
            }
        }
        s.push_str(&parts.join("*"));
    }
    s
}

// ---------------------------------------------------------------------------------------------------------------
// Parser: + - * / ^ ( ), rationals, variable names. Division only by non-zero constants.
// ---------------------------------------------------------------------------------------------------------------

struct Parser<'a> {
    s: &'a [u8],
    i: usize,
    names: &'a [String],
}

impl Parser<'_> {
    fn ws(&mut self) {
        while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() {
            self.i += 1;
        }
    }
    fn peek(&mut self) -> Option<u8> {
        self.ws();
        self.s.get(self.i).copied()
    }
    fn expr(&mut self) -> Result<SPoly, String> {
        let nv = self.names.len();
        let mut acc = match self.peek() {
            Some(b'-') => {
                self.i += 1;
                self.term()?.neg()
            }
            Some(b'+') => {
                self.i += 1;
                self.term()?
            }
            _ => self.term()?,
        };
        loop {
            match self.peek() {
                Some(b'+') => {
                    self.i += 1;
                    acc = acc.add(&self.term()?);
                }
                Some(b'-') => {
                    self.i += 1;
                    acc = acc.sub(&self.term()?);
                }
                _ => break,
            }
        }
        let _ = nv;
        Ok(acc)
    }
    fn term(&mut self) -> Result<SPoly, String> {
        let mut acc = self.power()?;
        loop {
            match self.peek() {
                Some(b'*') => {
                    self.i += 1;
                    let rhs = self.power()?;
                    if (0..acc.nv).any(|i| acc.degree_in(i) + rhs.degree_in(i) > MAX_INPUT_EXPONENT) {
                        return Err("product exponent exceeds input limit".into());
                    }
                    acc = acc.mul(&rhs);
                }
                Some(b'/') => {
                    self.i += 1;
                    let d = self.power()?;
                    let q = d.as_constant().ok_or("division by a non-constant")?;
                    if q.cmp0() == Ordering::Equal {
                        return Err("division by zero".into());
                    }
                    acc = acc.scale(&(Rational::from(1) / q));
                }
                _ => break,
            }
        }
        Ok(acc)
    }
    fn power(&mut self) -> Result<SPoly, String> {
        let b = self.atom()?;
        if self.peek() == Some(b'^') {
            self.i += 1;
            self.ws();
            let st = self.i;
            while self.i < self.s.len() && self.s[self.i].is_ascii_digit() {
                self.i += 1;
            }
            let k: u32 = std::str::from_utf8(&self.s[st..self.i])
                .unwrap()
                .parse()
                .map_err(|_| "exponent: non-negative integer expected")?;
            if k > MAX_INPUT_EXPONENT
                || (0..b.nv).any(|i| u64::from(b.degree_in(i)) * u64::from(k) > u64::from(MAX_INPUT_EXPONENT))
            {
                return Err("power exponent exceeds input limit".into());
            }
            return Ok(b.pow(k));
        }
        Ok(b)
    }
    fn atom(&mut self) -> Result<SPoly, String> {
        let nv = self.names.len();
        match self.peek() {
            Some(b'(') => {
                self.i += 1;
                let e = self.expr()?;
                if self.peek() != Some(b')') {
                    return Err("')' expected".into());
                }
                self.i += 1;
                Ok(e)
            }
            Some(b'-') => {
                self.i += 1;
                Ok(self.power()?.neg())
            }
            Some(c) if c.is_ascii_digit() || c == b'.' => {
                let st = self.i;
                while self.i < self.s.len() && (self.s[self.i].is_ascii_digit() || self.s[self.i] == b'.') {
                    self.i += 1;
                }
                let txt = std::str::from_utf8(&self.s[st..self.i]).unwrap();
                let q = if let Some((a, b)) = txt.split_once('.') {
                    let den = rug::Integer::from(10).pow(b.len() as u32);
                    let num: rug::Integer = format!("{a}{b}").parse().map_err(|_| format!("number {txt}"))?;
                    Rational::from((num, den))
                } else {
                    txt.parse::<Rational>().map_err(|_| format!("number {txt}"))?
                };
                Ok(SPoly::constant(nv, q))
            }
            Some(c) if c.is_ascii_alphabetic() || c == b'_' => {
                let st = self.i;
                while self.i < self.s.len() && (self.s[self.i].is_ascii_alphanumeric() || self.s[self.i] == b'_') {
                    self.i += 1;
                }
                let name = std::str::from_utf8(&self.s[st..self.i]).unwrap();
                let k = self.names.iter().position(|n| n == name).ok_or_else(|| format!("unknown variable {name}"))?;
                Ok(SPoly::var(nv, k))
            }
            other => Err(format!("unexpected {:?} at position {}", other.map(|c| c as char), self.i)),
        }
    }
}

use rug::ops::Pow;

/// Parse a polynomial written with + - * / ^ and parentheses in the variables `names`.
pub fn parse(s: &str, names: &[String]) -> Result<SPoly, String> {
    let mut p = Parser { s: s.as_bytes(), i: 0, names };
    let e = p.expr().map_err(|m| format!("polynomial \"{s}\": {m}"))?;
    if p.peek().is_some() {
        return Err(format!("polynomial \"{s}\": trailing text at position {}", p.i));
    }
    Ok(e)
}

/// Polynomial from JSON: a string (expression) or a list of monomials [[e_1, …, e_n], "coef"].
pub fn poly_json(v: &Value, names: &[String]) -> Result<SPoly, String> {
    match v {
        Value::String(s) => parse(s, names),
        Value::Number(_) => Ok(SPoly::constant(names.len(), crate::input::q(v)?)),
        Value::Array(a) => {
            let mut p = SPoly::zero(names.len());
            for m in a {
                let m = m.as_array().ok_or("monomial: [[exponents], coefficient]")?;
                let e: Vec<u32> = m
                    .first()
                    .and_then(|x| x.as_array())
                    .ok_or("monomial exponents")?
                    .iter()
                    .map(|k| small_u32(k).ok_or("exponent: integer in 0..=100000"))
                    .collect::<Result<_, _>>()?;
                if e.len() != names.len() {
                    return Err("monomial: wrong number of exponents".into());
                }
                p.add_term(e, crate::input::q(m.get(1).ok_or("monomial coefficient")?)?);
            }
            Ok(p)
        }
        _ => Err("polynomial: string or list of monomials".into()),
    }
}

// Enforce the same limit for explicit monomials and intermediate products in text expressions.
const MAX_INPUT_EXPONENT: u32 = 100_000;

/// A non-negative integer read from the input (exponents, orders), refused above 100000 instead of truncated.
pub fn small_u32(v: &Value) -> Option<u32> {
    v.as_u64().filter(|&k| k <= u64::from(MAX_INPUT_EXPONENT)).map(|k| k as u32)
}

pub fn names_json(d: &Value, key: &str) -> Result<Vec<String>, String> {
    d[key]
        .as_array()
        .ok_or_else(|| format!("\"{key}\": list of variable names missing"))?
        .iter()
        .map(|v| v.as_str().map(String::from).ok_or_else(|| format!("\"{key}\": names are strings")))
        .collect()
}

pub fn rational_box(v: &Value, n: usize) -> Result<BoxDomain, String> {
    if v.is_null() && n == 0 {
        return Ok(vec![]);
    }
    let a = v.as_array().ok_or("box: list of [lo, hi]")?;
    if a.len() != n {
        return Err(format!("box: {n} intervals expected, {} given", a.len()));
    }
    a.iter()
        .map(|iv| {
            let iv = iv.as_array().ok_or("box: [lo, hi]")?;
            if iv.len() != 2 {
                return Err("box: [lo, hi]".to_string());
            }
            let lo = crate::input::q(&iv[0])?;
            let hi = crate::input::q(&iv[1])?;
            if lo > hi {
                return Err("box: lo > hi".into());
            }
            Ok((lo, hi))
        })
        .collect()
}

pub fn q_str(q: &Rational) -> Value {
    json!(q.to_string())
}

// ---------------------------------------------------------------------------------------------------------------
// Determinant and strict sign on a box
// ---------------------------------------------------------------------------------------------------------------

/// Determinant of a square matrix of sparse polynomials (expansion along rows with memoised minors, division free).
pub fn det(m: &[Vec<SPoly>], nv: usize) -> SPoly {
    let n = m.len();
    assert!(n <= 20 && m.iter().all(|r| r.len() == n));
    let mut memo: BTreeMap<u32, SPoly> = BTreeMap::new();
    fn rec(m: &[Vec<SPoly>], mask: u32, n: usize, nv: usize, memo: &mut BTreeMap<u32, SPoly>) -> SPoly {
        let r = mask.count_ones() as usize;
        if r == n {
            return SPoly::one(nv);
        }
        if let Some(p) = memo.get(&mask) {
            return p.clone();
        }
        let mut s = SPoly::zero(nv);
        let mut sign = true;
        for c in 0..n {
            if mask >> c & 1 == 1 {
                continue;
            }
            if !m[r][c].is_zero() {
                let t = m[r][c].mul(&rec(m, mask | 1 << c, n, nv, memo));
                s = if sign { s.add(&t) } else { s.sub(&t) };
            }
            sign = !sign;
        }
        memo.insert(mask, s.clone());
        s
    }
    rec(m, 0, n, nv, &mut memo)
}

/// Result of a strict-sign test.
#[derive(Clone, Debug)]
pub struct SignReport {
    /// +1 or −1 when proved, 0 otherwise
    pub sign: i32,
    pub outcome: Issue,
    pub cells: usize,
}

impl SignReport {
    pub fn json(&self) -> Value {
        json!({"sign": self.sign, "outcome": issue_str(&self.outcome), "cells": self.cells,
               "witness": match &self.outcome { Issue::False { witness } =>
                   json!(witness.iter().map(|q| q.to_string()).collect::<Vec<_>>()), _ => Value::Null }})
    }
    pub fn proved(&self) -> bool {
        self.outcome == Issue::Proved
    }
}

pub fn issue_str(i: &Issue) -> &'static str {
    match i {
        Issue::Proved => "proved",
        Issue::NotConcluded => "not_concluded",
        Issue::False { .. } => "false",
    }
}

/// Certify that p (a polynomial in the variables `keep`, box `b` on them) has a strict constant sign on b.
/// "false" means: p vanishes or changes sign on b, with an exact witness point where p takes the bad sign or 0.
pub fn strict_sign(p: &SPoly, keep: &[usize], b: &BoxDomain, r: &Rules) -> SignReport {
    if p.is_zero() {
        let w: Vec<Rational> = b.iter().map(|(lo, _)| lo.clone()).collect();
        return SignReport { sign: 0, outcome: Issue::False { witness: w }, cells: 0 };
    }
    // sign at the centre of the box decides which side to prove
    let mut x = vec![Rational::new(); p.nv];
    for (k, &i) in keep.iter().enumerate() {
        x[i] = Rational::from(&b[k].0 + &b[k].1) / 2u32;
    }
    let v = p.eval(&x);
    let mid: Vec<Rational> = keep.iter().map(|&i| x[i].clone()).collect();
    if v.cmp0() == Ordering::Equal {
        return SignReport { sign: 0, outcome: Issue::False { witness: mid }, cells: 0 };
    }
    let s = if v.cmp0() == Ordering::Greater { 1 } else { -1 };
    let q = if s > 0 { p.clone() } else { p.neg() };
    let dense = q.to_dense(keep);
    let (ri, re) = positive_auto(&dense, b, r.depth, r.exact_depth);
    let (outcome, cells) = match re {
        None => (ri.outcome, ri.cells_tested),
        Some(e) => (e.outcome, ri.cells_tested + e.cells_tested),
    };
    SignReport { sign: if outcome == Issue::Proved { s } else { 0 }, outcome, cells }
}

/// Upper bound of |p| on the box (maximum modulus of the Bernstein coefficients: an enclosure).
pub fn abs_bound(p: &SPoly, keep: &[usize], b: &BoxDomain) -> Rational {
    if p.is_zero() {
        return Rational::new();
    }
    let dense = p.to_dense(keep);
    let pr: crate::bernstein::Prepare<Rational> = crate::bernstein::Prepare::new(&dense);
    let c = pr.coefficients(b);
    c.c.iter().map(|x| Rational::from(x.abs_ref())).max().unwrap_or_default()
}

/// Every command of this module answers with this frame.
pub fn verdict_json(ok: bool, statement: &str, parts: Value) -> Value {
    json!({"outcome": if ok { "proved" } else { "not_concluded" }, "statement": statement, "parts": parts})
}
