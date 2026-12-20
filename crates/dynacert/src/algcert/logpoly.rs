//! Log-polynomials P(x, L, λ), L = log x, on ]0, δ] × Π: strict sign, and Chebyshev systems (THEORIE-CERTIFICATS-
//! ALGEBRIQUES §6, statements CA-LS and CA-LT).
//!
//! CA-LS (sign). Let P = x^e Σ_k x^k P_k(L, λ), P_0 ≢ 0 of degree J in L.
//! * End cell ]0, u] (u < 1): with x = u e^{−T}, T ≥ 0, and s = 1/(1 + T) ∈ ]0, 1], put
//!   Q_0(s, ℓ, λ) = s^J P_0(ℓ − (1 − s)/s, λ), polynomial, where ℓ = log u is kept as a variable in a rational
//!   enclosure [ℓ⁻, ℓ⁺]. Then |P_0(L)| = |Q_0| (1 + T)^J. Every other term obeys
//!   |c x^k L^j| ≤ |c| u^k (|log u| + 1)^j C_{(j−J)⁺} (1 + T)^J, C_0 = 1, C_p = p^p (k ≥ 1; max of (1+T)^p e^{−T}).
//!   If σ Q_0 − R > 0 on [0, 1] × [ℓ⁻, ℓ⁺] × Π (Bernstein), R the sum of those bounds (|c| bounded by its Bernstein
//!   coefficients on Π), then σ P > 0 on ]0, u] × Π.
//! * Cells [a, b] ⊂ [u, δ]: P on the box [a, b] × [log⁻ a, log⁺ b] × Π, the cell being bisected in x only, so that
//!   the correlation L = log x is kept (the box always contains the graph of log over the cell).
//! CA-LT (Chebyshev). With the Euler operator θ = x d/dx (θ x = x, θ L = 1, a derivation of Q[x, L, λ]) and
//! x = e^t, the Wronskian in t is W_t = x^{k(k+1)/2} W_x. So W_x(f_0..f_k) has the sign of W_θ = det(θ^j f_i), a
//! log-polynomial: CA-LS certifies it. Families with negative powers of x are multiplied by a common x^m first
//! (W(x^m f) = x^{m(k+1)} W(f), sign unchanged on x > 0).
use super::{abs_bound, det, names_json, poly_json, rational_box, strict_sign, Rules, SPoly};
use crate::poly::BoxDomain;
use rug::float::Round;
use rug::{Float, Rational};
use serde_json::{json, Value};
use std::cmp::Ordering;

/// Rational lower and upper bounds of log q (q > 0), from MPFR with directed rounding.
pub fn log_bounds(q: &Rational, bits: u32) -> (Rational, Rational) {
    let lo = Float::with_val_round(bits, q, Round::Down).0;
    let hi = Float::with_val_round(bits, q, Round::Up).0;
    let (l, _) = Float::with_val_round(bits, lo.ln_ref(), Round::Down);
    let (h, _) = Float::with_val_round(bits, hi.ln_ref(), Round::Up);
    (l.to_rational().unwrap(), h.to_rational().unwrap())
}

/// Result of CA-LS.
pub struct LogSign {
    pub ok: bool,
    pub sign: i32,
    pub report: Value,
}

/// CA-LS: strict sign of P(x, L, λ) on ]0, δ] × Π. Variables of P: 0 = x, 1 = L, 2.. = λ.
pub fn sign(p: &SPoly, delta: &Rational, pbox: &BoxDomain, r: &Rules) -> LogSign {
    let nv = p.nv;
    if p.is_zero() {
        return LogSign { ok: false, sign: 0, report: json!({"outcome": "false", "why": "identically zero"}) };
    }
    let e = p.valuation_in(0);
    let pt = p.div_var_power(0, e);
    let by_x = pt.coeffs_in(0);
    let p0 = by_x.get(&0).cloned().unwrap();
    let jdeg = p0.degree_in(1);
    let one = Rational::from(1);
    // the remainder bound needs u < 1
    let mut u = if *delta < one { delta.clone() } else { Rational::from((1, 2)) };
    let mut tail_attempts = vec![];
    let mut tail: Option<(i32, Rational)> = None;
    // Q0(s, ℓ, λ) = Σ_j c_j(λ) s^{J−j} (ℓ s − 1 + s)^j ; variables: 0 = s, 1 = ℓ, 2.. = λ (same ring layout)
    let s_var = SPoly::var(nv, 0);
    let l_var = SPoly::var(nv, 1);
    let lin = l_var.mul(&s_var).sub(&SPoly::one(nv)).add(&s_var);
    let mut q0 = SPoly::zero(nv);
    for (j, c) in p0.coeffs_in(1) {
        q0 = q0.add(&c.mul(&s_var.pow(jdeg - j)).mul(&lin.pow(j)));
    }
    let keep_all: Vec<usize> = (0..nv).collect();
    for _ in 0..r.max_halvings {
        let (llo, lhi) = log_bounds(&u, r.log_bits);
        let labs = Rational::from(-&llo); // |log u| ≤ −ℓ⁻
                                          // remainder bound
        let mut rb = Rational::new();
        for (k, pk) in &by_x {
            if *k == 0 {
                continue;
            }
            let mut uk = Rational::from(1);
            for _ in 0..*k {
                uk *= &u;
            }
            for (j, c) in pk.coeffs_in(1) {
                let keep_l: Vec<usize> = (2..nv).collect();
                let cb = abs_bound(&c, &keep_l, pbox);
                let mut t = cb * &uk;
                let base = Rational::from(&labs + 1);
                for _ in 0..j {
                    t *= &base;
                }
                if j > jdeg {
                    let pp = j - jdeg;
                    let mut cp = Rational::from(1);
                    for _ in 0..pp {
                        cp *= pp;
                    }
                    t *= cp;
                }
                rb += t;
            }
        }
        let mut b = vec![(Rational::new(), Rational::from(1)), (llo.clone(), lhi.clone())];
        b.extend(pbox.iter().cloned());
        let s0 = strict_sign(&q0, &keep_all, &b, r);
        if s0.proved() {
            let shifted = if s0.sign > 0 {
                q0.sub(&SPoly::constant(nv, rb.clone()))
            } else {
                q0.neg().sub(&SPoly::constant(nv, rb.clone()))
            };
            let s1 = strict_sign(&shifted, &keep_all, &b, r);
            if s1.proved() && s1.sign > 0 {
                tail = Some((s0.sign, u.clone()));
                tail_attempts.push(json!({"u": u.to_string(), "remainder_bound": rb.to_f64(), "ok": true}));
                break;
            }
        }
        tail_attempts.push(json!({"u": u.to_string(), "ok": false}));
        u /= 2u32;
    }
    let (sigma, u) = match tail {
        None => {
            return LogSign {
                ok: false,
                sign: 0,
                report: json!({"outcome": "not_concluded", "x_power": e, "end_cell": tail_attempts}),
            }
        }
        Some(t) => t,
    };
    // cells [u, δ], bisected in x only
    let mut stack: Vec<(Rational, Rational, usize)> = vec![(u.clone(), delta.clone(), 0)];
    let mut cells = 0usize;
    let mut open = vec![];
    while let Some((a, bb, depth)) = stack.pop() {
        if a >= bb {
            continue;
        }
        let (la, _) = log_bounds(&a, r.log_bits);
        let (_, lb) = log_bounds(&bb, r.log_bits);
        let mut bx = vec![(a.clone(), bb.clone()), (la, lb)];
        bx.extend(pbox.iter().cloned());
        let rc = Rules { depth: r.cell_depth, ..Rules::standard() };
        let s = strict_sign(&pt, &keep_all, &bx, &rc);
        cells += s.cells;
        if s.proved() && s.sign == sigma {
            continue;
        }
        if s.proved() {
            // opposite strict sign on a box that contains points of the graph of log: P changes sign
            return LogSign {
                ok: false,
                sign: 0,
                report: json!({"outcome": "false", "why": "opposite strict signs near 0 and on a cell",
                               "cell": [a.to_string(), bb.to_string()], "end_point_u": u.to_string()}),
            };
        }
        if depth >= r.log_depth {
            open.push(json!([a.to_string(), bb.to_string()]));
            continue;
        }
        let mid = Rational::from(&a + &bb) / 2u32;
        stack.push((a, mid.clone(), depth + 1));
        stack.push((mid, bb, depth + 1));
    }
    let ok = open.is_empty();
    LogSign {
        ok,
        sign: if ok { sigma } else { 0 },
        report: json!({"outcome": if ok { "proved" } else { "not_concluded" }, "sign": if ok { sigma } else { 0 },
                       "x_power": e, "end_cell": tail_attempts, "end_point_u": u.to_string(),
                       "cells": cells, "open_cells": open}),
    }
}

/// `logpoly_sign` command.
pub fn sign_json(d: &Value) -> Result<Value, String> {
    let r = Rules::standard();
    let names = names_json(d, "vars")?;
    if names.len() < 2 {
        return Err("logpoly_sign: vars = [x, L, params…] (L stands for log x)".into());
    }
    let p = poly_json(&d["P"], &names)?;
    let delta = crate::input::q(&d["delta"])?;
    if delta.cmp0() != Ordering::Greater {
        return Err("logpoly_sign: delta > 0".into());
    }
    let pbox = rational_box(&d["box"], names.len() - 2)?;
    let s = sign(&p, &delta, &pbox, &r);
    Ok(json!({"outcome": if s.ok { "proved" } else { "not_concluded" },
              "statement": format!("P(x, log x) has the strict sign {} on ]0, {}] for every parameter in the box (CA-LS)", s.sign, delta),
              "report": s.report}))
}

/// `chebyshev_log` command (CA-LT).
pub fn chebyshev_json(d: &Value) -> Result<Value, String> {
    let r = Rules::standard();
    let names = names_json(d, "vars")?;
    if names.len() < 2 {
        return Err("chebyshev_log: vars = [x, L, params…] (L stands for log x)".into());
    }
    let nv = names.len();
    let fs: Vec<SPoly> = d["functions"]
        .as_array()
        .ok_or("chebyshev_log: \"functions\" missing")?
        .iter()
        .map(|v| poly_json(v, &names))
        .collect::<Result<_, _>>()?;
    let n = fs.len();
    if n == 0 || n > r.max_order {
        return Err(format!("chebyshev_log: between 1 and {} functions", r.max_order));
    }
    let delta = crate::input::q(&d["delta"])?;
    if delta.cmp0() != Ordering::Greater {
        return Err("chebyshev_log: delta > 0".into());
    }
    let mut pbox = rational_box(&d["box"], nv - 2)?;
    // CA-LT/R: optional remainders g_i = f_i + ρ_i, |θ^j ρ_i| ≤ η_i x^{b_i} (1 − L)^{c_i} on ]0, δ] (j < n):
    // θ^j ρ_i = t_ij η_i x^{b_i} (1 − L)^{c_i} with t_ij ∈ [−1, 1], new box variables
    let rem: Vec<Option<(Rational, u32, u32)>> = match d["remainders"].as_array() {
        None => vec![None; n],
        Some(a) => {
            if a.len() != n {
                return Err("chebyshev_log: one remainder (or null) per function".into());
            }
            a.iter()
                .map(|v| {
                    if v.is_null() {
                        return Ok(None);
                    }
                    let eta = crate::input::q(&v["eta"])?;
                    if eta.cmp0() == Ordering::Less {
                        return Err("remainder: eta ≥ 0".to_string());
                    }
                    let b = super::small_u32(&v["b"]).ok_or("remainder: \"b\" (integer power of x)")?;
                    let c =
                        super::small_u32(&v["c"]).ok_or("remainder: \"c\" (integer power of 1 − log x; 0 allowed)")?;
                    Ok(Some((eta, b, c)))
                })
                .collect::<Result<_, String>>()?
        }
    };
    let n_rem = rem.iter().filter(|r| r.is_some()).count();
    if n_rem > 0 && delta >= 1 {
        return Err("chebyshev_log: with remainders, delta < 1 (then 1 − log x > 0)".into());
    }
    let nv0 = nv;
    let nv = nv0 + n_rem * n;
    let mut tnames = vec![];
    for (i, r) in rem.iter().enumerate() {
        if r.is_some() {
            for j in 0..n {
                tnames.push(format!("t_{i}_{j}"));
                pbox.push((Rational::from(-1), Rational::from(1)));
            }
        }
    }
    let fs: Vec<SPoly> = fs.iter().map(|f| f.remap(nv, &(0..nv0).collect::<Vec<_>>())).collect();
    let x = SPoly::var(nv, 0);
    let theta = |p: &SPoly| x.mul(&p.deriv(0)).add(&p.deriv(1));
    let one_minus_l = SPoly::one(nv).sub(&SPoly::var(nv, 1));
    let mut tv = nv0;
    let mut table: Vec<Vec<SPoly>> = vec![];
    for (f, r) in fs.iter().zip(&rem) {
        let mut row = vec![f.clone()];
        for _ in 1..n {
            let t = theta(row.last().unwrap());
            row.push(t);
        }
        if let Some((eta, b, c)) = r {
            let w = SPoly::constant(nv, eta.clone()).mul(&x.pow(*b)).mul(&one_minus_l.pow(*c));
            for (j, e) in row.iter_mut().enumerate() {
                *e = e.add(&SPoly::var(nv, tv + j).mul(&w));
            }
            tv += n;
        }
        table.push(row);
    }
    let mut ok = true;
    let mut parts = vec![];
    for k in 0..n {
        let m: Vec<Vec<SPoly>> = (0..=k).map(|i| table[i][..=k].to_vec()).collect();
        let w = det(&m, nv);
        if w.is_zero() {
            ok = false;
            parts.push(json!({"k": k, "outcome": "false", "why": "Wronskian identically zero"}));
            continue;
        }
        let s = sign(&w, &delta, &pbox, &r);
        ok &= s.ok;
        parts.push(json!({"k": k, "terms": w.t.len(), "sign_of_W_k": s.sign, "report": s.report}));
    }
    let (what, tag, note) = if n_rem > 0 {
        (
            "g_i = f_i + ρ_i, for every remainder ρ_i of class C^{n−1} obeying the bounds",
            "CA-LT/R",
            "with remainders a nested \"false\" only means that the bound is too coarse, never that g changes sign",
        )
    } else {
        ("f_0..f_k (functions of x and log x)", "CA-LT", "")
    };
    Ok(json!({"outcome": if ok { "proved" } else { "not_concluded" },
              "statement": format!("ECT system on ]0, {delta}] for every parameter in the box: every non-zero \
                 combination of the first k + 1 functions {what} has at most k zeros there, with multiplicity ({tag})"),
              "remainder_variables": tnames, "note": note,
              "rules": {"depth": r.depth, "exact_depth": r.exact_depth, "log_bits": r.log_bits}, "parts": parts}))
}
