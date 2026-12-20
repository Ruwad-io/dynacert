//! Theorem MH-F on cells (mesure-hyperbolicite-g/THEORIE-MH.md §I.4 bis, Prop. MH-F2): area expansion of planes for a
//! polynomial flow in R³, read as the direction of the normal under the adjoint flow, in the affine chart n = (1, s, t).
//!
//! Variables (x, y, z, s, t). With A = DX(x) and w = Aᵀ(1, s, t):
//!   ψ'(x, s, t) = tr A − w_0  (area rate, up to the coboundary of log |(1, s, t)|, which leaves c* unchanged),
//!   ṡ = −w_1 + s w_0,  ṫ = −w_2 + t w_0  (projective adjoint flow in the chart: polynomial, Riccati form).
//! Certificate: φ = Σ a_k m_k, m_k = (x/E)^α s^β t^γ, with F = ψ' + Σ a_k X̂m_k > c on every cell.
//! The LP (dynacert::lp) only proposes a: one row per Bernstein coefficient per cell (Bernstein is linear in the
//! polynomial, so "all coefficients > c" is linear in a). The judge then proves F − c > 0 on each cell with
//! `verdict::positive_auto`, for a rounded to dyadic rationals. Cells and their (s, t) ranges come from the caller.
//! What this does NOT check: forward invariance of the union of cells and of the cone (needed to read the result
//! as area expansion along true orbits); that is a separate test.
use crate::algebra::{self as al, P};
use crate::arith::Iv;
use crate::bernstein::Prepare;
use crate::lp::{self, Engine, Form, LpProblem, Status};
use crate::poly::BoxDomain;
use crate::verdict::{positive_auto, Issue};
use rayon::prelude::*;
use rug::Rational;
use serde_json::{json, Value};

const NV: usize = 5;

/// Fixed internal settings (REGLES-CODE §2); the report returns them.
#[derive(Clone, Debug)]
pub struct Rules {
    /// dyadic rounding of the LP coefficients before the exact judge: a_k ∈ 2^-bits Z
    pub rounding_bits: u32,
    /// interval subdivision depth of the judge, then exact depth on unresolved cells
    pub depth: usize,
    pub exact_depth: usize,
}

impl Rules {
    pub fn standard() -> Self {
        Rules { rounding_bits: 30, depth: 6, exact_depth: 2 }
    }
}

/// Polynomial field in (x, y, z): one list of (exponents, coefficient) per component.
pub type Field3 = Vec<Vec<(Vec<usize>, Rational)>>;

fn embed3(mon: &[(Vec<usize>, Rational)]) -> P {
    let mut r = al::constant(NV, Rational::new());
    for (e, c) in mon {
        let mut m = al::constant(NV, c.clone());
        for (i, &k) in e.iter().enumerate() {
            for _ in 0..k {
                m = al::product_(&m, &al::variable(NV, i));
            }
        }
        r = al::sum_(&r, &m);
    }
    al::compact(&r)
}

/// Exponents (α, β, γ) with |α| ≤ dx and β + γ ≤ dn.
pub fn base(dx: usize, dn: usize) -> Vec<[usize; 5]> {
    let mut v = vec![];
    for a0 in 0..=dx {
        for a1 in 0..=dx - a0 {
            for a2 in 0..=dx - a0 - a1 {
                for b in 0..=dn {
                    for g in 0..=dn - b {
                        v.push([a0, a1, a2, b, g]);
                    }
                }
            }
        }
    }
    v
}

/// ψ' and the polynomials g_k = X̂ m_k, exact.
pub fn polynomials(field: &Field3, b: &[[usize; 5]], scale: &Rational) -> (P, Vec<P>) {
    let x: Vec<P> = field.iter().map(|c| embed3(c)).collect();
    let a: Vec<Vec<P>> = (0..3).map(|i| (0..3).map(|j| al::derivative(&x[i], j)).collect()).collect();
    let n = [al::constant(NV, Rational::from(1)), al::variable(NV, 3), al::variable(NV, 4)];
    let w: Vec<P> = (0..3)
        .map(|j| {
            (0..3).fold(al::constant(NV, Rational::new()), |acc, i| al::sum_(&acc, &al::product_(&a[i][j], &n[i])))
        })
        .collect();
    let tr = al::sum_(&al::sum_(&a[0][0], &a[1][1]), &a[2][2]);
    let psi = al::compact(&al::difference(&tr, &w[0]));
    let sd = al::difference(&al::product_(&n[1], &w[0]), &w[1]);
    let td = al::difference(&al::product_(&n[2], &w[0]), &w[2]);
    let lives = [x[0].clone(), x[1].clone(), x[2].clone(), sd, td];
    let inv = Rational::from(1) / scale;
    let gs = b
        .par_iter()
        .map(|e| {
            let mut m = al::constant(NV, Rational::from(1));
            for (i, &k) in e.iter().enumerate() {
                let v = if i < 3 { al::scale(&al::variable(NV, i), &inv) } else { al::variable(NV, i) };
                for _ in 0..k {
                    m = al::product_(&m, &v);
                }
            }
            let g = (0..NV).fold(al::constant(NV, Rational::new()), |acc, i| {
                al::sum_(&acc, &al::product_(&al::derivative(&m, i), &lives[i]))
            });
            al::compact(&g)
        })
        .collect();
    (psi, gs)
}

fn common_degree(ps: &[&P]) -> Vec<usize> {
    (0..NV).map(|i| ps.iter().map(|p| p.deg[i]).max().unwrap_or(0)).collect()
}

/// LP rows: one per Bernstein coefficient per cell (interval midpoints; the LP only proposes).
pub fn build_lp(psi: &P, gs: &[P], cells: &[BoxDomain], c: f64) -> LpProblem {
    let mut all_: Vec<&P> = gs.iter().collect();
    all_.push(psi);
    let deg = common_degree(&all_);
    let pp: Prepare<Iv> = Prepare::new(&al::embed(psi, &deg));
    let pg: Vec<Prepare<Iv>> = gs.iter().map(|g| Prepare::new(&al::embed(g, &deg))).collect();
    let mid = |v: &Iv| 0.5 * (v.lo + v.hi);
    let blocks: Vec<(Vec<f64>, Vec<Vec<f64>>)> = cells
        .par_iter()
        .map(|b| {
            let cp: Vec<f64> = pp.coefficients(b).c.iter().map(mid).collect();
            let cg: Vec<Vec<f64>> = pg.iter().map(|p| p.coefficients(b).c.iter().map(mid).collect()).collect();
            (cp, cg)
        })
        .collect();
    let (mut l, mut psiv) = (vec![], vec![]);
    for (cp, cg) in blocks {
        let base = psiv.len();
        psiv.extend(cp);
        for (k, col) in cg.iter().enumerate() {
            for (j, &v) in col.iter().enumerate() {
                if v != 0.0 {
                    l.push((base + j, k, v));
                }
            }
        }
    }
    LpProblem { n_rows: psiv.len(), n_base: gs.len(), l, psi: psiv, c, form: Form::Margin }
}

/// Exact judge: F − c > 0 on each cell, F = ψ' + Σ a_k g_k with rational a.
pub fn judge_(psi: &P, gs: &[P], a: &[Rational], c: &Rational, cells: &[BoxDomain], r: &Rules) -> Vec<Issue> {
    let mut f = al::difference(psi, &al::constant(NV, c.clone()));
    for (g, ak) in gs.iter().zip(a) {
        f = al::sum_(&f, &al::scale(g, ak));
    }
    let f = al::compact(&f);
    cells
        .iter()
        .map(|b| {
            let (ri, rx) = positive_auto(&f, b, r.depth, r.exact_depth);
            match rx {
                Some(x) => x.outcome,
                None => ri.outcome,
            }
        })
        .collect()
}

fn rational(v: &Value) -> Result<Rational, String> {
    match v {
        Value::String(s) => s.parse::<Rational>().map_err(|_| format!("unreadable rational: {s}")),
        Value::Number(n) => n.as_f64().and_then(Rational::from_f64).ok_or_else(|| format!("unreadable number: {n}")),
        _ => Err("number or rational string expected".into()),
    }
}

/// JSON entry: {"field": [[[[i,j,k], "q"], …] ×3], "cells": [[[lo, hi] ×5], …], "dx", "dn", "scale", "c"}.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let r = Rules::standard();
    let field: Field3 = d["field"]
        .as_array()
        .ok_or("field missing")?
        .iter()
        .map(|comp| {
            comp.as_array()
                .ok_or("component expected")?
                .iter()
                .map(|t| {
                    let e = t[0].as_array().ok_or("exponents expected")?;
                    let e: Vec<usize> =
                        e.iter().map(|x| x.as_u64().map(|y| y as usize).ok_or("exponent")).collect::<Result<_, _>>()?;
                    if e.len() != 3 {
                        return Err("three exponents expected".to_string());
                    }
                    Ok((e, rational(&t[1])?))
                })
                .collect::<Result<Vec<_>, String>>()
        })
        .collect::<Result<_, _>>()?;
    if field.len() != 3 {
        return Err("three components expected".into());
    }
    let cells: Vec<BoxDomain> = d["cells"]
        .as_array()
        .ok_or("cellules missing")?
        .iter()
        .map(|b| {
            let b = b.as_array().ok_or("box expected")?;
            if b.len() != NV {
                return Err("box of dimension 5 expected".to_string());
            }
            b.iter()
                .map(|iv| {
                    let lo = rational(&iv[0])?;
                    let hi = rational(&iv[1])?;
                    if lo >= hi {
                        return Err("empty interval".to_string());
                    }
                    Ok((lo, hi))
                })
                .collect()
        })
        .collect::<Result<_, _>>()?;
    let u = |k: &str| d[k].as_u64().map(|x| x as usize).ok_or(format!("{k} missing"));
    let b = base(u("dx")?, u("dn")?);
    let scale = rational(&d["scale"])?;
    let c = rational(&d["c"])?;
    let (psi, gs) = polynomials(&field, &b, &scale);
    let pb = build_lp(&psi, &gs, &cells, c.to_f64());
    let s = lp::solve_lp(&pb, Engine::Defect);
    let mut output = json!({"lp": {"status": format!("{:?}", s.status), "margin": s.margin, "rows": pb.n_rows,
                                   "base": pb.n_base, "defect": s.defect, "bound_used": s.bound_used,
                                   "engine": s.engine, "seconds": s.seconds},
                           "rules": {"rounding_bits": r.rounding_bits, "depth": r.depth, "exact_depth": r.exact_depth}});
    if s.status != Status::Optimal || !(s.margin > 0.0) {
        output["verdict"] = json!("no certificate proposed (LP margin ≤ 0)");
        return Ok(output);
    }
    let scale_bits = Rational::from(1u64 << r.rounding_bits);
    let a: Vec<Rational> = s
        .primal
        .iter()
        .map(|&v| Rational::from_f64((v * (1u64 << r.rounding_bits) as f64).round()).unwrap() / &scale_bits)
        .collect();
    let outcomes = judge_(&psi, &gs, &a, &c, &cells, &r);
    let proved = outcomes.iter().filter(|i| **i == Issue::Proved).count();
    let false_ = outcomes.iter().filter(|i| matches!(i, Issue::False { .. })).count();
    output["cells"] = json!({"total": cells.len(), "proved_count": proved, "false_count": false_,
                                "not_concluded_count": cells.len() - proved - false_,
                                "unproved_indices": outcomes.iter().enumerate().filter(|(_, i)| **i != Issue::Proved).map(|(k, _)| k).collect::<Vec<_>>()});
    output["coefficients"] = json!(a.iter().map(|q| q.to_string()).collect::<Vec<_>>());
    output["verdict"] =
        json!(if proved == cells.len() { "F > c proved on every cell" } else { "not proved on every cell" });
    Ok(output)
}
