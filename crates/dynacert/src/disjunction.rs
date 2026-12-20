//! Disjunctive Bernstein judge (THEORIE-ASSEMBLAGE §3, rule R8 and the gluing facts).
//!
//! Claim checked: on a box B, at every point, at least one of the polynomials p_1, …, p_m is > 0.
//! A cell is closed as soon as the minimum Bernstein coefficient of one alternative on that cell is > 0
//! (exact rationals). Otherwise the widest side is halved, up to `depth` levels. The judge never tunes a
//! parameter by hand: the only input besides the claim is the depth limit.
use crate::bernstein::Prepare;
use crate::input::q;
use crate::poly::{BoxDomain, Poly};
use rug::Rational;
use serde_json::{json, Value};
use std::sync::atomic::{AtomicUsize, Ordering};

/// Outcome of one task.
#[derive(Debug)]
pub struct Report {
    pub proved: bool,
    /// Number of cells visited.
    pub cells: usize,
    /// Cells left open at the maximal depth (empty when proved).
    pub open: Vec<BoxDomain>,
    /// How many cells each alternative closed.
    pub closed_by: Vec<usize>,
}

fn min_bernstein(p: &Prepare<Rational>, b: &BoxDomain) -> Rational {
    let c: Poly<Rational> = p.coefficients(b);
    c.c.iter().min().cloned().expect("empty polynomial")
}

fn split_widest(b: &BoxDomain) -> (BoxDomain, BoxDomain) {
    let mut k = 0;
    let mut w = Rational::from(-1);
    for (i, (lo, hi)) in b.iter().enumerate() {
        let d = Rational::from(hi - lo);
        if d > w {
            w = d;
            k = i;
        }
    }
    let m = Rational::from(&b[k].0 + &b[k].1) / 2u32;
    let mut left = b.clone();
    let mut right = b.clone();
    left[k].1 = m.clone();
    right[k].0 = m;
    (left, right)
}

fn recurse(
    alts: &[Prepare<Rational>],
    b: BoxDomain,
    depth: usize,
    cells: &AtomicUsize,
    closed: &[AtomicUsize],
) -> Vec<BoxDomain> {
    cells.fetch_add(1, Ordering::Relaxed);
    for (i, a) in alts.iter().enumerate() {
        if min_bernstein(a, &b) > 0 {
            closed[i].fetch_add(1, Ordering::Relaxed);
            return vec![];
        }
    }
    if depth == 0 {
        return vec![b];
    }
    let (l, r) = split_widest(&b);
    let (mut ol, or) =
        rayon::join(|| recurse(alts, l, depth - 1, cells, closed), || recurse(alts, r, depth - 1, cells, closed));
    ol.extend(or);
    ol
}

/// Judges one task: is at least one alternative > 0 at every point of `b`?
pub fn judge(alts: &[Poly<Rational>], b: &BoxDomain, depth: usize) -> Report {
    let prepared: Vec<Prepare<Rational>> = alts.iter().map(Prepare::new).collect();
    let cells = AtomicUsize::new(0);
    let closed: Vec<AtomicUsize> = (0..alts.len()).map(|_| AtomicUsize::new(0)).collect();
    let open = recurse(&prepared, b.clone(), depth, &cells, &closed);
    Report {
        proved: open.is_empty(),
        cells: cells.load(Ordering::Relaxed),
        open,
        closed_by: closed.iter().map(|a| a.load(Ordering::Relaxed)).collect(),
    }
}

/// Reads `new` and, if absent, the pre-0.1.0 key `old` (see GLOSSARY.md).
fn key<'a>(v: &'a Value, new: &str, old: &str) -> &'a Value {
    if v.get(new).is_some() {
        &v[new]
    } else {
        &v[old]
    }
}

fn usizes(v: &Value, what: &str) -> Result<Vec<usize>, String> {
    v.as_array()
        .ok_or_else(|| format!("{what}: list expected"))?
        .iter()
        .map(|x| x.as_u64().map(|u| u as usize).ok_or_else(|| format!("{what}: integer expected")))
        .collect()
}

/// Polynomial from JSON: {"deg": [d_1, …], "monomials": [[[e_1, …], "p/q"], …]} ("monomes" accepted).
pub fn poly_from_json(v: &Value) -> Result<Poly<Rational>, String> {
    let deg = usizes(&v["deg"], "deg")?;
    let mut mon = vec![];
    for m in key(v, "monomials", "monomes").as_array().ok_or("monomials: list expected")? {
        mon.push((usizes(&m[0], "exponents")?, q(&m[1])?));
    }
    Ok(Poly::from_monomials(deg, &mon))
}

/// JSON entry: {"tasks": [{"name": …, "box": [["lo","hi"], …], "alternatives": [poly, …]}], "depth": 40}.
/// Pre-0.1.0 keys ("taches", "nom", "boite", "prof") are accepted on input.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let depth = key(d, "depth", "prof").as_u64().unwrap_or(40) as usize;
    let mut out = vec![];
    let mut all = true;
    for t in key(d, "tasks", "taches").as_array().ok_or("tasks: list expected")? {
        let name = key(t, "name", "nom");
        let b: BoxDomain = key(t, "box", "boite")
            .as_array()
            .ok_or("box: list expected")?
            .iter()
            .map(|c| Ok((q(&c[0])?, q(&c[1])?)))
            .collect::<Result<_, String>>()?;
        let alts: Vec<Poly<Rational>> = t["alternatives"]
            .as_array()
            .ok_or("alternatives: list expected")?
            .iter()
            .map(poly_from_json)
            .collect::<Result<_, _>>()?;
        for a in &alts {
            if a.nvars() != b.len() {
                return Err(format!("task {name}: alternative with {} variables, box with {}", a.nvars(), b.len()));
            }
        }
        let t0 = std::time::Instant::now();
        let r = judge(&alts, &b, depth);
        all &= r.proved;
        out.push(json!({
            "name": name,
            "issue": if r.proved { "proved" } else { "not concluded" },
            "cells": r.cells,
            "closed_by": r.closed_by,
            "open": r.open.len(),
            "first_open": r.open.first().map(|c| c.iter().map(|(a, b)| vec![a.to_f64(), b.to_f64()]).collect::<Vec<_>>()),
            "seconds": t0.elapsed().as_secs_f64()
        }));
    }
    Ok(json!({"issue": if all { "proved" } else { "not concluded" }, "tasks": out}))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn r(s: &str) -> Rational {
        s.parse().unwrap()
    }
    #[test]
    fn disjunction_of_two_half_lines() {
        // On [-1, 1]: x + 1/4 > 0 or 1/4 − x > 0 holds everywhere.
        let a = Poly::from_monomials(vec![1], &[(vec![0], r("1/4")), (vec![1], r("1"))]);
        let b = Poly::from_monomials(vec![1], &[(vec![0], r("1/4")), (vec![1], r("-1"))]);
        let rep = judge(&[a.clone(), b], &vec![(r("-1"), r("1"))], 20);
        assert!(rep.proved);
        // x + 1/4 alone fails near −1.
        let rep = judge(&[a], &vec![(r("-1"), r("1"))], 8);
        assert!(!rep.proved);
        assert!(!rep.open.is_empty());
    }
    #[test]
    fn json_accepts_old_keys() {
        let d: Value = serde_json::from_str(
            r#"{"prof": 10, "taches": [{"nom": "t", "boite": [["-1","1"]],
                "alternatives": [{"deg": [0], "monomes": [[[0], "1"]]}]}]}"#,
        )
        .unwrap();
        let out = call_json(&d).unwrap();
        assert_eq!(out["issue"], "proved");
    }
}
