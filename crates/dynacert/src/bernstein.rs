//! Tensor Bernstein coefficients of a polynomial on a box.
//!
//! Property used (convex hull): on the box, min p ≥ min of the Bernstein coefficients; the vertex coefficients
//! (k_i ∈ {0, d_i}) are exactly the values of p at the vertices.
use crate::arith::Num;
use crate::poly::{bernstein_matrix, substitute_affine, BoxDomain, Poly};
use rug::Rational;
use std::collections::BTreeMap;

/// Polynomial ready to be tested on boxes: coefficients and Bernstein matrices converted once into `N`.
pub struct Prepare<N> {
    pub p: Poly<N>,
    mats: BTreeMap<usize, Vec<Vec<N>>>,
}

impl<N: Num> Prepare<N> {
    pub fn new(p: &Poly<Rational>) -> Self {
        let pn = Poly { deg: p.deg.clone(), c: p.c.iter().map(N::from_q).collect() };
        let mut mats = BTreeMap::new();
        for &d in &p.deg {
            mats.entry(d)
                .or_insert_with(|| bernstein_matrix(d).iter().map(|r| r.iter().map(N::from_q).collect()).collect());
        }
        Prepare { p: pn, mats }
    }

    /// Bernstein coefficients of p on box b (same storage as `Poly`).
    pub fn coefficients(&self, b: &BoxDomain) -> Poly<N> {
        assert_eq!(b.len(), self.p.nvars(), "box dimension");
        self.prefix_coefficients(b)
    }

    /// Convert just the first axes. Trailing symbolic parameters stay in
    /// the power basis, including on an unbounded parameter orthant.
    pub(crate) fn prefix_coefficients(&self, b: &[(Rational, Rational)]) -> Poly<N> {
        assert!(b.len() <= self.p.nvars(), "too many box axes");
        let mut q = self.p.clone();
        for (axis, (lo, hi)) in b.iter().enumerate() {
            let lo_n = N::from_q(lo);
            let w_n = N::from_q(&Rational::from(hi - lo));
            q.per_axis(axis, &|a| substitute_affine(a, &lo_n, &w_n));
            let m = &self.mats[&q.deg[axis]];
            q.per_axis(axis, &|a| {
                (0..a.len())
                    .map(|k| {
                        let mut s = N::zero();
                        for j in 0..=k {
                            s = s.add(&m[k][j].mul(&a[j]));
                        }
                        s
                    })
                    .collect()
            });
        }
        q
    }
}

/// Indices (in `Poly::c`) of the vertex coefficients, with the matching vertex (0 = lo, 1 = hi per axis).
pub fn vertices(deg: &[usize]) -> Vec<(usize, Vec<bool>)> {
    let m = deg.len();
    (0..(1usize << m))
        .map(|mask| {
            let choice: Vec<bool> = (0..m).map(|i| mask >> (m - 1 - i) & 1 == 1).collect();
            let mut idx = 0;
            for i in 0..m {
                idx = idx * (deg[i] + 1) + if choice[i] { deg[i] } else { 0 };
            }
            (idx, choice)
        })
        .collect()
}

/// Exact minimum of the subdivided Bernstein bound of p on the 2D box b (theorem box, stage 0).
/// Rule: split into 4 while prof > 0 and the min of the coefficients is below the min of the corners
/// (otherwise the bound is already attained at a corner). The returned value is ≤ min p on b.
pub fn subdivided_min(p: &Prepare<Rational>, b: &BoxDomain, depth: u32, corners: &[usize]) -> Rational {
    let c = p.coefficients(b);
    let mn = c.c.iter().min().unwrap().clone();
    let mc = corners.iter().map(|&i| &c.c[i]).min().unwrap().clone();
    if depth == 0 || mn >= mc || b.len() != 2 {
        return mn;
    }
    let (x0, x1) = (&b[0].0, &b[0].1);
    let (y0, y1) = (&b[1].0, &b[1].1);
    let mx = Rational::from(x0 + x1) / 2u32;
    let my = Rational::from(y0 + y1) / 2u32;
    let children = [
        vec![(x0.clone(), mx.clone()), (y0.clone(), my.clone())],
        vec![(mx.clone(), x1.clone()), (y0.clone(), my.clone())],
        vec![(x0.clone(), mx.clone()), (my.clone(), y1.clone())],
        vec![(mx.clone(), x1.clone()), (my.clone(), y1.clone())],
    ];
    children.iter().map(|e| subdivided_min(p, e, depth - 1, corners)).min().unwrap()
}

/// JSON input: {"polys": [{"deg": [D, D], "monomials": [[[i, j], "p/q"], …]}, …],
/// "cells": [[["a", "b"], ["c", "d"]], …], "depth": 3, "pairs": [[i_poly, i_cellule], …] (optional)}.
/// Without "pairs": all pairs. Output: {"min": "p/q"} or {"min": null} if there is no pair.
pub fn min_json(v: &serde_json::Value) -> Result<serde_json::Value, String> {
    use rayon::prelude::*;
    let q = |s: &serde_json::Value| -> Result<Rational, String> {
        let s = s.as_str().ok_or("rational expected as a string")?;
        Rational::parse(s).map(Rational::from).map_err(|e| format!("unreadable rational {s}: {e}"))
    };
    let depth = v["depth"].as_u64().unwrap_or(3) as u32;
    let mut polys = Vec::new();
    for p in v["polys"].as_array().ok_or("polys missing")? {
        let deg: Vec<usize> =
            p["deg"].as_array().ok_or("deg missing")?.iter().map(|d| d.as_u64().unwrap_or(0) as usize).collect();
        let mut mon = Vec::new();
        for m in p["monomials"].as_array().ok_or("monomials missing")? {
            let e: Vec<usize> =
                m[0].as_array().ok_or("exponents")?.iter().map(|k| k.as_u64().unwrap_or(0) as usize).collect();
            if e.len() != deg.len() || e.iter().zip(&deg).any(|(k, d)| k > d) {
                return Err("exponent outside the declared degree".into());
            }
            mon.push((e, q(&m[1])?));
        }
        polys.push(Prepare::<Rational>::new(&Poly::from_monomials(deg, &mon)));
    }
    let mut cells: Vec<BoxDomain> = Vec::new();
    for c in v["cells"].as_array().ok_or("cells missing")? {
        let mut b = Vec::new();
        for iv in c.as_array().ok_or("cell")? {
            b.push((q(&iv[0])?, q(&iv[1])?));
        }
        cells.push(b);
    }
    let pairs: Vec<(usize, usize)> = match v["pairs"].as_array() {
        Some(a) => {
            a.iter().map(|x| (x[0].as_u64().unwrap_or(0) as usize, x[1].as_u64().unwrap_or(0) as usize)).collect()
        }
        None => (0..polys.len()).flat_map(|i| (0..cells.len()).map(move |j| (i, j))).collect(),
    };
    for &(i, j) in &pairs {
        if i >= polys.len() || j >= cells.len() || cells[j].len() != polys[i].p.nvars() {
            return Err("pair out of range or wrong dimension".into());
        }
    }
    let m = pairs
        .par_iter()
        .map(|&(i, j)| {
            let corners: Vec<usize> = vertices(&polys[i].p.deg).into_iter().map(|(k, _)| k).collect();
            subdivided_min(&polys[i], &cells[j], depth, &corners)
        })
        .min();
    Ok(serde_json::json!({ "min": m.map(|r| r.to_string()) }))
}

/// Exact lower bound of p on a box of any dimension: min of the Bernstein coefficients, the box being
/// split (rule `verdict::split`) while `depth` > 0 and this min is below the min of the vertices (otherwise it is
/// attained). Generalises `subdivided_min` (2D); added on 2026-12-20 for dynacert::scale (relative certificates).
pub fn lower_bound_inf(p: &Prepare<Rational>, b: &BoxDomain, depth: usize) -> Rational {
    let c = p.coefficients(b);
    let mn = c.c.iter().min().unwrap().clone();
    let mc = vertices(&c.deg).into_iter().map(|(i, _)| c.c[i].clone()).min().unwrap();
    if depth == 0 || mn >= mc {
        return mn;
    }
    let (g, d) = crate::verdict::split(b, &p.p.deg);
    let (a, z) = rayon::join(|| lower_bound_inf(p, &g, depth - 1), || lower_bound_inf(p, &d, depth - 1));
    if a < z {
        a
    } else {
        z
    }
}
