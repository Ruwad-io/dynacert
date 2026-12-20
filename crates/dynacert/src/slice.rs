//! Tube slice of the G theory (THEORIE-G §1 and contract §8, tests 1 to 4 and 6).
//!
//! Φ(t, z) = γ(t) + E(t) diag(a(t)) z, box P = [0, 1] × [−1, 1]^m, m = n − 1. Variables: (t, z_1, …, z_m).
//! z_1 is the unstable direction, z_2…z_m the entering directions. Conditions (strict, closed faces):
//! - (D) det DΦ > 0 on P;                         - (T) Δ_0 > 0 on P;
//! - (U) ±Δ_1 > 0 on {z_1 = ±1};                   - (S) ∓Δ_j > 0 on {z_j = ±1}, 2 ≤ j ≤ m;
//! - (test 6, optional) Δ_0 − c · det DΦ > 0 on P, c rational > 0 (lower bound of W_t).
//! Δ_0 = det[V∘Φ | ∂_{z_1}Φ | … | ∂_{z_m}Φ]; Δ_j = det DΦ with column ∂_{z_j}Φ replaced by V∘Φ.
//! The verifier recomputes these polynomials itself from (V, γ, E, a), in exact rationals.
use crate::algebra::{self as al, P};
use crate::poly::{BoxDomain, Poly};
use crate::verdict::{positive_auto, Issue};
use rug::Rational;
use std::collections::HashMap;

/// Polynomial in one variable t, increasing coefficients.
pub type PolyT = Vec<Rational>;

pub struct Slice {
    pub n: usize,
    /// field V: for each component, list of (exponents on x_1..x_n, coefficient)
    pub field: Vec<Vec<(Vec<usize>, Rational)>>,
    pub gamma: Vec<PolyT>,
    /// E: n × m
    pub e: Vec<Vec<PolyT>>,
    pub a: Vec<PolyT>,
    /// lower bound c of test 6 (optional)
    pub c_min: Option<Rational>,
}

pub struct Polynomials {
    pub det_dphi: P,
    pub delta: Vec<P>,
}

fn in_t(nv: usize, p: &PolyT) -> P {
    let mut r = P::zeros({
        let mut d = vec![0; nv];
        d[0] = p.len().saturating_sub(1);
        d
    });
    if p.is_empty() {
        return al::constant(nv, Rational::new());
    }
    let step = r.step(0);
    for (k, c) in p.iter().enumerate() {
        r.c[k * step] = c.clone();
    }
    r
}

impl Slice {
    pub fn m(&self) -> usize {
        self.n - 1
    }

    /// Build det DΦ and Δ_0 … Δ_m exactly.
    pub fn polynomials(&self) -> Polynomials {
        let (n, m) = (self.n, self.m());
        assert!(self.gamma.len() == n && self.e.len() == n && self.e.iter().all(|r| r.len() == m) && self.a.len() == m);
        let nv = n;
        // columns c_j(t) = E_{:,j}(t) a_j(t)
        let col: Vec<Vec<P>> = (0..m)
            .map(|j| (0..n).map(|i| al::product_(&in_t(nv, &self.e[i][j]), &in_t(nv, &self.a[j]))).collect())
            .collect();
        let phi: Vec<P> = (0..n)
            .map(|i| {
                let mut s = in_t(nv, &self.gamma[i]);
                for j in 0..m {
                    s = al::sum_(&s, &al::product_(&col[j][i], &al::variable(nv, 1 + j)));
                }
                s
            })
            .collect();
        let mut cache = HashMap::new();
        let v: Vec<P> = self.field.iter().map(|comp| al::compound(comp, &phi, &mut cache)).collect();
        // DΦ by columns: ∂_tΦ, then ∂_{z_j}Φ = c_j
        let mut cols: Vec<Vec<P>> = vec![(0..n).map(|i| al::derivative(&phi[i], 0)).collect()];
        for j in 0..m {
            cols.push(col[j].clone());
        }
        let det_col = |cs: &Vec<Vec<P>>| -> P {
            let rows: Vec<Vec<P>> = (0..n).map(|i| cs.iter().map(|c| c[i].clone()).collect()).collect();
            al::determinant(&rows)
        };
        let det_dphi = det_col(&cols);
        let delta = (0..=m)
            .map(|j| {
                let mut cs = cols.clone();
                cs[j] = v.clone();
                det_col(&cs)
            })
            .collect();
        Polynomials { det_dphi, delta }
    }
}

#[derive(Debug)]
pub struct Outcome {
    pub name: String,
    pub outcome: Issue,
    pub interval_cells: usize,
    pub exact_cells: usize,
}

fn box_p(nv: usize) -> BoxDomain {
    let mut b = vec![(Rational::new(), Rational::from(1))];
    for _ in 1..nv {
        b.push((Rational::from(-1), Rational::from(1)));
    }
    b
}

fn test(name: String, p: &P, b: &BoxDomain, depth: usize, exact_depth: usize) -> Outcome {
    let p = al::compact(p);
    let (ri, re) = positive_auto(&p, b, depth, exact_depth);
    let (outcome, ce) = match re {
        None => (ri.outcome, 0),
        Some(r) => (r.outcome, r.cells_tested),
    };
    Outcome { name, outcome, interval_cells: ri.cells_tested, exact_cells: ce }
}

/// Tests 1 to 4 (and 6 if c_min is given). `depth`: interval subdivision depth; `exact_depth`: extra
/// exact levels for the cells left open.
pub fn verify(tr: &Slice, depth: usize, exact_depth: usize) -> Vec<Outcome> {
    let pol = tr.polynomials();
    let nv = tr.n;
    let b = box_p(nv);
    let mut out = vec![
        test("D".into(), &pol.det_dphi, &b, depth, exact_depth),
        test("T".into(), &pol.delta[0], &b, depth, exact_depth),
    ];
    let face = |j: usize, s: i64| -> (P, BoxDomain) {
        let q = Rational::from(s);
        let mut bf = b.clone();
        bf.remove(j);
        (al::fixed(&pol.delta[j], j, &q), bf)
    };
    for j in 1..nv {
        for s in [1i64, -1] {
            let (p, bf) = face(j, s);
            // (U) j = 1: s·Δ_1 > 0; (S) j ≥ 2: −s·Δ_j > 0
            let sign = if j == 1 { s } else { -s };
            let p = al::scale(&p, &Rational::from(sign));
            let name = format!("{}{}{}", if j == 1 { "U" } else { "S" }, j, if s > 0 { "+" } else { "-" });
            out.push(test(name, &p, &bf, depth, exact_depth));
        }
    }
    if let Some(c) = &tr.c_min {
        let p = al::difference(&pol.delta[0], &al::scale(&pol.det_dphi, c));
        out.push(test("W_t>=c".into(), &p, &b, depth, exact_depth));
    }
    out
}

/// True if every test is proved.
pub fn all_proved(r: &[Outcome]) -> bool {
    r.iter().all(|x| x.outcome == Issue::Proved)
}

/// For tests: exact evaluation of a slice polynomial at a point (t, z).
pub fn eval(p: &P, x: &[Rational]) -> Rational {
    Poly::eval(p, x)
}
