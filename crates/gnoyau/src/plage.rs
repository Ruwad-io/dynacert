//! Parameter range (continuation over a box): a polynomial in one variable s whose coefficients are affine
//! in bounded parameters δ_j, |δ_j| ≤ r_j:
//!     Φ(s, δ) = φ_0(s) + Σ_j δ_j φ_j(s).
//! Verdict: Φ > 0 for every s ∈ [lo, hi] and every δ in the box.
//!
//! Added on 2026-12-19 for the Hilbert-16 walls. Any field affine in its coefficients (all polynomial fields)
//! gives, on a fixed wall, a condition of this kind.
//!
//!
//! Proof of the test of a cell [a, b]: on [a, b], φ_j(s) = Σ_k B_{jk} b_k(s) (Bernstein basis, b_k ≥ 0, Σ b_k = 1).
//! Hence Φ(s, δ) = Σ_k (B_{0k} + Σ_j δ_j B_{jk}) b_k(s) ≥ min_k (B_{0k} − Σ_j r_j |B_{jk}|). If this minimum is > 0, Φ > 0
//! on the cell for every δ. Witness of "false": at the vertex s = a, min_δ Φ(a, δ) = φ_0(a) − Σ_j r_j |φ_j(a)| (attained
//! at a vertex of the box), exact; if it is ≤ 0, the property is false at (a, δ*).
//! Arithmetic: exact rationals (rug) only.
use crate::poly::{matrice_bernstein, substitue_affine};
use rug::Rational;

pub struct Tache {
    pub phi: Vec<Vec<Rational>>, // φ_0, φ_1, …, monomial coefficients in s
    pub r: Vec<Rational>,        // r_1, … (len = phi.len() − 1)
    pub lo: Rational,
    pub hi: Rational,
}

#[derive(Debug, Clone)]
pub enum Verdict {
    Prouve { cellules: usize, marge_min: Rational },
    NonConclu { cellules: usize, reste: (Rational, Rational) },
    Faux { s: Rational, valeur: Rational },
}

fn bernstein(a: &[Rational], lo: &Rational, w: &Rational, m: &[Vec<Rational>]) -> Vec<Rational> {
    let q = substitue_affine(a, lo, w);
    (0..q.len())
        .map(|k| {
            let mut s = Rational::new();
            for j in 0..=k {
                s += Rational::from(&m[k][j] * &q[j]);
            }
            s
        })
        .collect()
}

fn eval(a: &[Rational], s: &Rational) -> Rational {
    let mut v = Rational::new();
    for c in a.iter().rev() {
        v = Rational::from(&v * s) + c;
    }
    v
}

/// min_δ Φ(s, δ), exact
pub fn pire_valeur(t: &Tache, s: &Rational) -> Rational {
    let mut v = eval(&t.phi[0], s);
    for (j, r) in t.r.iter().enumerate() {
        v -= r * eval(&t.phi[j + 1], s).abs();
    }
    v
}

pub fn verifier(t: &Tache, prof: usize) -> Verdict {
    let d = t.phi.iter().map(|p| p.len()).max().unwrap() - 1;
    let pad = |p: &Vec<Rational>| {
        let mut q = p.clone();
        q.resize(d + 1, Rational::new());
        q
    };
    let phi: Vec<Vec<Rational>> = t.phi.iter().map(pad).collect();
    let m = matrice_bernstein(d);
    let mut pile = vec![(t.lo.clone(), t.hi.clone(), 0usize)];
    let mut cellules = 0;
    let mut marge_min: Option<Rational> = None;
    while let Some((a, b, niv)) = pile.pop() {
        cellules += 1;
        let w = Rational::from(&b - &a);
        let bs: Vec<Vec<Rational>> = phi.iter().map(|p| bernstein(p, &a, &w, &m)).collect();
        let mut mn: Option<Rational> = None;
        for k in 0..=d {
            let mut v = bs[0][k].clone();
            for (j, r) in t.r.iter().enumerate() {
                v -= r * bs[j + 1][k].clone().abs();
            }
            if mn.as_ref().is_none_or(|x| v < *x) {
                mn = Some(v);
            }
        }
        let mn = mn.unwrap();
        if mn > 0 {
            if marge_min.as_ref().is_none_or(|x| mn < *x) {
                marge_min = Some(mn);
            }
            continue;
        }
        let pv = pire_valeur(t, &a);
        if pv <= 0 {
            return Verdict::Faux { s: a, valeur: pv };
        }
        if niv >= prof {
            return Verdict::NonConclu { cellules, reste: (a, b) };
        }
        let mid = Rational::from(&a + &b) / 2u32;
        pile.push((mid.clone(), b, niv + 1));
        pile.push((a, mid, niv + 1));
    }
    Verdict::Prouve { cellules, marge_min: marge_min.unwrap_or_default() }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn q(a: i64, b: i64) -> Rational {
        Rational::from((a, b))
    }
    #[test]
    fn plage_simple() {
        // Φ = 1 + s² + δ1 s, |δ1| ≤ r: positive on [-1,1] iff r < 2
        let t = |r| Tache {
            phi: vec![vec![q(1, 1), q(0, 1), q(1, 1)], vec![q(0, 1), q(1, 1)]],
            r: vec![r],
            lo: q(-1, 1),
            hi: q(1, 1),
        };
        assert!(matches!(verifier(&t(q(19, 10)), 30), Verdict::Prouve { .. }));
        // r = 21/10: false at s = 1 (1 + 1 − 2.1 < 0)
        match verifier(&t(q(21, 10)), 30) {
            Verdict::Faux { valeur, .. } => assert!(valeur <= 0),
            v => panic!("{:?}", v),
        }
    }
}
