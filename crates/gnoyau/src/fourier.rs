//! 2D Fourier layer for Navier–Stokes (vorticity form) on the torus [0, 2π]², low modes only.
//!
//! Equation: ∂_t ω + B(ω, ω) = ν Δω + f, with u = ∇^⊥ψ, Δψ = −ω. In Fourier, ψ_k = ω_k / |k|² and
//!   B(ω, ω)_k = Σ_{p + q = k, p, q ∈ K} (p₁ q₂ − p₂ q₁) / |p|² · ω_p ω_q .
//! The coefficients (p × q) / |p|² are rational: they are exact in `Rational` and enclosed in `Iv`.
//! Complex coefficients stored as pairs (re, im) of a `Num` arithmetic. The set K contains k and −k;
//! a real field satisfies ω_{−k} = conj(ω_k) (not enforced here, checked by `hermitien`).
//!
//! Status: first deliverable of ARCHITECTURE §6 (2026-12-19). No tail or FFT yet.
use crate::arith::Num;
use rug::Rational;
use std::collections::HashMap;

#[derive(Clone, Debug, PartialEq)]
pub struct Cx<N> {
    pub re: N,
    pub im: N,
}

impl<N: Num> Cx<N> {
    pub fn zero() -> Self {
        Cx { re: N::zero(), im: N::zero() }
    }
    pub fn add(&self, o: &Self) -> Self {
        Cx { re: self.re.add(&o.re), im: self.im.add(&o.im) }
    }
    pub fn mul(&self, o: &Self) -> Self {
        Cx { re: self.re.mul(&o.re).sub(&self.im.mul(&o.im)), im: self.re.mul(&o.im).add(&self.im.mul(&o.re)) }
    }
    pub fn scale(&self, s: &N) -> Self {
        Cx { re: self.re.mul(s), im: self.im.mul(s) }
    }
    pub fn conj(&self) -> Self {
        Cx { re: self.re.clone(), im: self.im.neg() }
    }
}

/// Set of low modes K = {k ∈ Z² : 0 < |k|² ≤ km2}, sorted, with the triads (p, q, k = p + q) precomputed.
pub struct Modes<N> {
    pub k: Vec<(i64, i64)>,
    pub index: HashMap<(i64, i64), usize>,
    /// triads (index p, index q, index k, coefficient (p × q)/|p|²), non-zero coefficient only
    pub triades: Vec<(usize, usize, usize, N)>,
}

impl<N: Num> Modes<N> {
    pub fn new(km2: i64) -> Self {
        let r = (km2 as f64).sqrt() as i64 + 1;
        let mut k = vec![];
        for a in -r..=r {
            for b in -r..=r {
                let n2 = a * a + b * b;
                if n2 > 0 && n2 <= km2 {
                    k.push((a, b));
                }
            }
        }
        let index: HashMap<(i64, i64), usize> = k.iter().enumerate().map(|(i, &m)| (m, i)).collect();
        let mut triades = vec![];
        for (ip, &(p1, p2)) in k.iter().enumerate() {
            for (iq, &(q1, q2)) in k.iter().enumerate() {
                if let Some(&ik) = index.get(&(p1 + q1, p2 + q2)) {
                    let croix = p1 * q2 - p2 * q1;
                    if croix != 0 {
                        let c = Rational::from((croix, p1 * p1 + p2 * p2));
                        triades.push((ip, iq, ik, N::from_q(&c)));
                    }
                }
            }
        }
        Modes { k, index, triades }
    }

    pub fn len(&self) -> usize {
        self.k.len()
    }

    pub fn is_empty(&self) -> bool {
        self.k.is_empty()
    }

    /// B(ω, ω) projected on K (Galerkin).
    pub fn produit(&self, w: &[Cx<N>]) -> Vec<Cx<N>> {
        assert_eq!(w.len(), self.len());
        let mut b = vec![Cx::zero(); self.len()];
        for (ip, iq, ik, c) in &self.triades {
            b[*ik] = b[*ik].add(&w[*ip].mul(&w[*iq]).scale(c));
        }
        b
    }

    /// True if ω_{−k} = conj(ω_k) for every k (exact only in `Rational`).
    pub fn hermitien(&self, w: &[Cx<N>]) -> bool
    where
        N: PartialEq,
    {
        self.k.iter().enumerate().all(|(i, &(a, b))| w[self.index[&(-a, -b)]] == w[i].conj())
    }

    /// |k|² of mode i (integer).
    pub fn norme2(&self, i: usize) -> i64 {
        let (a, b) = self.k[i];
        a * a + b * b
    }
}
