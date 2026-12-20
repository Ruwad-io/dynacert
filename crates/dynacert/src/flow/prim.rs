//! Analytic primitives of a field: w = φ(ℓ(u)), ℓ affine, φ ∈ {exp, G_m}, with enclosures of all derivatives.
//!
//! G_m(x) = ∫₀¹ s^m e^{s x} ds. G₀(x) = (e^x − 1)/x, so the rate x/(e^x − 1) of conductance models (removable
//! singularity at x = 0) is 1/G₀(x), with G₀ > 0 everywhere: a field with this rate is a rational field in
//! (u, w) whose denominator never vanishes. The family is closed under derivation: exp′ = exp, G_m′ = G_{m+1}, so
//! the variational field of such a field has the same form ("polynomialization", THEORIE-HH §2).
//! All G_m and exp are positive and strictly increasing, so their range on an interval is given by its endpoints.
//! Enclosures:
//! - exp: MPFR (rug), rounded down at the lower end and up at the upper end;
//! - G_m(y), y ≥ 0: Σ_k y^k / (k! (m + k + 1)), all terms positive;
//!   y < 0: e^y Σ_k (−y)^k m! / (m + k + 1)!, all terms positive (substitution s ↦ 1 − s), no cancellation.
//!   The sum stops at the first k with term ratio ≤ 1/2 from there on and term ≤ 2⁻⁶⁰ × partial sum; the tail is
//!   then ≤ the next term / (1 − 1/2) (geometric bound, ratios decrease) and is added to the upper end.
//! Written on 2026-12-20 (thread "chaos in Hodgkin–Huxley"); not yet reviewed.
use crate::arith::{Iv, Num};
use rug::{float::Round, Float};

/// The function φ of a primitive.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Prim {
    Exp,
    /// G_m(x) = ∫₀¹ s^m e^{s x} ds
    G(usize),
}

impl Prim {
    /// φ′ as a primitive of the same argument
    pub fn derivative(&self) -> Prim {
        match self {
            Prim::Exp => Prim::Exp,
            Prim::G(m) => Prim::G(m + 1),
        }
    }
    /// φ^{(k)}
    pub fn nth(&self, k: usize) -> Prim {
        match self {
            Prim::Exp => Prim::Exp,
            Prim::G(m) => Prim::G(m + k),
        }
    }
}

/// Fixed rules of the enclosures (one value, one reason).
struct Rules {
    /// relative size of the last term kept: 2⁻⁶⁰ is below the f64 rounding of the sum
    rel_tail: f64,
    /// terms at most (|y| ≤ 700 needs fewer than 2000)
    max_terms: usize,
}
const RULES: Rules = Rules { rel_tail: 8.673617379884035e-19, max_terms: 4000 };

fn exp_down(x: f64) -> f64 {
    let mut f = Float::with_val(53, x);
    f.exp_round(Round::Down);
    f.to_f64_round(Round::Down)
}
fn exp_up(x: f64) -> f64 {
    let mut f = Float::with_val(53, x);
    f.exp_round(Round::Up);
    f.to_f64_round(Round::Up)
}

/// Enclosure of e^x on the interval x.
pub fn exp_iv(x: &Iv) -> Option<Iv> {
    let (lo, hi) = (exp_down(x.lo), exp_up(x.hi));
    (lo.is_finite() && hi.is_finite()).then_some(Iv { lo, hi })
}

/// Enclosure of G_m at the point y (exact f64).
fn g_point(m: usize, y: f64) -> Option<Iv> {
    let p = |a: f64| Iv { lo: a, hi: a };
    let neg = y < 0.0;
    let z = p(y.abs());
    // t_0 and the ratio t_{k+1}/t_k as interval factors
    let mut t = if neg {
        // m!/(m+1)! = 1/(m+1)
        p(1.0).mul(&inv(&p((m + 1) as f64))?)
    } else {
        inv(&p((m + 1) as f64))?
    };
    let mut sum = t;
    for k in 0..RULES.max_terms {
        // ratio: (−y)/(m+k+2) for y < 0; y (m+k+1)/((k+1)(m+k+2)) for y ≥ 0
        let ratio = if neg {
            z.mul(&inv(&p((m + k + 2) as f64))?)
        } else {
            z.mul(&p((m + k + 1) as f64)).mul(&inv(&p(((k + 1) * (m + k + 2)) as f64))?)
        };
        let next = t.mul(&ratio);
        if ratio.hi <= 0.5 && next.hi <= RULES.rel_tail * sum.lo {
            // remaining terms ≤ next · Σ (1/2)^j = 2 next (ratios decrease with k)
            sum = sum.add(&Iv { lo: 0.0, hi: (2.0 * next.hi).next_up() });
            if neg {
                let e = exp_iv(&p(y))?;
                sum = sum.mul(&e);
            }
            return Some(sum);
        }
        sum = sum.add(&next);
        t = next;
    }
    None
}

fn inv(b: &Iv) -> Option<Iv> {
    super::jet::div(&Iv { lo: 1.0, hi: 1.0 }, b)
}

/// Enclosure of φ on the interval x (both functions are increasing).
pub fn eval_iv(f: Prim, x: &Iv) -> Option<Iv> {
    match f {
        Prim::Exp => exp_iv(x),
        Prim::G(m) => {
            let a = g_point(m, x.lo)?;
            let b = if x.hi == x.lo { a } else { g_point(m, x.hi)? };
            Some(Iv { lo: a.lo, hi: b.hi })
        }
    }
}

/// Floating-point value (search layer): middle of the enclosure at the point.
pub fn eval_f64(f: Prim, x: f64) -> Option<f64> {
    let e = eval_iv(f, &Iv { lo: x, hi: x })?;
    Some(0.5 * (e.lo + e.hi))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// G_0(x) = (e^x − 1)/x, G_1(x) = (e^x (x − 1) + 1)/x², at points away from 0 (f64 reference, 1e-13 relative)
    #[test]
    fn closed_forms() {
        for &x in &[-30.0, -8.5, -1.0, -1e-3, 1e-3, 0.5, 3.0, 12.0] {
            let g0 = (f64::exp(x) - 1.0) / x;
            let g1 = (f64::exp(x) * (x - 1.0) + 1.0) / (x * x);
            let a = eval_iv(Prim::G(0), &Iv { lo: x, hi: x }).unwrap();
            let b = eval_iv(Prim::G(1), &Iv { lo: x, hi: x }).unwrap();
            assert!(a.lo <= g0 * (1.0 + 1e-12) && g0 * (1.0 - 1e-12) <= a.hi, "{x} {a:?} {g0}");
            if x.abs() > 0.1 {
                assert!(b.lo <= g1 * (1.0 + 1e-12) && g1 * (1.0 - 1e-12) <= b.hi, "{x} {b:?} {g1}");
            }
            // about 4 ulps per term (directed rounding of each operation): 1e-11 relative for |x| ≤ 30
            assert!(a.hi - a.lo <= 1e-11 * a.hi.abs(), "width {x} {a:?}");
        }
        // G_m(0) = 1/(m+1)
        for m in 0..15 {
            let a = eval_iv(Prim::G(m), &Iv { lo: 0.0, hi: 0.0 }).unwrap();
            let r = 1.0 / (m + 1) as f64;
            assert!(a.lo <= r && r <= a.hi);
        }
    }

    /// exp encloses e^x
    #[test]
    fn exp_encloses() {
        for &x in &[-50.0, -1.0, 0.0, 1.0 / 3.0, 2.5, 40.0] {
            let e = exp_iv(&Iv { lo: x, hi: x }).unwrap();
            assert!(e.lo <= f64::exp(x) && f64::exp(x) <= e.hi && e.lo < e.hi || x == 0.0);
        }
    }
}
