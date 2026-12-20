//! Kernel arithmetics. Adapted from an earlier verifier (`verif_rs`, 2026-12-19); copied rather than moved,
//! because the original is frozen and hash-checked.
//!
//! Two arithmetics, one generic code:
//! - `Rational` (GMP, rug crate): exact, no floating point;
//! - `Iv`: interval of doubles with directed rounding (each bound widened by one ulp, `next_down` / `next_up`).
//!   An overflow (inf, NaN) stops the computation instead of being swallowed.
//!
//! Three-outcome rule: `Iv` can only prove (`pos`); it never declares "false". Only exact arithmetic concludes
//! "false" (see `verdict.rs`).
use rug::Rational;
use std::cmp::Ordering;

pub trait Num: Clone + Send + Sync + std::fmt::Debug {
    /// true for exact arithmetic (the only one allowed to conclude "false")
    const EXACT: bool;
    fn from_q(q: &Rational) -> Self;
    fn from_i64(i: i64) -> Self {
        Self::from_q(&Rational::from(i))
    }
    fn add(&self, o: &Self) -> Self;
    fn sub(&self, o: &Self) -> Self;
    fn mul(&self, o: &Self) -> Self;
    fn neg(&self) -> Self;
    fn zero() -> Self;
    /// true only if the value is certainly > 0
    fn pos(&self) -> bool;
    /// true only if the value is certainly ≤ 0
    fn nonpos(&self) -> bool;
    /// lower bound (f64, rounded down): for logs and margins, never for a proof
    fn lo_f64(&self) -> f64;
}

impl Num for Rational {
    const EXACT: bool = true;
    fn from_q(q: &Rational) -> Self {
        q.clone()
    }
    fn add(&self, o: &Self) -> Self {
        Rational::from(self + o)
    }
    fn sub(&self, o: &Self) -> Self {
        Rational::from(self - o)
    }
    fn mul(&self, o: &Self) -> Self {
        Rational::from(self * o)
    }
    fn neg(&self) -> Self {
        Rational::from(-self)
    }
    fn zero() -> Self {
        Rational::new()
    }
    fn pos(&self) -> bool {
        self.cmp0() == Ordering::Greater
    }
    fn nonpos(&self) -> bool {
        self.cmp0() != Ordering::Greater
    }
    fn lo_f64(&self) -> f64 {
        let f = self.to_f64();
        if Rational::from_f64(f).is_some_and(|r| r > *self) {
            f.next_down()
        } else {
            f
        }
    }
}

/// Interval [lo, hi] of doubles, rounded outward.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Iv {
    pub lo: f64,
    pub hi: f64,
}

#[inline]
fn finite(v: Iv) -> Iv {
    assert!(v.lo.is_finite() && v.hi.is_finite() && v.lo <= v.hi, "non-finite interval");
    v
}

impl Iv {
    /// Outward-rounded enclosure of exp on the interval (MPFR through rug, correctly rounded downward / upward
    /// at each end; exp is increasing). Added on 2026-12-20 for the learning maps (`learning_cover`).
    pub fn exp(&self) -> Iv {
        use rug::float::Round;
        use rug::Float;
        let e = |x: f64, r: Round| -> f64 {
            let (f, _) = Float::with_val_round(53, Float::with_val(53, x).exp_ref(), r);
            f.to_f64_round(r)
        };
        finite(Iv { lo: e(self.lo, Round::Down), hi: e(self.hi, Round::Up) })
    }
    /// Quotient for a divisor that is certainly > 0 (panics otherwise: callers check).
    pub fn div_pos(&self, d: &Iv) -> Iv {
        assert!(d.lo > 0.0, "div_pos: divisor not certainly positive");
        let c = [self.lo / d.lo, self.lo / d.hi, self.hi / d.lo, self.hi / d.hi];
        let lo = c.iter().cloned().fold(f64::INFINITY, f64::min);
        let hi = c.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        finite(Iv { lo: lo.next_down(), hi: hi.next_up() })
    }
    pub fn point(x: f64) -> Iv {
        Iv { lo: x, hi: x }
    }
    pub fn mid(&self) -> f64 {
        0.5 * self.lo + 0.5 * self.hi
    }
    pub fn hull(&self, o: &Iv) -> Iv {
        Iv { lo: self.lo.min(o.lo), hi: self.hi.max(o.hi) }
    }
    pub fn contains_point(&self, q: &Rational) -> bool {
        Rational::from_f64(self.lo).unwrap() <= *q && *q <= Rational::from_f64(self.hi).unwrap()
    }
}

impl Num for Iv {
    const EXACT: bool = false;
    fn from_q(q: &Rational) -> Self {
        if q.cmp0() == Ordering::Equal {
            return Iv { lo: 0.0, hi: 0.0 };
        }
        // to_f64: error < 1 ulp; widen by one ulp on each side, then check the enclosure exactly
        let f = q.to_f64();
        let v = finite(Iv { lo: f.next_down(), hi: f.next_up() });
        assert!(Rational::from_f64(v.lo).unwrap() < *q && *q < Rational::from_f64(v.hi).unwrap(), "enclosure");
        v
    }
    fn from_i64(i: i64) -> Self {
        let f = i as f64;
        if f as i64 == i && f.abs() < 9.0e15 {
            Iv { lo: f, hi: f }
        } else {
            Self::from_q(&Rational::from(i))
        }
    }
    #[inline]
    fn add(&self, o: &Self) -> Self {
        finite(Iv { lo: (self.lo + o.lo).next_down(), hi: (self.hi + o.hi).next_up() })
    }
    #[inline]
    fn sub(&self, o: &Self) -> Self {
        finite(Iv { lo: (self.lo - o.hi).next_down(), hi: (self.hi - o.lo).next_up() })
    }
    #[inline]
    fn mul(&self, o: &Self) -> Self {
        let a = self.lo * o.lo;
        let b = self.lo * o.hi;
        let c = self.hi * o.lo;
        let d = self.hi * o.hi;
        assert!(!(a.is_nan() || b.is_nan() || c.is_nan() || d.is_nan()), "NaN");
        finite(Iv { lo: a.min(b).min(c).min(d).next_down(), hi: a.max(b).max(c).max(d).next_up() })
    }
    fn neg(&self) -> Self {
        Iv { lo: -self.hi, hi: -self.lo }
    }
    fn zero() -> Self {
        Iv { lo: 0.0, hi: 0.0 }
    }
    fn pos(&self) -> bool {
        self.lo > 0.0
    }
    fn nonpos(&self) -> bool {
        self.hi <= 0.0
    }
    fn lo_f64(&self) -> f64 {
        self.lo
    }
}

/// Exact binomial coefficient.
pub fn binom(n: usize, k: usize) -> rug::Integer {
    rug::Integer::from(rug::Integer::binomial_u(n as u32, k as u32))
}
