//! Compensated point arithmetic: a binary64 head plus an interval of
//! corrections. Only for evaluating time jets at a segment midpoint.
//! Remainders still use the ordinary validated Picard tube.
use super::super::jet::{div, pt};
use crate::arith::{Iv, Num};
use crate::flow::{prim::Prim, JetNum};
use rug::Rational;

#[derive(Clone, Copy, Debug)]
pub(super) struct C(f64, Iv);

impl C {
    pub(super) fn is_zero(self) -> bool {
        self.0 == 0. && self.1 == Iv::zero()
    }
    pub(super) fn neg(self) -> Self {
        Self(-self.0, self.1.neg())
    }
    pub(super) fn rational(q: &Rational) -> Self {
        let h = q.to_f64();
        Self(h, Iv::from_q(&(q.clone() - Rational::from_f64(h).unwrap())))
    }
    pub(super) fn interval(self) -> Iv {
        pt(self.0).add(&self.1)
    }
    pub(super) fn error(e: Iv) -> Self {
        Self(0., e)
    }
    pub(super) fn duration() -> Self {
        let (p, e) = crate::degenerate::rational_pi();
        let err = Iv::from_q(&(e * 2)).hi;
        Self::rational(&(p * 2)).plus(&Self(0., Iv { lo: -err, hi: err }))
    }
    // A non-overflowing TwoSum gives the exact residual, including
    // subnormals under gradual underflow. No relaxed floating-point flags.
    fn sum(a: f64, b: f64) -> (f64, f64) {
        let s = a + b;
        let z = s - a;
        (s, (a - (s - z)) + (b - z))
    }
    fn normalize(head: f64, e: Iv) -> Self {
        let m = 0.5 * e.lo + 0.5 * e.hi;
        let (s, t) = Self::sum(head, m);
        Self(s, e.sub(&pt(m)).add(&pt(t)))
    }
}
impl JetNum for C {
    fn zero_() -> Self {
        Self(0., Iv::zero())
    }
    fn of_f64(x: f64) -> Self {
        Self(x, Iv::zero())
    }
    fn plus(&self, b: &Self) -> Self {
        let (s, t) = Self::sum(self.0, b.0);
        Self::normalize(s, self.1.add(&b.1).add(&pt(t)))
    }
    fn minus(&self, b: &Self) -> Self {
        self.plus(&Self(-b.0, b.1.neg()))
    }
    fn times(&self, b: &Self) -> Self {
        let h = self.0 * b.0;
        let t = self.0.mul_add(b.0, -h);
        let residual = Iv { lo: t.next_down(), hi: t.next_up() };
        Self::normalize(h, residual.add(&pt(self.0).mul(&b.1)).add(&self.1.mul(&b.interval())))
    }
    fn quotient(&self, b: &Self) -> Option<Self> {
        if b.0 == 0. {
            return None;
        }
        let h = self.0 / b.0;
        let t = (-h).mul_add(b.0, self.0);
        let rem = Iv { lo: t.next_down(), hi: t.next_up() }.add(&self.1).sub(&pt(h).mul(&b.1));
        Some(Self::normalize(h, div(&rem, &b.interval())?))
    }
    fn prim(_: Prim, _: &Self) -> Option<Self> {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn encloses(c: C, q: Rational) {
        let residual = q - Rational::from_f64(c.0).unwrap();
        assert!(Rational::from_f64(c.1.lo).unwrap() <= residual);
        assert!(Rational::from_f64(c.1.hi).unwrap() >= residual);
    }
    #[test]
    fn arithmetic_contains_exact_residuals() {
        for (u, v) in [(1, 3), (-567, 121), (567, 121), (1, 1000000000)] {
            let a = Rational::from((u, v));
            let x = C::rational(&a);
            for b in [Rational::from((1, 7)), a.clone(), -a.clone(), Rational::from((-1, 11))] {
                let y = C::rational(&b);
                encloses(x.plus(&y), Rational::from(&a + &b));
                encloses(x.minus(&y), Rational::from(&a - &b));
                encloses(x.times(&y), Rational::from(&a * &b));
                encloses(x.quotient(&y).unwrap(), Rational::from(&a / &b));
            }
        }
        let a = C::rational(&Rational::from((1, 3)));
        let tiny = a.times(&C::of_f64(3.)).minus(&C::of_f64(1.)).interval();
        assert!(tiny.lo > -1e-29 && tiny.hi < 1e-29);
        assert!(a.quotient(&C::zero_()).is_none());
    }
}
