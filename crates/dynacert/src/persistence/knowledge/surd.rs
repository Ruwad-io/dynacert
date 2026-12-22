//! Exact signs for a + b sqrt(d) and for mixed tests y - bound * s.
//! Comparisons use squaring only after checking signs. No independence
//! assumption on the two square roots, and no numerical approximations.
use super::{scalar, tuple, Rules, Q};
use crate::arith::rational_sqrt;
use serde_json::{json, Value};
use std::cmp::Ordering::{self, Equal};

#[derive(Clone, Debug)]
pub(super) struct Root {
    a: Q,
    b: Q,
    d: Q,
}

fn sign(a: &Q, b: &Q, d: &Q) -> Ordering {
    if b == &0 || d == &0 {
        return a.cmp0();
    }
    if a == &0 || a.cmp0() == b.cmp0() {
        return b.cmp0();
    }
    match (a.clone().square() - b.clone().square() * d).cmp0() {
        Equal => Equal,
        s if s.is_gt() => a.cmp0(),
        _ => b.cmp0(),
    }
}

impl Root {
    pub fn rational(a: Q) -> Self {
        Self { a, b: Q::new(), d: Q::new() }
    }

    pub fn new(a: Q, b: Q, d: Q) -> Self {
        debug_assert!(d >= 0);
        if b == 0 {
            return Self::rational(a);
        }
        match rational_sqrt(&d) {
            Some(r) => Self::rational(a + b * r),
            None => Self { a, b, d },
        }
    }

    pub fn read(v: &Value) -> Result<Self, String> {
        let v = tuple(v, 3)?;
        let q = |x: &Value| scalar(x, Rules::OUTPUT_BYTES);
        let d = q(&v[2])?;
        if d < 0 {
            return Err("negative discriminant".into());
        }
        Ok(Self::new(q(&v[0])?, q(&v[1])?, d))
    }

    pub fn coefficients(&self) -> (&Q, &Q, &Q) {
        (&self.a, &self.b, &self.d)
    }
    pub fn as_rational(&self) -> Option<&Q> {
        (self.b == 0).then_some(&self.a)
    }

    pub fn data(&self) -> Value {
        json!([self.a.to_string(), self.b.to_string(), self.d.to_string()])
    }

    pub fn sign(&self) -> Ordering {
        sign(&self.a, &self.b, &self.d)
    }

    // Affine images of a common argument keep a common ambient field.
    pub fn affine(&self, slope: Q, intercept: &Q) -> Self {
        Self { a: slope.clone() * &self.a + intercept, b: slope * &self.b, d: self.d.clone() }
    }

    pub fn ratio(&self, s: &Self) -> Option<Self> {
        debug_assert_eq!(self.d, s.d);
        let norm = s.a.clone().square() - s.b.clone().square() * &s.d;
        if norm == 0 {
            return None;
        }
        let a = (self.a.clone() * &s.a - self.b.clone() * &s.b * &s.d) / &norm;
        let b = (self.b.clone() * &s.a - self.a.clone() * &s.b) / norm;
        Some(Self { a, b, d: self.d.clone() })
    }

    /// Compare y with bound*s. Only y and s must use the same radicand.
    pub fn compare(y: &Self, s: &Self, bound: &Self) -> Ordering {
        debug_assert_eq!(y.d, s.d);
        if y.b == 0 && s.b == 0 {
            return sign(&(y.a.clone() - &bound.a * s.a.clone()), &(-bound.b.clone() * &s.a), &bound.d);
        }
        let a = y.a.clone() - bound.a.clone() * &s.a;
        let b = y.b.clone() - bound.a.clone() * &s.b;
        let l = sign(&a, &b, &y.d);
        let r = if bound.d == 0 { Equal } else { bound.b.cmp0().reverse() };
        let r = match s.sign() {
            Equal => Equal,
            t if t.is_lt() => r.reverse(),
            _ => r,
        };
        if r == Equal || l == r {
            return l;
        }
        if l == Equal {
            return r;
        }
        let factor = bound.b.clone().square() * &bound.d;
        let p = a.clone().square() + b.clone().square() * &y.d
            - factor.clone() * (s.a.clone().square() + s.b.clone().square() * &s.d);
        let q = (a * b - factor * &s.a * &s.b) * 2i32;
        match sign(&p, &q, &y.d) {
            Equal => Equal,
            t if t.is_gt() => l,
            _ => r,
        }
    }
}

impl PartialEq for Root {
    fn eq(&self, rhs: &Self) -> bool {
        self.cmp(rhs) == Equal
    }
}
impl Eq for Root {}

impl Ord for Root {
    fn cmp(&self, rhs: &Self) -> Ordering {
        if self.d == rhs.d {
            return sign(&(self.a.clone() - &rhs.a), &(self.b.clone() - &rhs.b), &self.d);
        }
        Self::compare(self, &Self { a: Q::from(1), b: Q::new(), d: self.d.clone() }, rhs)
    }
}

impl PartialOrd for Root {
    fn partial_cmp(&self, rhs: &Self) -> Option<Ordering> {
        Some(self.cmp(rhs))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn signs_and_equalities() {
        let rt = |a: i32, b: i32, d: i32| Root::new(Q::from(a), Q::from(b), Q::from(d));
        let z = rt(0, 0, 0);
        let two = rt(0, 1, 2);
        let three = rt(0, 1, 3);
        assert!(z < two && two < three);
        assert_eq!(rt(0, 2, 2), rt(0, 1, 8));
        assert_eq!(rt(1, -2, 2), rt(1, -1, 8));
        assert!(rt(1, -1, 2) > rt(1, -1, 3));
        assert_eq!(rt(1, 1, 9), rt(4, 0, 0));
        assert!(rt(-2, 1, 3) < z);
        assert_eq!(Root::compare(&rt(4, 2, 2), &rt(1, 1, 2), &rt(0, 1, 8)), Equal);
        assert!(Root::compare(&rt(4, 2, 2), &rt(1, 1, 2), &rt(0, 1, 7)).is_gt());
        assert!(Root::compare(&rt(4, 2, 2), &rt(1, 1, 2), &rt(0, 1, 10)).is_lt());
        assert_eq!(rt(4, 2, 2).ratio(&rt(1, 1, 2)).unwrap(), rt(0, 1, 8));
    }
}
