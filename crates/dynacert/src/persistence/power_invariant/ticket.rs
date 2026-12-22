//! Polynomial-time membership in the union of all forward powers.
//! This is an exact decision about the given invariant, not reachability.
use super::{scalar, Rule, Q};
use crate::persistence::binary::tuple;
use rug::ops::Pow;
use serde_json::Value;

pub(super) type Ticket = [u32; 3];
pub(super) type Mass = [Q; 4];

pub(super) fn point(v: &Value, bytes: usize) -> Result<Mass, String> {
    let a = tuple(v, 4)?;
    Ok([scalar(&a[0], bytes)?, scalar(&a[1], bytes)?, scalar(&a[2], bytes)?, scalar(&a[3], bytes)?])
}

pub(super) fn parse(v: &Value) -> Result<Ticket, String> {
    let ix = |n: &Value| n.as_u64().and_then(|i| u32::try_from(i).ok()).ok_or("invalid ticket index");
    let a = tuple(v, 3)?;
    Ok([ix(&a[0])?, ix(&a[1])?, ix(&a[2])?])
}

// A cut certifies the first n such that high*r^n <= low.
// When low is not positive, use the canonical sentinel n=0.
struct Cut<'a> {
    rate: &'a Q,
    high: Q,
    low: Q,
}

impl Cut<'_> {
    fn first(&self) -> u32 {
        if self.low <= 0 || self.high <= self.low {
            return 0;
        }
        let mut powers = vec![self.rate.clone()];
        while self.high.clone() * powers.last().unwrap() > self.low {
            let last = powers.last().unwrap();
            powers.push(last.clone() * last);
        }
        let mut x = self.high.clone();
        let mut n = 0;
        for (i, p) in powers.iter().enumerate().rev().skip(1) {
            let candidate = x.clone() * p;
            if candidate > self.low {
                n += 1u32 << i;
                x = candidate;
            }
        }
        n + 1
    }
    fn valid(&self, n: u32) -> bool {
        if self.low <= 0 {
            return n == 0;
        }
        let x = self.high.clone() * self.rate.clone().pow(n);
        x <= self.low && (n == 0 || x > self.low.clone() * self.rate)
    }
}

struct Pre {
    a: Q,
    b: Q,
    c: Q,
}
impl Pre {
    fn basic(&self, p: &Rule) -> bool {
        self.a >= 0
            && self.b >= 0
            && self.c >= 0
            && self.a.clone() + &self.b <= p.threshold
            && self.b.clone() + &self.c <= p.threshold
    }
    fn finite(&self, p: &Rule) -> bool {
        self.basic(p) && self.a <= p.k.clone() * &p.threshold && self.c <= (p.u.clone() + &p.k) * &p.threshold
    }
    fn peak<'a>(&self, p: &'a Rule) -> Option<Cut<'a>> {
        (self.a > 0 && self.finite(p)).then(|| Cut {
            rate: &p.u,
            high: (Q::from(1) - &p.v) * &self.c,
            low: (Q::from(1) - &p.w) * &self.a,
        })
    }
    fn safe(&self, p: &Rule, j: u32) -> bool {
        self.finite(p)
            && (self.a == 0
                || p.w.clone().pow(j) * &self.a + &self.b + (Q::from(1) - p.v.clone().pow(j)) * &self.c <= p.threshold)
    }
}

struct Query<'a> {
    p: &'a Rule,
    x: &'a Mass,
    sum: Q,
}
impl<'a> Query<'a> {
    fn new(p: &'a Rule, x: &'a Mass) -> Self {
        Self { p, x, sum: x[0].clone() + &x[1] }
    }
    fn basic(&self) -> bool {
        let [a, b, c, d] = self.x;
        self.sum.clone() + c + d == 1 && Pre { a: a.clone(), b: b.clone(), c: c.clone() }.basic(self.p)
    }
    fn pre(&self, n: u32) -> Pre {
        let b = self.x[1].clone() / self.p.v.clone().pow(n);
        let c = self.x[2].clone() / self.p.u.clone().pow(n);
        Pre { a: self.sum.clone() - &b, b, c }
    }
    fn arc(&self) -> Cut<'a> {
        if self.sum == 0 {
            Cut { rate: &self.p.u, high: self.p.threshold.clone(), low: self.x[2].clone() }
        } else {
            Cut { rate: &self.p.v, high: self.p.theta.clone() * &self.sum, low: self.x[1].clone() }
        }
    }
    fn lower(&self) -> Cut<'a> {
        Cut { rate: &self.p.v, high: self.sum.clone() - self.p.k.clone() * &self.p.threshold, low: self.x[1].clone() }
    }
    fn on_arc(&self, n: u32) -> bool {
        let z = self.pre(n);
        z.b == self.p.theta.clone() * &self.sum && z.c == self.p.threshold.clone() * (Q::from(1) - &self.sum)
    }
}

pub(super) fn find(p: &Rule, x: &Mass) -> Ticket {
    let rq = Query::new(p, x);
    if !rq.basic() {
        return [0; 3];
    }
    let r = rq.arc().first();
    let s = rq.lower().first();
    let j = rq.pre(s).peak(p).map_or(0, |h| h.first());
    [r, s, j]
}

pub(super) fn check(p: &Rule, x: &Mass, ticket: Ticket) -> Result<bool, String> {
    let [r, s, j] = ticket;
    // The guard is checked before any exponentiation (including at n-1).
    let bits = 1 + x.iter().map(|z| z.denom().significant_bits() - 1).sum::<u32>();
    let small = |n: u32, b: u32| n <= b && n.saturating_sub(1) <= b / p.exponent;
    if !small(r, bits) || !small(s, bits) || !small(j, 4 * bits + 1) {
        return Err("ticket index exceeds the denominator bound".into());
    }
    let rq = Query::new(p, x);
    if !rq.basic() {
        return if ticket == [0; 3] {
            Ok(false)
        } else {
            Err("expected zero ticket outside the initial region".into())
        };
    }
    if !rq.arc().valid(r) || !rq.lower().valid(s) {
        return Err("wrong inverse index".into());
    }
    let z = rq.pre(s);
    if !z.peak(p).map_or(j == 0, |h| h.valid(j)) {
        return Err("wrong maximum index".into());
    }
    Ok(rq.on_arc(r) || z.safe(p, j))
}
