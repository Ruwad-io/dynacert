//! Write p = h² q with q square-free up to its leading coefficient.
//! Real zeros of q are precisely the odd-multiplicity zeros of p.
use super::{compose, P, R};
use crate::focal::positive_simple_roots;
use serde_json::{json, Value};

fn monic(p: P) -> P {
    if p.is_zero() {
        p
    } else {
        let c = p.t.last_key_value().unwrap().1.clone();
        p.scale(&c.recip())
    }
}

pub(super) fn gcd(mut a: P, mut b: P) -> P {
    while !b.is_zero() {
        let r = a.divrem_in(&b, 0).1;
        a = b;
        b = monic(r);
    }
    monic(a)
}

// Intersect the bounds implied by exact identities g_i = a h + b.
// A failed match conveys no information. Never trust a proposed range.
#[derive(Default)]
pub(super) struct Range {
    pub lower: Option<R>,
    pub upper: Option<R>,
}
impl Range {
    pub fn infer(h: &P, constraints: &[P]) -> Self {
        let mut range = Self::default();
        let Some((e, c)) = h.t.last_key_value() else { return range };
        if h.as_constant().is_some() {
            return range;
        }
        for g in constraints {
            let Some(a) = g.t.get(e) else { continue };
            let slope = R::from(a / c);
            let Some(offset) = g.sub(&h.scale(&slope)).as_constant() else { continue };
            let end = -offset / &slope;
            if slope > 0 {
                if range.lower.as_ref().is_none_or(|v| v < &end) {
                    range.lower = Some(end);
                }
            } else if range.upper.as_ref().is_none_or(|v| v > &end) {
                range.upper = Some(end);
            }
        }
        range
    }
    pub fn empty(&self) -> bool {
        matches!((&self.lower,&self.upper),(Some(a),Some(b)) if a>b)
    }
    fn interval(&self) -> Value {
        json!([self.lower.as_ref().map(ToString::to_string), self.upper.as_ref().map(ToString::to_string)])
    }
}

pub(super) struct Split {
    pub h: P,
    pub q: P,
    pub roots: usize,
    range: Value,
    pub nonnegative: bool,
}

impl Split {
    pub fn report(&self) -> Value {
        let t = ["t".to_string()];
        json!({"square":self.h.to_json(&t),"cofactor":self.q.to_json(&t),
 "range":self.range,"odd_roots_interior":self.roots,"nonnegative":self.nonnegative})
    }
}

pub(super) fn split(p: &P, range: &Range) -> Result<Split, String> {
    if range.empty() {
        return Err("empty scalar interval".into());
    }
    if p.is_zero() {
        return Ok(Split { h: P::zero(1), q: P::one(1), range: range.interval(), roots: 0, nonnegative: true });
    }
    let mut h = P::one(1);
    let mut layer = monic(p.clone());
    let mut even = false;
    // A root of multiplicity m belongs once to each of the first m
    // square-free layers. Collect only the even-numbered layers.
    while layer.degree_in(0) > 0 {
        let next = gcd(layer.clone(), layer.deriv(0));
        if even {
            let (factor, r) = layer.divrem_in(&next, 0);
            if !r.is_zero() {
                return Err("nonexact square-free layer".into());
            }
            h = h.mul(&factor);
        }
        even = !even;
        layer = next;
    }
    let (q, r) = p.divrem_in(&h.mul(&h), 0);
    if !r.is_zero() {
        return Err("nonexact square factor".into());
    }
    // On a nontrivial interval a sign change occurs exactly at an
    // interior zero of q. Determine the sign just inside the left end.
    if let (Some(a), Some(b)) = (&range.lower, &range.upper) {
        if a == b {
            return Ok(Split {
                h,
                q,
                range: range.interval(),
                roots: 0,
                nonnegative: p.eval(std::slice::from_ref(a)) >= 0,
            });
        }
    }
    let right_of = |at: &R| -> Result<(usize, bool, bool), String> {
        let shifted = compose(&q, &P::var(1, 0).add(&P::constant(1, at.clone()))).ok_or("Sturm shift budget")?;
        let mut coeff = vec![R::new(); shifted.degree_in(0) as usize + 1];
        for (e, c) in &shifted.t {
            coeff[e[0] as usize] = c.clone();
        }
        let n = positive_simple_roots(&coeff).ok_or("cofactor not square-free")?;
        Ok((n, shifted.t.first_key_value().unwrap().1 > &0, coeff[0] == 0))
    };
    let (mut roots, positive) = if let Some(a) = &range.lower {
        let (n, s, _) = right_of(a)?;
        (n, s)
    } else {
        let (n, _, zero) = right_of(&R::new())?;
        let mut coeff = vec![R::new(); q.degree_in(0) as usize + 1];
        for (e, c) in &q.t {
            coeff[e[0] as usize] = if e[0] % 2 == 0 { c.clone() } else { -c.clone() };
        }
        let negative = positive_simple_roots(&coeff).ok_or("cofactor not square-free")?;
        (n + negative + usize::from(zero), coeff.last().unwrap() > &0)
    };
    if let Some(b) = &range.upper {
        let (n, _, zero) = right_of(b)?;
        roots = roots.checked_sub(n + usize::from(zero)).ok_or("inconsistent root counts")?;
    }
    Ok(Split { h, q, range: range.interval(), roots, nonnegative: positive && roots == 0 })
}
