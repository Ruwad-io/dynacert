//! One validated step: Picard a priori enclosure, then Taylor + Lagrange remainder.
use super::jet::{pt, taylor};
use super::{Field, Rules};
use crate::arith::{Iv, Num};

fn hull(a: &Iv, b: &Iv) -> Iv {
    Iv { lo: a.lo.min(b.lo), hi: a.hi.max(b.hi) }
}
fn inside_(a: &Iv, b: &Iv) -> bool {
    b.lo < a.lo && a.hi < b.hi
}
fn inflate(a: &Iv, e: f64) -> Iv {
    let w = (a.hi - a.lo).max(a.lo.abs().max(a.hi.abs()) * 1e-12).max(1e-300);
    Iv { lo: (a.lo - e * w).next_down(), hi: (a.hi + e * w).next_up() }
}
fn too_large(x: &[Iv], r: &Rules) -> bool {
    x.iter().any(|x| x.hi - x.lo > r.max_width || x.lo.abs() > r.abs_max || x.hi.abs() > r.abs_max)
}

/// Duration t ∈ h (h.lo ≥ 0). Returns (enclosure of u(t) for t ∈ h, tube E ⊇ u([0, h.hi])).
pub(crate) fn step(c: &Field, u0: &[Iv], h: &Iv, r: &Rules) -> Option<(Vec<Iv>, Vec<Iv>)> {
    step_with(u0, h, r, |x| c.f(x), |x, p| taylor(c, x, p), None)
}

/// The same validated step on a lifted ODE. The callbacks must describe
/// the same autonomous system, with a nonvanishing denominator on the tube.
/// Optional linear part bounds u0 + h F(u0) by a centered form.
pub(super) fn step_with(
    u0: &[Iv],
    h: &Iv,
    r: &Rules,
    field: impl Fn(&[Iv]) -> Option<Vec<Iv>>,
    jets: impl Fn(&[Iv], usize) -> Option<Vec<Vec<Iv>>>,
    linear: Option<&[Iv]>,
) -> Option<(Vec<Iv>, Vec<Iv>)> {
    let p = r.order;
    let t = Iv { lo: 0.0, hi: h.hi };
    if too_large(u0, r) {
        return None;
    }
    let f0 = field(u0)?;
    let mut e: Vec<Iv> = (0..u0.len()).map(|i| inflate(&u0[i].add(&t.mul(&f0[i])), 0.5)).collect();
    let mut ok = false;
    for _ in 0..r.iter_picard {
        let fe = field(&e)?;
        let ne: Vec<Iv> = (0..u0.len()).map(|i| u0[i].add(&t.mul(&fe[i]))).collect();
        if (0..u0.len()).all(|i| inside_(&ne[i], &e[i])) {
            ok = true;
            break;
        }
        // widen only the overflowing components (widening the others enlarges F(E) for no reason)
        e = (0..u0.len())
            .map(|i| if inside_(&ne[i], &e[i]) { e[i] } else { inflate(&hull(&ne[i], &e[i]), r.inflate) })
            .collect();
        if too_large(&e, r) {
            return None;
        }
    }
    if !ok {
        return None;
    }
    let cu = jets(u0, p - 1)?;
    let ce = jets(&e, p)?;
    let mut hp = pt(1.0);
    for _ in 0..p {
        hp = hp.mul(h);
    }
    let end_ = (0..u0.len())
        .map(|i| {
            let (mut acc, mut hk, start) = match linear {
                Some(v) if p >= 2 => (v[i], h.mul(h), 2),
                _ => (Iv::zero(), pt(1.0), 0),
            };
            for k in start..p {
                acc = acc.add(&cu[i][k].mul(&hk));
                hk = hk.mul(h);
            }
            let f = acc.add(&ce[i][p].mul(&hp));
            // intersection with the tube (u(t) ∈ E for t ∈ [0, h.hi])
            Iv { lo: f.lo.max(e[i].lo), hi: f.hi.min(e[i].hi) }
        })
        .collect();
    Some((end_, e))
}
