//! One validated step: Picard a priori enclosure, then Taylor + Lagrange remainder.
use super::jet::{pt, taylor};
use super::{Champ, Regles};
use crate::arith::{Iv, Num};

fn hull(a: &Iv, b: &Iv) -> Iv {
    Iv { lo: a.lo.min(b.lo), hi: a.hi.max(b.hi) }
}
fn dedans(a: &Iv, b: &Iv) -> bool {
    b.lo < a.lo && a.hi < b.hi
}
fn gonfle(a: &Iv, e: f64) -> Iv {
    let w = (a.hi - a.lo).max(a.lo.abs().max(a.hi.abs()) * 1e-12).max(1e-300);
    Iv { lo: (a.lo - e * w).next_down(), hi: (a.hi + e * w).next_up() }
}
fn trop_grand(x: &[Iv], r: &Regles) -> bool {
    x.iter().any(|x| x.hi - x.lo > r.largeur_max || x.lo.abs() > r.abs_max || x.hi.abs() > r.abs_max)
}

/// Duration t ∈ h (h.lo ≥ 0). Returns (enclosure of u(t) for t ∈ h, tube E ⊇ u([0, h.hi])).
pub(crate) fn pas(c: &Champ, u0: &[Iv], h: &Iv, r: &Regles) -> Option<(Vec<Iv>, Vec<Iv>)> {
    let p = r.ordre;
    let t = Iv { lo: 0.0, hi: h.hi };
    if trop_grand(u0, r) {
        return None;
    }
    let f0 = c.f(u0)?;
    let mut e: Vec<Iv> = (0..c.n).map(|i| gonfle(&u0[i].add(&t.mul(&f0[i])), 0.5)).collect();
    let mut ok = false;
    for _ in 0..r.iter_picard {
        let fe = c.f(&e)?;
        let ne: Vec<Iv> = (0..c.n).map(|i| u0[i].add(&t.mul(&fe[i]))).collect();
        if (0..c.n).all(|i| dedans(&ne[i], &e[i])) {
            ok = true;
            break;
        }
        // widen only the overflowing components (widening the others enlarges F(E) for no reason)
        e = (0..c.n)
            .map(|i| if dedans(&ne[i], &e[i]) { e[i] } else { gonfle(&hull(&ne[i], &e[i]), r.gonfle) })
            .collect();
        if trop_grand(&e, r) {
            return None;
        }
    }
    if !ok {
        return None;
    }
    let cu = taylor(c, u0, p - 1)?;
    let ce = taylor(c, &e, p)?;
    let mut hp = pt(1.0);
    for _ in 0..p {
        hp = hp.mul(h);
    }
    let fin = (0..c.n)
        .map(|i| {
            let mut acc = Iv::zero();
            let mut hk = pt(1.0);
            for k in 0..p {
                acc = acc.add(&cu[i][k].mul(&hk));
                hk = hk.mul(h);
            }
            let f = acc.add(&ce[i][p].mul(&hp));
            // intersection with the tube (u(t) ∈ E for t ∈ [0, h.hi])
            Iv { lo: f.lo.max(e[i].lo), hi: f.hi.min(e[i].hi) }
        })
        .collect();
    Some((fin, e))
}
