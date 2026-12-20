//! Variational equation V' = DF(u)·V, V(0) = I, enclosed over one validated step for a whole box of starting points.
//!
//! Same method as `picard::step`, applied to the pair (u, V): (a) a priori enclosure W of V over the step, given the
//! tube E of u (V is linear in itself: W ⊇ I + [0, h]·A(E)·W); (b) V(h) ∈ Σ_{k<p} V_k(x, I) h^k + V_p(E, W) h^p, where
//! the V_k are Taylor coefficients of the extended field (u, V)' = (F(u), A(u)·V), computed by the sparse jet of
//! `jet::taylor_sparse` (the one Taylor core of the library). A_il = ∂_l (N_i / D_i) = (∂_l N_i · D_i − N_i · ∂_l D_i)
//! / D_i², so the extended field is rational with denominators D_i². It is built once, sparse: each V_ij component
//! has n × (monomials of the numerator of A_il) terms; a dense polynomial in n + n² variables would be useless.
//! Written on 2026-12-20 (Poincaré return in an annulus); not yet reviewed.
use super::jet::{derive, div, eval, monomials, pt, taylor_sparse, Sparse, SparseField};
use super::{Field, Rules};
use crate::arith::{Iv, Num};
use crate::poly::Poly;

/// Partial derivatives of the field and the extended field (u, V), computed once.
#[derive(Clone, Debug)]
pub(crate) struct Derivatives {
    dn: Vec<Vec<Poly<Iv>>>,
    dd: Vec<Vec<Option<Poly<Iv>>>>,
    ext: SparseField<Iv>,
}

/// Exponents padded to `m` variables.
fn lift(a: &Sparse<Iv>, m: usize) -> Sparse<Iv> {
    a.iter()
        .map(|(e, c)| {
            let mut f = e.clone();
            f.resize(m, 0);
            (f, *c)
        })
        .collect()
}

/// Product of two sparse polynomials (same number of variables).
fn smul(a: &Sparse<Iv>, b: &Sparse<Iv>) -> Sparse<Iv> {
    let mut out: Vec<(Vec<usize>, Iv)> = vec![];
    for (ea, ca) in a {
        for (eb, cb) in b {
            let e: Vec<usize> = ea.iter().zip(eb).map(|(x, y)| x + y).collect();
            let c = ca.mul(cb);
            match out.iter_mut().find(|(f, _)| *f == e) {
                Some((_, d)) => *d = d.add(&c),
                None => out.push((e, c)),
            }
        }
    }
    out
}

/// a − b (same number of variables).
fn ssub(a: &Sparse<Iv>, b: &Sparse<Iv>) -> Sparse<Iv> {
    let mut out = a.clone();
    for (e, c) in b {
        match out.iter_mut().find(|(f, _)| f == e) {
            Some((_, d)) => *d = d.sub(c),
            None => out.push((e.clone(), c.neg())),
        }
    }
    out
}

impl Derivatives {
    pub(crate) fn of(c: &Field) -> Self {
        let n = c.n;
        let dn: Vec<Vec<Poly<Iv>>> = (0..n).map(|i| (0..n).map(|k| derive(&c.num[i], k)).collect()).collect();
        let dd: Vec<Vec<Option<Poly<Iv>>>> =
            (0..n).map(|i| (0..n).map(|k| c.den[i].as_ref().map(|d| derive(d, k))).collect()).collect();
        // extended field in m = n + n² variables: x[n + l n + j] = V_lj
        let m = n + n * n;
        let base = SparseField::from_field(c);
        let mut num: Vec<Sparse<Iv>> = base.num.iter().map(|a| lift(a, m)).collect();
        let mut den: Vec<Option<Sparse<Iv>>> = base.den.iter().map(|d| d.as_ref().map(|d| lift(d, m))).collect();
        // numerator of A_il and the denominator D_i² of row i
        let a_num: Vec<Vec<Sparse<Iv>>> = (0..n)
            .map(|i| {
                (0..n)
                    .map(|l| {
                        let dnl = lift(&monomials(&dn[i][l]), m);
                        match (&den[i], &dd[i][l]) {
                            (Some(di), Some(ddl)) => ssub(&smul(&dnl, di), &smul(&num[i], &lift(&monomials(ddl), m))),
                            _ => dnl,
                        }
                    })
                    .collect()
            })
            .collect();
        let row_den: Vec<Option<Sparse<Iv>>> = den.iter().map(|d| d.as_ref().map(|d| smul(d, d))).collect();
        for i in 0..n {
            for j in 0..n {
                let mut comp: Sparse<Iv> = vec![];
                for (l, a) in a_num[i].iter().enumerate() {
                    let mut v = vec![0; m];
                    v[n + l * n + j] = 1;
                    comp.extend(smul(a, &vec![(v, pt(1.0))]));
                }
                num.push(comp);
                den.push(row_den[i].clone());
            }
        }
        Derivatives { dn, dd, ext: SparseField { n: m, num, den } }
    }

    /// A(u) = DF(u) on a box
    pub(crate) fn jacobian(&self, c: &Field, u: &[Iv]) -> Option<Vec<Vec<Iv>>> {
        (0..c.n)
            .map(|i| {
                (0..c.n)
                    .map(|k| match &c.den[i] {
                        None => Some(eval(&self.dn[i][k], u)),
                        Some(d) => {
                            let dv = eval(d, u);
                            let num = eval(&self.dn[i][k], u)
                                .mul(&dv)
                                .sub(&eval(&c.num[i], u).mul(&eval(self.dd[i][k].as_ref()?, u)));
                            div(&num, &dv.mul(&dv))
                        }
                    })
                    .collect()
            })
            .collect()
    }
}

/// Taylor coefficients V_0..V_p (v[i][j][k]) of the variational solution through (u0, v0).
pub(crate) fn taylor_v(c: &Field, der: &Derivatives, u0: &[Iv], v0: &[Vec<Iv>], p: usize) -> Option<Vec<Vec<Vec<Iv>>>> {
    let n = c.n;
    let x0: Vec<Iv> = u0.iter().copied().chain(v0.iter().flatten().copied()).collect();
    let s = taylor_sparse(&der.ext, &x0, p)?;
    Some((0..n).map(|i| (0..n).map(|j| s[n + i * n + j].clone()).collect()).collect())
}

fn identity(n: usize) -> Vec<Vec<Iv>> {
    (0..n).map(|i| (0..n).map(|j| if i == j { pt(1.0) } else { Iv::zero() }).collect()).collect()
}

fn inside(a: &Iv, b: &Iv) -> bool {
    b.lo < a.lo && a.hi < b.hi
}

fn inflated(a: &Iv, e: f64) -> Iv {
    let w = (a.hi - a.lo).max(a.lo.abs().max(a.hi.abs()) * 1e-12).max(1e-300);
    Iv { lo: (a.lo - e * w).next_down(), hi: (a.hi + e * w).next_up() }
}

/// One step for the box x and the duration h, given the tube `e` of u over [0, h.hi] (from `picard::step`).
/// Returns (J ⊇ DΦ_t(x) for t ∈ h, W ⊇ DΦ_s(x) for s ∈ [0, h.hi]).
pub(crate) fn step_v(
    c: &Field,
    der: &Derivatives,
    x: &[Iv],
    e: &[Iv],
    h: &Iv,
    r: &Rules,
) -> Option<(Vec<Vec<Iv>>, Vec<Vec<Iv>>)> {
    let n = c.n;
    let p = r.order;
    let t = Iv { lo: 0.0, hi: h.hi };
    let ae = der.jacobian(c, e)?;
    let id = identity(n);
    let image = |w: &Vec<Vec<Iv>>| -> Vec<Vec<Iv>> {
        (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        let mut s = Iv::zero();
                        for l in 0..n {
                            s = s.add(&ae[i][l].mul(&w[l][j]));
                        }
                        id[i][j].add(&t.mul(&s))
                    })
                    .collect()
            })
            .collect()
    };
    let mut w: Vec<Vec<Iv>> = image(&id).iter().map(|row| row.iter().map(|x| inflated(x, 0.5)).collect()).collect();
    let mut ok = false;
    for _ in 0..r.iter_picard {
        let nw = image(&w);
        if (0..n).all(|i| (0..n).all(|j| inside(&nw[i][j], &w[i][j]))) {
            ok = true;
            break;
        }
        w = (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        if inside(&nw[i][j], &w[i][j]) {
                            w[i][j]
                        } else {
                            let hl = Iv { lo: nw[i][j].lo.min(w[i][j].lo), hi: nw[i][j].hi.max(w[i][j].hi) };
                            inflated(&hl, r.inflate)
                        }
                    })
                    .collect()
            })
            .collect();
        if w.iter().flatten().any(|x| x.hi - x.lo > r.max_width) {
            return None;
        }
    }
    if !ok {
        return None;
    }
    let cv = taylor_v(c, der, x, &id, p - 1)?;
    let ce = taylor_v(c, der, e, &w, p)?;
    let mut hp = pt(1.0);
    for _ in 0..p {
        hp = hp.mul(h);
    }
    let j = (0..n)
        .map(|i| {
            (0..n)
                .map(|jj| {
                    let mut acc = Iv::zero();
                    let mut hk = pt(1.0);
                    for k in 0..p {
                        acc = acc.add(&cv[i][jj][k].mul(&hk));
                        hk = hk.mul(h);
                    }
                    let f = acc.add(&ce[i][jj][p].mul(&hp));
                    Iv { lo: f.lo.max(w[i][jj].lo), hi: f.hi.min(w[i][jj].hi) }
                })
                .collect()
        })
        .collect();
    Some((j, w))
}
