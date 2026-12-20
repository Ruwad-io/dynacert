//! Wrapping control (Lohner): sets of the form x = c + B·r, with B an f64 matrix and r an interval vector.
//!
//! One step of duration h (Zgliczyński's C⁰-Lohner, QR variant):
//!   Φ_h(c + B r) ⊆ Φ_h(c) + J·B·r,   J ⊇ DΦ_h(hull(c + B r))   (mean value theorem, componentwise),
//! with Φ_h(c) from `picard::step` (c is a thin box) and J from `variational::step_v`. With A = J·B, m = mid Φ_h(c)
//! and Q the orthogonal factor of mid(A) (modified Gram–Schmidt on columns, after sorting them by decreasing
//! |column|·width(r)), the new set is m + Q·r′ with
//!   r′ = (Q⁻¹ A) r + Q⁻¹ (Φ_h(c) − m),
//! where Q⁻¹ is a rigorous interval enclosure of the inverse of the stored f64 matrix Q (not Qᵀ on trust):
//! Qᵀ is an approximate inverse, R = I − Qᵀ Q is enclosed in intervals, δ = ‖R‖_∞ < 1/2 is required, and
//! Q⁻¹ = (I − R)⁻¹ Qᵀ ∈ Qᵀ ± ‖Qᵀ‖_∞ δ / (1 − δ) entrywise.
//! The rotation of the set is carried by Q, so a box is never wrapped around a rotated parallelepiped.
//! Library set aside: nalgebra (QR, inverse) would add a dependency for two loops of size n ≤ 10; its inverse is
//! not rigorous anyway, the enclosure above is still needed. Code kept short instead (REGLES-CODE §3, « simple »).
//! Written on 2026-12-20 (Poincaré return in an annulus); not yet reviewed.
use super::jet::pt;
use super::picard;
use super::variational::{step_v, Derivatives};
use super::{Field, Rules};
use crate::arith::{Iv, Num};

/// c + B·r
#[derive(Clone, Debug)]
pub(crate) struct Doubleton {
    pub c: Vec<Iv>,
    pub b: Vec<Vec<f64>>,
    pub r: Vec<Iv>,
}

pub(crate) fn mat_vec(m: &[Vec<Iv>], v: &[Iv]) -> Vec<Iv> {
    m.iter().map(|row| row.iter().zip(v).fold(Iv::zero(), |s, (a, b)| s.add(&a.mul(b)))).collect()
}
pub(crate) fn mat_mat(a: &[Vec<Iv>], b: &[Vec<Iv>]) -> Vec<Vec<Iv>> {
    let (n, k, m) = (a.len(), b.len(), b.first().map_or(0, |r| r.len()));
    (0..n).map(|i| (0..m).map(|j| (0..k).fold(Iv::zero(), |s, l| s.add(&a[i][l].mul(&b[l][j])))).collect()).collect()
}
pub(crate) fn to_iv(m: &[Vec<f64>]) -> Vec<Vec<Iv>> {
    m.iter().map(|row| row.iter().map(|x| pt(*x)).collect()).collect()
}
fn mid(x: &Iv) -> f64 {
    0.5 * (x.lo + x.hi)
}

impl Doubleton {
    pub(crate) fn box_(x: &[Iv]) -> Self {
        let n = x.len();
        let c: Vec<Iv> = x.iter().map(|v| pt(mid(v))).collect();
        let r = x.iter().zip(&c).map(|(v, m)| v.sub(m)).collect();
        let b = (0..n).map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect();
        Doubleton { c, b, r }
    }
    pub(crate) fn hull(&self) -> Vec<Iv> {
        let br = mat_vec(&to_iv(&self.b), &self.r);
        self.c.iter().zip(&br).map(|(a, b)| a.add(b)).collect()
    }
}

/// Q (columns orthonormal in f64) from the columns of m, sorted by decreasing weight.
pub(crate) fn qr_q(m: &[Vec<f64>], weight: &[f64]) -> Option<Vec<Vec<f64>>> {
    let n = m.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| weight[b].partial_cmp(&weight[a]).unwrap_or(std::cmp::Ordering::Equal));
    let mut cols: Vec<Vec<f64>> = vec![];
    for &j in &order {
        let mut v: Vec<f64> = (0..n).map(|i| m[i][j]).collect();
        for _ in 0..2 {
            for q in &cols {
                let d: f64 = q.iter().zip(&v).map(|(a, b)| a * b).sum();
                for i in 0..n {
                    v[i] -= d * q[i];
                }
            }
        }
        let nv = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if !(nv > 1e-200) || !nv.is_finite() {
            return None;
        }
        cols.push(v.iter().map(|x| x / nv).collect());
    }
    Some((0..n).map(|i| (0..n).map(|j| cols[j][i]).collect()).collect())
}

/// Rigorous enclosure of the inverse of an (almost) orthogonal f64 matrix q, or None if δ ≥ 1/2.
pub(crate) fn orthogonal_inverse(q: &[Vec<f64>]) -> Option<Vec<Vec<Iv>>> {
    let n = q.len();
    let qt: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| q[j][i]).collect()).collect();
    let rr = mat_mat(&to_iv(&qt), &to_iv(q));
    let mut delta = 0.0f64;
    for (i, row) in rr.iter().enumerate() {
        let mut s = Iv::zero();
        for (j, x) in row.iter().enumerate() {
            let e = if i == j { pt(1.0).sub(x) } else { x.neg() };
            s = s.add(&Iv { lo: 0.0, hi: e.lo.abs().max(e.hi.abs()) });
        }
        delta = delta.max(s.hi);
    }
    if delta >= 0.5 {
        return None;
    }
    let nqt = qt.iter().map(|row| row.iter().map(|x| x.abs()).sum::<f64>()).fold(0.0, f64::max);
    // ‖Qᵀ‖ δ / (1 − δ), rounded up
    let e = Iv { lo: nqt, hi: nqt }.mul(&pt(delta)).hi;
    let e = (e / (1.0 - delta).next_down()).next_up() * (1.0 + 1e-15);
    Some(
        qt.iter()
            .map(|row| row.iter().map(|x| Iv { lo: (x - e).next_down(), hi: (x + e).next_up() }).collect())
            .collect(),
    )
}

/// Result of one Lohner step.
pub(crate) struct LohnerStep {
    /// the set at the end of the step
    pub d: Doubleton,
    /// tube of u over [0, h.hi] (all starting points of the set)
    pub tube: Vec<Iv>,
    /// W ⊇ DΦ_s over the set for s ∈ [0, h.hi]
    pub w: Vec<Vec<Iv>>,
    /// Q⁻¹·J·B: derivative of the new r coordinates with respect to the old ones. The product of these matrices
    /// along the orbit carries DΦ without wrapping: DΦ_t·B₀ = B_t·Z_t, Z_t = Π (Q⁻¹ J B) (C¹-Lohner).
    pub z: Vec<Vec<Iv>>,
}

/// One Lohner step of duration h.
pub(crate) fn step(c: &Field, der: &Derivatives, d: &Doubleton, h: &Iv, r: &Rules) -> Option<LohnerStep> {
    let n = c.n;
    let x = d.hull();
    let (_, e) = picard::step(c, &x, h, r)?;
    let (yc, _) = picard::step(c, &d.c, h, r)?;
    let (j, w) = step_v(c, der, &x, &e, h, r)?;
    let a = mat_mat(&j, &to_iv(&d.b));
    let amid: Vec<Vec<f64>> = a.iter().map(|row| row.iter().map(mid).collect()).collect();
    let weight: Vec<f64> = (0..n)
        .map(|k| {
            let nc = (0..n).map(|i| amid[i][k] * amid[i][k]).sum::<f64>().sqrt();
            nc * (d.r[k].hi - d.r[k].lo)
        })
        .collect();
    let q = qr_q(&amid, &weight)?;
    let qinv = orthogonal_inverse(&q)?;
    let m: Vec<Iv> = yc.iter().map(|v| pt(mid(v))).collect();
    let rest: Vec<Iv> = yc.iter().zip(&m).map(|(a, b)| a.sub(b)).collect();
    let z = mat_mat(&qinv, &a);
    let mut rn = mat_vec(&z, &d.r);
    let rr = mat_vec(&qinv, &rest);
    for k in 0..n {
        rn[k] = rn[k].add(&rr[k]);
    }
    Some(LohnerStep { d: Doubleton { c: m, b: q, r: rn }, tube: e, w, z })
}

/// Integrate the set d over `duration` (duration.lo > 0) with `n_steps` equal steps, the last one absorbing the
/// uncertainty of the duration (as `integrate_box`). Returns (final set, tubes, DΦ·B₀ over the set if asked,
/// B₀ the matrix of d0, so DΦ itself for a box: B_N · Z_N, see `LohnerStep::z`).
pub(crate) fn integrate(
    c: &Field,
    d0: &Doubleton,
    duration: &Iv,
    n_steps: usize,
    with_dphi: bool,
    r: &Rules,
) -> Option<(Doubleton, Vec<(Vec<Iv>, Iv)>, Option<Vec<Vec<Iv>>>)> {
    let der = Derivatives::of(c);
    let h = (duration.lo / n_steps as f64).next_down();
    let mut d = d0.clone();
    let mut tubes = vec![];
    let mut dphi: Option<Vec<Vec<Iv>>> = None;
    for k in 0..n_steps {
        let hk = if k + 1 < n_steps { pt(h) } else { duration.sub(&pt(h).mul(&pt((n_steps - 1) as f64))) };
        if hk.lo < 0.0 {
            return None;
        }
        let p = step(c, &der, &d, &hk, r)?;
        tubes.push((p.tube, hk));
        if with_dphi {
            dphi = Some(match dphi {
                None => p.z,
                Some(zz) => mat_mat(&p.z, &zz),
            });
        }
        d = p.d;
    }
    let dphi = dphi.map(|z| mat_mat(&to_iv(&d.b), &z));
    Some((d, tubes, dphi))
}

/// Rigorous enclosure of the inverse of every matrix of the interval matrix m (Neumann series around an
/// approximate inverse Y of mid(m): R = I − Y m, δ = ‖R‖_∞ < 1/2, m⁻¹ = (I − R)⁻¹ Y ∈ Y ± ‖Y‖ δ / (1 − δ)).
pub(crate) fn iv_inverse(m: &[Vec<Iv>]) -> Option<Vec<Vec<Iv>>> {
    let n = m.len();
    let mm: Vec<Vec<f64>> = m.iter().map(|row| row.iter().map(mid).collect()).collect();
    let y = crate::witness::float_inverse(&mm)?;
    let ym = mat_mat(&to_iv(&y), m);
    let mut delta = 0.0f64;
    for (i, row) in ym.iter().enumerate() {
        let mut s = Iv::zero();
        for (j, x) in row.iter().enumerate() {
            let e = if i == j { pt(1.0).sub(x) } else { x.neg() };
            s = s.add(&Iv { lo: 0.0, hi: e.lo.abs().max(e.hi.abs()) });
        }
        delta = delta.max(s.hi);
    }
    if delta >= 0.5 || n == 0 {
        return None;
    }
    let ny = y.iter().map(|row| row.iter().map(|x| x.abs()).sum::<f64>()).fold(0.0, f64::max);
    let e = Iv { lo: ny, hi: ny }.mul(&pt(delta)).hi;
    let e = (e / (1.0 - delta).next_down()).next_up() * (1.0 + 1e-15);
    Some(
        y.iter()
            .map(|row| row.iter().map(|x| Iv { lo: (x - e).next_down(), hi: (x + e).next_up() }).collect())
            .collect(),
    )
}
