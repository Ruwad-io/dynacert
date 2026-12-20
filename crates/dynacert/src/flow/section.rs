//! First return to a hyperplane, in any dimension, and certified count of the fixed points of the return map.
//!
//! **Return.** Hyperplane H = {x : a·(x − p0) = 0} (a, p0 exact f64, so H is an exact real hyperplane), crossed in the
//! direction a·F > 0. g(x) = a·(x − p0). The set leaves H (departure phase: every tube that meets H must have
//! a·F > 0, so g increases strictly and its only zero is the start), then the first step whose tube meets H with
//! a·F(E) > 0 and g < 0 at its start gives the crossing. On that step, for every point of the set:
//!   g(x(t_k + τ)) = g(x_k) + τ·S(ξ), S = a·F, ξ ∈ E   ⇒   τ ∈ −g(X_k) / S(E);
//! τ.hi ≤ h proves a crossing inside the step (unique: g is strictly increasing), τ.lo > h proves none. The crossing
//! point is enclosed along the flow, which keeps the correlations of the Lohner set X_k = c + B r:
//!   x*_i = x_{k,i} + ∫ F_i ∈ c_i − ρ_i g(c) + Σ_j (B_ij − ρ_i (aᵀB)_j) r_j,   ρ_i = F_i(E) / S(E).
//! Derivative: DP = (I − F(x*) aᵀ / (a·F(x*))) · DΦ_T, with DΦ_T·B₀ ∈ W_k · B_k · Z_k (C¹-Lohner, `lohner::LohnerStep`).
//!
//! **Count.** A `Section` adds a chart s ↦ p0 + V s of H (V: n × k, columns spanning a⊥ ∩ state directions) and
//! parameter coordinates q (state variables with zero derivative, so their correlation is carried by Lohner and the
//! parameter box never acts as noise). Displacement F(s; q) = s′ − s, s′ = (VᵀV)⁻¹ Vᵀ (P(x0(s, q)) − p0). The
//! count on an s-box S × parameter box Q uses only the kernel judge `witness::krawczyk_test` (TJ-2 c): for every q ∈ Q,
//! a piece B is empty (0 ∉ F_i(B × Q) for some i, or K(B) ∩ B = ∅) or holds exactly one zero (K(B) ⊂ int B, the
//! zero then lies in int B, so two pieces never share it); otherwise B is split. If S is not resolved for Q, Q is
//! split and the bound is the maximum over the parts. A simple zero excludes the multiplier +1.
//! In higher dimensions this alone does not exclude other unit-modulus multipliers.
//! Not proved here (attribution lemma, THEORIE-RZ §II.3): that every periodic orbit of the zone crosses the
//! section piece S, and only once. The caller proves it (planar annulus: no equilibrium in it, section joining the
//! two boundaries, transverse along its whole length) and lists it in `hypotheses` otherwise.
//! Written on 2026-12-20 (Poincaré return in an annulus); not yet reviewed.
use super::jet::pt;
use super::lohner::{self, iv_inverse, mat_mat, mat_vec, to_iv, Doubleton};
use super::variational::Derivatives;
use super::{without_panic, Enclosure, Field, Issue, Rules, Set};
use crate::arith::{Iv, Num};
use crate::witness::{float_inverse, krawczyk_test, IvGrad, System};
use rug::Rational;

/// a·(x − p0) = 0, crossed with a·F > 0.
#[derive(Clone, Debug)]
pub struct Hyperplane {
    pub a: Vec<f64>,
    pub p0: Vec<f64>,
}

impl Hyperplane {
    fn g(&self, x: &[Iv]) -> Iv {
        self.a.iter().zip(x).zip(&self.p0).fold(Iv::zero(), |s, ((a, x), p)| s.add(&pt(*a).mul(&x.sub(&pt(*p)))))
    }
    fn s(&self, f: &[Iv]) -> Iv {
        self.a.iter().zip(f).fold(Iv::zero(), |s, (a, f)| s.add(&pt(*a).mul(f)))
    }
}

/// Where the integration of a set ends.
enum End {
    Crossing(Crossing),
    /// every orbit of the set certainly leaves the zone N (a tube where some g_i < 0) before returning
    Exit,
}

/// Optional target piece Σ of H and zone N (see the module comment).
#[derive(Default)]
struct Constraints<'a> {
    /// Some(true): the crossing box is certainly in Σ; Some(false): certainly out; None: undecided
    target: Option<&'a dyn Fn(&[Iv]) -> Option<bool>>,
    /// N = {g_i ≥ 0 for all i}
    zone: &'a [crate::poly::Poly<Iv>],
}

struct Crossing {
    x: Vec<Iv>,
    time: Iv,
    /// DP · B₀
    dp: Vec<Vec<Iv>>,
    tubes: Vec<(Vec<Iv>, Iv)>,
}

fn contains0(x: &Iv) -> bool {
    x.lo <= 0.0 && 0.0 <= x.hi
}

#[allow(clippy::too_many_arguments)]
fn raw_return(
    c: &Field,
    der: &Derivatives,
    d0: &Doubleton,
    h_: &Hyperplane,
    k: &Constraints,
    tmax: f64,
    h: f64,
    r: &Rules,
) -> Option<End> {
    let n = c.n;
    let hh = pt(h);
    let mut d = d0.clone();
    let mut t = Iv::zero();
    let mut z: Option<Vec<Vec<Iv>>> = None;
    // a set entirely before H (g < 0) has nothing to leave: its first crossing is the first hit (a chain of
    // sections); a set on H leaves it first (return to the same section)
    let mut left = h_.g(&d0.hull()).hi < 0.0;
    let mut tubes = vec![];
    loop {
        if t.lo > tmax {
            return None;
        }
        let p = lohner::step(c, der, &d, &hh, r)?;
        if k.zone.iter().any(|gi| super::jet::eval(gi, &p.tube).hi < 0.0) {
            return Some(End::Exit);
        }
        let g = h_.g(&p.tube);
        let sv = h_.s(&c.f(&p.tube)?);
        let advance = |d: &mut Doubleton, t: &mut Iv, z: &mut Option<Vec<Vec<Iv>>>, p: lohner::LohnerStep| {
            *z = Some(match z.take() {
                None => p.z,
                Some(zz) => mat_mat(&p.z, &zz),
            });
            *d = p.d;
            *t = t.add(&hh);
        };
        if !left {
            if contains0(&g) && !(sv.lo > 0.0) {
                return None;
            }
            tubes.push((p.tube.clone(), hh));
            let gend = h_.g(&p.d.hull());
            advance(&mut d, &mut t, &mut z, p);
            if gend.lo > 0.0 {
                left = true;
            }
            continue;
        }
        if !contains0(&g) || sv.hi < 0.0 {
            tubes.push((p.tube.clone(), hh));
            advance(&mut d, &mut t, &mut z, p);
            continue;
        }
        if !(sv.lo > 0.0) {
            return None;
        }
        // g(X_k) in the Lohner form (a·(c − p0)) + (aᵀB) r
        let gform = |d: &Doubleton| -> Iv {
            let ab = (0..n).map(|j| (0..n).fold(Iv::zero(), |s, i| s.add(&pt(h_.a[i]).mul(&pt(d.b[i][j])))));
            ab.zip(&d.r).fold(h_.g(&d.c), |s, (a, r)| s.add(&a.mul(r)))
        };
        let gk = gform(&d);
        if gk.lo > 0.0 {
            tubes.push((p.tube.clone(), hh));
            advance(&mut d, &mut t, &mut z, p);
            continue;
        }
        if gk.hi >= 0.0 {
            return None;
        }
        let tau = super::jet::div(&gk.neg(), &sv)?;
        let pre = if tau.lo <= h { pre_advance(c, der, h_, &d, &z, t, &sv, &tau, h, k, r) } else { None };
        if let Some(PreAdvance::Exit) = pre {
            return Some(End::Exit);
        }
        if pre.is_none() && gform(&p.d).hi < 0.0 {
            // every point is still before H at the end of the step (the crossing estimate on the whole tube was
            // only loose): take the step
            tubes.push((p.tube.clone(), hh));
            advance(&mut d, &mut t, &mut z, p);
            continue;
        }
        if pre.is_none() && tau.lo > h {
            tubes.push((p.tube.clone(), hh));
            advance(&mut d, &mut t, &mut z, p);
            continue;
        }
        if pre.is_none() && tau.hi > h && tau.lo > 0.0 && tau.hi - tau.lo < h {
            // a short set whose crossing straddles the end of the step: advance by τ.lo < h (before every
            // crossing) so that the whole crossing falls inside the next step; projecting over two steps would
            // pay the width of the step in every point.
            if let Some(p0) = lohner::step(c, der, &d, &pt(tau.lo), r) {
                if k.zone.iter().any(|gi| super::jet::eval(gi, &p0.tube).hi < 0.0) {
                    return Some(End::Exit);
                }
                tubes.push((p0.tube.clone(), pt(tau.lo)));
                z = Some(match z.take() {
                    None => p0.z,
                    Some(zz) => mat_mat(&p0.z, &zz),
                });
                d = p0.d;
                t = t.add(&pt(tau.lo));
                continue;
            }
        }
        if pre.is_none() && tau.hi > h {
            // the set crosses over several steps (it is long along the flow): integrate on until the whole set is
            // past H, and apply the same mean-value projection from the start of the first step, with the hull E
            // of the tubes; the orbit of every point from there to its crossing stays in E.
            let (d1, t1) = (d.clone(), t);
            let mut e = p.tube.clone();
            let mut ders = vec![(p.w.clone(), d.b.clone(), z.clone())];
            let mut step_tubes = vec![p.tube.clone()];
            let mut zz = Some(match z.clone() {
                None => p.z.clone(),
                Some(z0) => mat_mat(&p.z, &z0),
            });
            let mut dd = p.d;
            while !(gform(&dd).lo > 0.0) {
                if step_tubes.len() >= r.crossing_steps {
                    return None;
                }
                let q = lohner::step(c, der, &dd, &hh, r)?;
                if k.zone.iter().any(|gi| super::jet::eval(gi, &q.tube).hi < 0.0) {
                    return Some(End::Exit);
                }
                e = e.iter().zip(&q.tube).map(|(a, b)| Iv { lo: a.lo.min(b.lo), hi: a.hi.max(b.hi) }).collect();
                ders.push((q.w.clone(), dd.b.clone(), zz.clone()));
                step_tubes.push(q.tube.clone());
                zz = Some(match zz {
                    None => q.z,
                    Some(z0) => mat_mat(&q.z, &z0),
                });
                dd = q.d;
            }
            let se = h_.s(&c.f(&e)?);
            if !(se.lo > 0.0) {
                return None;
            }
            // a·F > 0 on E: g increases along every orbit in E, so each point crosses once; all points are before H
            // at the start and past it at the end, so the crossing time is also in [0, window]
            let tau = super::jet::div(&gk.neg(), &se)?;
            let window = hh.mul(&pt(step_tubes.len() as f64));
            let tau = Iv { lo: tau.lo.max(0.0), hi: tau.hi.min(window.hi) };
            let x = project(c, h_, &d1, &e, &se)?;
            for tb in step_tubes {
                tubes.push((tb, hh));
            }
            if let Some(in_target) = k.target {
                match in_target(&x) {
                    Some(true) => {}
                    Some(false) => {
                        d = dd;
                        z = zz;
                        t = t1.add(&window);
                        continue;
                    }
                    None => return None,
                }
            }
            // DΦ over the crossing window: the hull over the steps j of W_j · B_j · Z_j
            let mut dphi: Option<Vec<Vec<Iv>>> = None;
            for (w, b, zj) in &ders {
                let bz = match zj {
                    None => to_iv(b),
                    Some(zj) => mat_mat(&to_iv(b), zj),
                };
                let m = mat_mat(w, &bz);
                dphi = Some(match dphi {
                    None => m,
                    Some(a) => a
                        .iter()
                        .zip(&m)
                        .map(|(ra, rm)| {
                            ra.iter().zip(rm).map(|(x, y)| Iv { lo: x.lo.min(y.lo), hi: x.hi.max(y.hi) }).collect()
                        })
                        .collect(),
                });
            }
            let dp = project_d(c, h_, &x, &dphi?)?;
            return Some(End::Crossing(Crossing { x, time: t1.add(&tau), dp, tubes }));
        }
        // Refinement: advance by τ.lo (before every crossing), then redo the mean-value step on a much shorter
        // tube; the excess ρ-width × |g| shrinks geometrically, down to the width of the set itself.
        // A successful pre-advance can place the last crossing *after* h. Keep both
        // validated tubes, even when later refinements tighten the endpoint.
        let (mut dc, mut zc, mut tc, mut ec, mut svc, mut tauc, mut wc, prefix) = match pre {
            Some(PreAdvance::At { d, z, t, tube, s, tau, w, prefix }) => (*d, z, t, tube, s, tau, w, Some(prefix)),
            _ => (d.clone(), z.clone(), t, p.tube.clone(), sv, tau, p.w.clone(), None),
        };
        let final_tube = (ec.clone(), Iv { lo: 0.0, hi: tauc.hi });
        for _ in 0..r.refinements {
            let t0 = tauc.lo;
            if !(t0 > 0.0) {
                break;
            }
            let Some(p0) = lohner::step(c, der, &dc, &pt(t0), r) else { break };
            let h2 = ((tauc.hi - t0) * 1.25).next_up().max(f64::MIN_POSITIVE);
            let Some(p2) = lohner::step(c, der, &p0.d, &pt(h2), r) else { break };
            let s2 = h_.s(&c.f(&p2.tube)?);
            let g2 = gform(&p0.d);
            if !(s2.lo > 0.0) || !(g2.hi < 0.0) {
                break;
            }
            let Some(tau2) = super::jet::div(&g2.neg(), &s2) else { break };
            if tau2.hi > h2 {
                break;
            }
            zc = Some(match zc {
                None => p0.z,
                Some(zz) => mat_mat(&p0.z, &zz),
            });
            tc = tc.add(&pt(t0));
            dc = p0.d;
            ec = p2.tube;
            svc = s2;
            tauc = tau2;
            wc = p2.w;
            if tauc.hi - tauc.lo <= 1e-15 * (1.0 + tc.hi) {
                break;
            }
        }
        let x = project(c, h_, &dc, &ec, &svc)?;
        if let Some(in_target) = k.target {
            match in_target(&x) {
                Some(true) => {}
                Some(false) => {
                    // crossing of H outside Σ: not a return, go on
                    tubes.push((p.tube.clone(), hh));
                    advance(&mut d, &mut t, &mut z, p);
                    continue;
                }
                None => return None,
            }
        }
        if let Some(prefix) = prefix {
            tubes.push(prefix);
        }
        tubes.push(final_tube);
        // DΦ_T · B₀ ∈ W · B_k · Z_k
        let bz = match &zc {
            None => to_iv(&dc.b),
            Some(zz) => mat_mat(&to_iv(&dc.b), zz),
        };
        let dphi = mat_mat(&wc, &bz);
        let dp = project_d(c, h_, &x, &dphi)?;
        return Some(End::Crossing(Crossing { x, time: tc.add(&tauc), dp, tubes }));
    }
}

/// Outcome of `pre_advance`.
enum PreAdvance {
    /// the set advanced by t_a, all its points still before H, and a short step of the set whose tube crosses H
    At {
        d: Box<Doubleton>,
        z: Option<Vec<Vec<Iv>>>,
        t: Iv,
        prefix: (Vec<Iv>, Iv),
        tube: Vec<Iv>,
        s: Iv,
        tau: Iv,
        w: Vec<Vec<Iv>>,
    },
    Exit,
}

/// Pre-advance to the centre's crossing time: Newton on the Taylor polynomial of the centre (search layer), then the
/// set is advanced by t_a = t_c − δ (δ = margin × the set's own crossing spread |g(X)| / S, every point checked to be
/// still before H) and one short Lohner step of length window × δ must contain the whole crossing (τ ⊂ [0, step]).
/// A short final step gives a tight S, hence a tight projection. Without it, S(E) on a whole step can be several
/// times wider than S itself (slow phases of a stiff field), and then τ is wide and the projection pays the width of
/// the step. Returns None when a check fails (the caller then uses the step-sized crossing).
#[allow(clippy::too_many_arguments)]
fn pre_advance(
    c: &Field,
    der: &Derivatives,
    h_: &Hyperplane,
    d: &Doubleton,
    z: &Option<Vec<Vec<Iv>>>,
    t: Iv,
    sv: &Iv,
    tau: &Iv,
    h: f64,
    k: &Constraints,
    r: &Rules,
) -> Option<PreAdvance> {
    let n = c.n;
    let mid = |x: &Iv| 0.5 * (x.lo + x.hi);
    let gform = |d: &Doubleton| -> Iv {
        let ab = (0..n).map(|j| (0..n).fold(Iv::zero(), |s, i| s.add(&pt(h_.a[i]).mul(&pt(d.b[i][j])))));
        ab.zip(&d.r).fold(h_.g(&d.c), |s, (a, r)| s.add(&a.mul(r)))
    };
    let cm: Vec<Iv> = d.c.iter().map(|x| pt(mid(x))).collect();
    let jt = super::jet::taylor(c, &cm, r.order)?;
    let gp: Vec<f64> = (0..=r.order)
        .map(|kk| {
            let base = if kk == 0 { -(0..n).map(|i| h_.a[i] * h_.p0[i]).sum::<f64>() } else { 0.0 };
            base + (0..n).map(|i| h_.a[i] * mid(&jt[i][kk])).sum::<f64>()
        })
        .collect();
    let (mut tn, mut ok) = (mid(tau).min(h), false);
    for _ in 0..r.newton_iterations {
        let (mut gv, mut dg) = (0.0, 0.0);
        for kk in (0..=r.order).rev() {
            dg = dg * tn + gv;
            gv = gv * tn + gp[kk];
        }
        if !(dg > 0.0) {
            return None;
        }
        let step = gv / dg;
        tn -= step;
        if step.abs() <= 1e-15 * (1.0 + tn.abs()) {
            ok = true;
            break;
        }
    }
    if !ok || !(tn > 0.0 && tn <= tau.hi.max(h)) {
        return None;
    }
    let gk = gform(d);
    let delta = r.centre_margin * (gk.hi - gk.lo) / mid(sv).abs().max(f64::MIN_POSITIVE) + 1e-12 * (1.0 + t.hi);
    let ta = tn - delta;
    if !(ta > 0.0) {
        return None;
    }
    let p0 = lohner::step(c, der, d, &pt(ta), r)?;
    // On [0,h] positivity is already proved by raw_return. A longer advance needs
    // its own monotonicity check: a negative endpoint alone cannot rule out recrossings.
    if ta > h && !(h_.s(&c.f(&p0.tube)?).lo > 0.0) {
        return None;
    }
    if k.zone.iter().any(|gi| super::jet::eval(gi, &p0.tube).hi < 0.0) {
        return Some(PreAdvance::Exit);
    }
    let ga = gform(&p0.d);
    if !(ga.hi < 0.0) {
        return None;
    }
    let h2 = r.centre_window * delta;
    let p2 = lohner::step(c, der, &p0.d, &pt(h2), r)?;
    if k.zone.iter().any(|gi| super::jet::eval(gi, &p2.tube).hi < 0.0) {
        return Some(PreAdvance::Exit);
    }
    let s2 = h_.s(&c.f(&p2.tube)?);
    if !(s2.lo > 0.0) {
        return None;
    }
    let tau2 = super::jet::div(&ga.neg(), &s2)?;
    if !(tau2.hi <= h2) {
        return None;
    }
    let z2 = Some(match z {
        None => p0.z,
        Some(zz) => mat_mat(&p0.z, zz),
    });
    Some(PreAdvance::At {
        d: Box::new(p0.d),
        z: z2,
        t: t.add(&pt(ta)),
        prefix: (p0.tube, pt(ta)),
        tube: p2.tube,
        s: s2,
        tau: tau2,
        w: p2.w,
    })
}

/// Mean-value projection along the flow onto H of the Lohner set d, when the orbit of every point of d up to its
/// crossing stays in E and a·F > 0 on E (S(E) = sv): x* ∈ c − ρ g(c) + Σ_j (B_ij − ρ_i (aᵀB)_j) r_j, ρ = F(E)/S(E),
/// intersected with E.
fn project(c: &Field, h_: &Hyperplane, dc: &Doubleton, ec: &[Iv], svc: &Iv) -> Option<Vec<Iv>> {
    let n = c.n;
    let gcc = h_.g(&dc.c);
    let abc: Vec<Iv> =
        (0..n).map(|j| (0..n).fold(Iv::zero(), |s, i| s.add(&pt(h_.a[i]).mul(&pt(dc.b[i][j]))))).collect();
    let fe = c.f(ec)?;
    let rho: Vec<Iv> = fe.iter().map(|f| super::jet::div(f, svc)).collect::<Option<_>>()?;
    Some(
        (0..n)
            .map(|i| {
                let mut v = dc.c[i].sub(&rho[i].mul(&gcc));
                for j in 0..n {
                    v = v.add(&pt(dc.b[i][j]).sub(&rho[i].mul(&abc[j])).mul(&dc.r[j]));
                }
                Iv { lo: v.lo.max(ec[i].lo), hi: v.hi.min(ec[i].hi) }
            })
            .collect(),
    )
}

/// First hit of the hyperplane by the set x0 (on H: first return; entirely before H: first crossing), as a Lohner
/// set on H (`Set::Doubleton`, centre point + Q·r), the box of the crossing points and the time. C¹ form (THEORIE-HH,
/// HH-S′): P(m + B·R) ⊂ [P(m)] + ([DP]·B)·R with m the centre, [DP] the first-passage derivative over the set, then
/// a Lohner QR rearrangement. The set is thus never measured long along the flow: in a chain of hits its spread along
/// the orbit exists within one passage only, and the error per passage is quadratic in the size of the set.
pub fn hit(c: &Field, x0: &Set, h_: &Hyperplane, tmax: &Iv) -> Issue<(Set, Vec<Iv>, Iv)> {
    let r = Rules::standard();
    let d0 = match x0 {
        Set::BoxDomain(x) => Doubleton::box_(x),
        Set::Doubleton { center, b, r } => Doubleton { c: center.clone(), b: b.clone(), r: r.clone() },
    };
    let der = Derivatives::of(c);
    let fail = || Issue::NotConcluded("hit not concluded: no transverse crossing proved before tmax".into());
    let k = Constraints::default();
    // [P(m)]: the centre alone (a box if the centre is not a point)
    let pm = match crossing(c, &der, &Doubleton::box_(&d0.c), h_, &k, tmax.hi, &r) {
        Some(End::Crossing(p)) => p.x,
        _ => return fail(),
    };
    // [DP]·B over the set, its C⁰ box and its time
    let (a, x, time) = match crossing(c, &der, &d0, h_, &k, tmax.hi, &r) {
        Some(End::Crossing(p)) => (p.dp, p.x, p.time),
        _ => return fail(),
    };
    let n = c.n;
    let amid: Vec<Vec<f64>> = a.iter().map(|row| row.iter().map(mid).collect()).collect();
    let weight: Vec<f64> = (0..n)
        .map(|k| {
            let nc = (0..n).map(|i| amid[i][k] * amid[i][k]).sum::<f64>().sqrt();
            nc * (d0.r[k].hi - d0.r[k].lo)
        })
        .collect();
    let set = (|| {
        let q = lohner::qr_q(&amid, &weight)?;
        let qinv = lohner::orthogonal_inverse(&q)?;
        let m: Vec<Iv> = pm.iter().map(|v| pt(mid(v))).collect();
        let rest: Vec<Iv> = pm.iter().zip(&m).map(|(a, b)| a.sub(b)).collect();
        let mut rn = mat_vec(&mat_mat(&qinv, &a), &d0.r);
        let rr = mat_vec(&qinv, &rest);
        for k in 0..n {
            rn[k] = rn[k].add(&rr[k]);
        }
        Some(Doubleton { c: m, b: q, r: rn })
    })();
    match set {
        Some(set) => {
            // the C¹ image and the C⁰ box both contain P(x0): keep their intersection as the box
            let hull = set.hull();
            let xb: Vec<Iv> = x.iter().zip(&hull).map(|(a, b)| Iv { lo: a.lo.max(b.lo), hi: a.hi.min(b.hi) }).collect();
            Issue::Proved((Set::Doubleton { center: set.c, b: set.b, r: set.r }, xb, time))
        }
        None => fail(),
    }
}

/// DP = (I − F aᵀ / (a·F)) DΦ at the crossing point x.
fn project_d(c: &Field, h_: &Hyperplane, x: &[Iv], dphi: &[Vec<Iv>]) -> Option<Vec<Vec<Iv>>> {
    let n = c.n;
    let fx = c.f(x)?;
    let sx = h_.s(&fx);
    let rx: Vec<Iv> = fx.iter().map(|f| super::jet::div(f, &sx)).collect::<Option<_>>()?;
    let proj: Vec<Vec<Iv>> = (0..n)
        .map(|i| (0..n).map(|l| (if i == l { pt(1.0) } else { Iv::zero() }).sub(&rx[i].mul(&pt(h_.a[l])))).collect())
        .collect();
    Some(mat_mat(&proj, dphi))
}

fn crossing(
    c: &Field,
    der: &Derivatives,
    d0: &Doubleton,
    h_: &Hyperplane,
    k: &Constraints,
    tmax: f64,
    r: &Rules,
) -> Option<End> {
    let mut h = r.max_step;
    // few retries: a set too wide for one crossing step fails at every h, and the count splits it instead
    for _ in 0..r.crossing_tries {
        match without_panic(|| raw_return(c, der, d0, h_, k, tmax, h, r)) {
            // The budget check at the start of a step does not bound its endpoint.
            Some(End::Crossing(p)) if p.time.hi <= tmax => return Some(End::Crossing(p)),
            Some(End::Exit) => return Some(End::Exit),
            _ => {}
        }
        h *= 0.5;
    }
    None
}

/// Public API: first return of the set x0 to the hyperplane, with certified upper time bound ≤ tmax.hi.
/// `Enclosure::end_` is the box of the
/// crossing points, `Enclosure::dphi` is DP·B₀ (B₀ = I for a box: DP itself, as an n × n map of the ambient space; on a
/// vector tangent to H it is the derivative of the return map). The second value encloses the time of flight.
pub fn first_return(c: &Field, x0: &Set, h_: &Hyperplane, tmax: &Iv) -> Issue<(Enclosure, Iv)> {
    let r = Rules::standard();
    let d0 = match x0 {
        Set::BoxDomain(x) => Doubleton::box_(x),
        Set::Doubleton { center, b, r } => Doubleton { c: center.clone(), b: b.clone(), r: r.clone() },
    };
    let der = Derivatives::of(c);
    match crossing(c, &der, &d0, h_, &Constraints::default(), tmax.hi, &r) {
        Some(End::Crossing(p)) => {
            Issue::Proved((Enclosure { end_: Set::BoxDomain(p.x), tubes: p.tubes, dphi: Some(p.dp) }, p.time))
        }
        _ => Issue::NotConcluded("first return not concluded: no transverse crossing proved before tmax".into()),
    }
}

/// A chart of the section, the counting piece, the zone and the parameter coordinates (module comment).
#[derive(Clone, Debug)]
pub struct Section {
    pub plane: Hyperplane,
    /// n × k, columns spanning a⊥ within the state directions (zero on parameter coordinates)
    pub v: Vec<Vec<f64>>,
    /// indices of the parameter coordinates (zero field components)
    pub parameters: Vec<usize>,
    /// zone N = {g_i ≥ 0}: polynomials in the n state variables (parameters included); empty: N = ℝⁿ
    pub zone: Vec<crate::poly::Poly<Iv>>,
    /// the section piece Σ in chart coordinates (target of the return), with a·F > 0 on Σ × Q (checked by
    /// `count`); the counted box S must lie inside. A periodic orbit meets a transverse Σ at most once in the
    /// plane (RP-A2), so a first return to Σ that lands away from s proves that s is on no such orbit.
    pub piece: Vec<Iv>,
}

/// Exact checks on the section data: a·V = 0, a and V zero on parameters, number of columns. Rationals.
fn exact_section(s: &Section, n: usize) -> Result<(), String> {
    let q = |x: f64| Rational::from_f64(x).ok_or("not finite");
    let k = s.v.first().map_or(0, |r| r.len());
    if s.plane.a.len() != n || s.plane.p0.len() != n || s.v.len() != n {
        return Err("dimensions of the section".into());
    }
    for j in 0..k {
        let mut acc = Rational::new();
        for i in 0..n {
            acc += q(s.plane.a[i])? * q(s.v[i][j])?;
        }
        if acc != 0 {
            return Err(format!("a·V ≠ 0 exactement (colonne {j})"));
        }
    }
    for &p in &s.parameters {
        if s.plane.a[p] != 0.0 || s.v[p].iter().any(|x| *x != 0.0) {
            return Err("the section depends on a parameter".into());
        }
    }
    if k + 1 + s.parameters.len() != n {
        return Err("V must have n − 1 − (number of parameters) columns".into());
    }
    Ok(())
}

/// Value of the displacement on a box of s (for the fixed parameter box of a `Displacement`).
#[derive(Clone, Debug)]
enum Eval {
    /// F(B), ∂F/∂s(B), ∂F/∂q(B) (k × m)
    Val(Vec<Iv>, Vec<Vec<Iv>>, Vec<Vec<Iv>>),
    /// every orbit from B leaves N before returning to Σ: no zero of the class in B
    Exit,
    Failure,
}

/// The displacement F(s; Q) = s′ − s for a fixed parameter box Q (witness::System), first return to Σ.
pub struct Displacement<'a> {
    field: &'a Field,
    der: &'a Derivatives,
    sec: &'a Section,
    s: Vec<Iv>,
    gi: Vec<Vec<Iv>>,
    q: Vec<Iv>,
    tmax: f64,
    rules: Rules,
    memo: std::sync::Mutex<std::collections::HashMap<Vec<u64>, Eval>>,
}

impl Displacement<'_> {
    fn coord(&self, x: &[Iv]) -> Vec<Iv> {
        let n = self.field.n;
        let k = self.s.len();
        let vt: Vec<Vec<Iv>> = (0..k).map(|j| (0..n).map(|i| pt(self.sec.v[i][j])).collect()).collect();
        let dx: Vec<Iv> = x.iter().zip(&self.sec.plane.p0).map(|(x, p)| x.sub(&pt(*p))).collect();
        mat_vec(&mat_mat(&self.gi, &vt), &dx)
    }

    fn compute(&self, s: &[Iv]) -> Eval {
        let key: Vec<u64> = s.iter().flat_map(|x| [x.lo.to_bits(), x.hi.to_bits()]).collect();
        if let Some(e) = self.memo.lock().unwrap().get(&key) {
            return e.clone();
        }
        let mut e = self.compute_raw(s);
        // mean-value form: F(B) ⊆ F(m) + J(B)·(B − m). The direct F = s′ − s pays the width of B twice, while
        // F varies little when P is close to the identity (weak cycles): this form removes that dependency.
        if let Eval::Val(f, j, ..) = &mut e {
            if s.iter().any(|x| x.hi > x.lo) {
                let m: Vec<Iv> = s.iter().map(|x| pt(mid(x))).collect();
                if let Eval::Val(fm, ..) = self.compute(&m) {
                    for i in 0..f.len() {
                        let mut v = fm[i];
                        for l in 0..s.len() {
                            v = v.add(&j[i][l].mul(&s[l].sub(&m[l])));
                        }
                        f[i] = Iv { lo: f[i].lo.max(v.lo), hi: f[i].hi.min(v.hi) };
                    }
                }
            }
        }
        self.memo.lock().unwrap().insert(key, e.clone());
        e
    }

    fn compute_raw(&self, s: &[Iv]) -> Eval {
        let n = self.field.n;
        let k = s.len();
        let p = &self.sec.parameters;
        // B₀ = [V | a | e_params], r = (s − mid s, 0, q − mid q)
        let mut b = vec![vec![0.0; n]; n];
        for i in 0..n {
            b[i][..k].copy_from_slice(&self.sec.v[i][..k]);
            b[i][k] = self.sec.plane.a[i];
        }
        for (l, &pi) in p.iter().enumerate() {
            b[pi][k + 1 + l] = 1.0;
        }
        let ms: Vec<f64> = s.iter().map(|x| 0.5 * (x.lo + x.hi)).collect();
        let mq: Vec<f64> = self.q.iter().map(|x| 0.5 * (x.lo + x.hi)).collect();
        let mut c: Vec<Iv> = self.sec.plane.p0.iter().map(|x| pt(*x)).collect();
        for i in 0..n {
            for j in 0..k {
                c[i] = c[i].add(&pt(self.sec.v[i][j]).mul(&pt(ms[j])));
            }
        }
        for (l, &pi) in p.iter().enumerate() {
            c[pi] = c[pi].add(&pt(mq[l]));
        }
        let mut r = vec![Iv::zero(); n];
        for j in 0..k {
            r[j] = s[j].sub(&pt(ms[j]));
        }
        for l in 0..p.len() {
            r[k + 1 + l] = self.q[l].sub(&pt(mq[l]));
        }
        let d0 = Doubleton { c, b, r };
        let in_target = |x: &[Iv]| -> Option<bool> {
            let sp = self.coord(x);
            if sp.iter().zip(&self.sec.piece).all(|(a, b)| b.lo <= a.lo && a.hi <= b.hi) {
                Some(true)
            } else if sp.iter().zip(&self.sec.piece).any(|(a, b)| a.hi < b.lo || a.lo > b.hi) {
                Some(false)
            } else {
                None
            }
        };
        let ctr = Constraints { target: Some(&in_target), zone: &self.sec.zone };
        let step = match crossing(self.field, self.der, &d0, &self.sec.plane, &ctr, self.tmax, &self.rules) {
            Some(End::Crossing(p)) => p,
            Some(End::Exit) => return Eval::Exit,
            None => return Eval::Failure,
        };
        // s′ = Gi Vᵀ (x* − p0); ∂s′/∂s = Gi Vᵀ (DP·B₀)[:, 0..k]
        let sp = self.coord(&step.x);
        let vt: Vec<Vec<Iv>> = (0..k).map(|j| (0..n).map(|i| pt(self.sec.v[i][j])).collect()).collect();
        let gvt = mat_mat(&self.gi, &vt);
        let dps: Vec<Vec<Iv>> = step.dp.iter().map(|row| row[..k].to_vec()).collect();
        let jac = mat_mat(&gvt, &dps);
        let f = (0..k).map(|i| sp[i].sub(&s[i])).collect();
        let j = (0..k)
            .map(|i| (0..k).map(|l| if i == l { jac[i][l].sub(&pt(1.0)) } else { jac[i][l] }).collect())
            .collect();
        // ∂F/∂q = Gi Vᵀ (DP·B₀)[:, k+1..]: the parameter columns of B₀ are the unit vectors e_q
        let dpq: Vec<Vec<Iv>> = step.dp.iter().map(|row| row[k + 1..].to_vec()).collect();
        let jq = mat_mat(&gvt, &dpq);
        Eval::Val(f, j, jq)
    }
}

impl System for Displacement<'_> {
    fn dim(&self) -> usize {
        self.s.len()
    }
    /// Only called by the judge on boxes where `compute` already succeeded (see `resolve`).
    fn evaluate(&self, x: &[Iv]) -> Vec<IvGrad> {
        let k = x.len();
        match self.compute(x) {
            Eval::Val(f, j, ..) => f.into_iter().zip(j).map(|(v, d)| IvGrad { v, d }).collect(),
            _ => {
                let all = Iv { lo: -1e300, hi: 1e300 };
                (0..k).map(|_| IvGrad { v: all, d: vec![all; k] }).collect()
            }
        }
    }
}

/// The zero spread over the parameter box seen at the centre of a piece, |Y|·w(F(m)), reaches half the piece in
/// some coordinate: splitting s cannot isolate the zero, the parameter box must be split.
fn spread(y: &[Vec<f64>], fm: &[Iv], b: &[Iv]) -> bool {
    (0..b.len()).any(|i| {
        let e: f64 = (0..b.len()).map(|j| y[i][j].abs() * (fm[j].hi - fm[j].lo)).sum();
        2.0 * e >= b[i].hi - b[i].lo
    })
}

/// One certified zero: its uniqueness box U (F has exactly one zero in U for every parameter of the part), the
/// enclosure K of the zero, and ∂F/∂s over U (sign of P′ − 1: stability).
#[derive(Clone, Debug)]
pub struct Zero {
    pub u: Vec<Iv>,
    pub k: Vec<Iv>,
    pub jac: Vec<Vec<Iv>>,
    /// false: the zero is certainly outside S (U only serves to cover pieces); not counted
    pub count: bool,
}

/// Result of a count.
#[derive(Clone, Debug)]
pub struct Count {
    /// max over the parameter parts of the number of zeros in S; None if something is unresolved
    pub bound: Option<usize>,
    /// (parameter part, number of zeros in S, the zeros)
    pub parts: Vec<(Vec<Iv>, usize, Vec<Zero>)>,
    pub unresolved: Vec<Vec<Iv>>,
    /// pieces examined, integrations done
    pub pieces: usize,
    pub integrations: usize,
}

fn included(a: &[Iv], b: &[Iv]) -> bool {
    a.iter().zip(b).all(|(x, y)| y.lo <= x.lo && x.hi <= y.hi)
}
fn interior(a: &[Iv], b: &[Iv]) -> bool {
    a.iter().zip(b).all(|(x, y)| y.lo < x.lo && x.hi < y.hi)
}
fn disjoint(a: &[Iv], b: &[Iv]) -> bool {
    a.iter().zip(b).any(|(x, y)| x.hi < y.lo || x.lo > y.hi)
}

enum Insert {
    New,
    Duplicate,
    Undecided,
}

/// Add a Krawczyk box (zero in K ⊂ int U, unique in U) if its zero is certainly new.
fn insert(zeros: &mut Vec<Zero>, s: &[Iv], u: Vec<Iv>, k: Vec<Iv>, jac: Vec<Vec<Iv>>) -> Insert {
    if zeros.iter().any(|z| included(&k, &z.u)) {
        return Insert::Duplicate;
    }
    if !zeros.iter().all(|z| disjoint(&k, &z.u)) {
        return Insert::Undecided;
    }
    let count = if interior(&k, s) {
        true
    } else if disjoint(&k, s) {
        false
    } else {
        return Insert::Undecided;
    };
    zeros.push(Zero { u, k, jac, count });
    Insert::New
}

/// The box m ± r rounded inwards (a uniqueness box must lie inside the proven box).
fn inner_box(m: &[Rational], r: &[Rational]) -> Vec<Iv> {
    m.iter()
        .zip(r)
        .map(|(m, r)| Iv { lo: Iv::from_q(&Rational::from(m - r)).hi, hi: Iv::from_q(&Rational::from(m + r)).lo })
        .collect()
}

fn mid(x: &Iv) -> f64 {
    0.5 * (x.lo + x.hi)
}

/// Newton in floats from the midpoint of b (proposer, outside the trust boundary).
fn newton(dep: &Displacement, b: &[Iv]) -> Option<Vec<f64>> {
    let mut m: Vec<f64> = b.iter().map(mid).collect();
    for _ in 0..8 {
        let pm: Vec<Iv> = m.iter().map(|x| pt(*x)).collect();
        let Eval::Val(f, j, ..) = dep.compute(&pm) else { return None };
        let jm: Vec<Vec<f64>> = j.iter().map(|r| r.iter().map(mid).collect()).collect();
        let y = float_inverse(&jm)?;
        let fm: Vec<f64> = f.iter().map(mid).collect();
        for i in 0..m.len() {
            m[i] -= (0..m.len()).map(|l| y[i][l] * fm[l]).sum::<f64>();
        }
        if m.iter().any(|x| !x.is_finite()) {
            return None;
        }
    }
    Some(m)
}

/// Resolve the s-box s for the parameter box of `dep`. None: something is unresolved.
fn resolve(dep: &Displacement, s: &[Iv], r: &Rules, pieces: &mut usize) -> Option<Vec<Zero>> {
    let wrules = crate::witness::Rules::standard();
    let mut stack = vec![(s.to_vec(), 0usize)];
    let mut zeros: Vec<Zero> = vec![];
    while let Some((b, depth)) = stack.pop() {
        *pieces += 1;
        if zeros.iter().any(|z| included(&b, &z.u)) {
            continue;
        }
        // a piece that overlaps a uniqueness box U: keep only b ∖ U (its zero is in K ⊂ int U, none on ∂U)
        if let Some(z) = zeros.iter().find(|z| b.iter().zip(&z.u).all(|(x, u)| x.lo < u.hi && u.lo < x.hi)) {
            let mut rest = b.clone();
            for i in 0..b.len() {
                if rest[i].lo < z.u[i].lo {
                    let mut p = rest.clone();
                    p[i].hi = z.u[i].lo;
                    stack.push((p, depth));
                    rest[i].lo = z.u[i].lo;
                }
                if rest[i].hi > z.u[i].hi {
                    let mut p = rest.clone();
                    p[i].lo = z.u[i].hi;
                    stack.push((p, depth));
                    rest[i].hi = z.u[i].hi;
                }
            }
            continue;
        }
        let ev_b = dep.compute(&b);
        let val = match ev_b {
            Eval::Exit => continue,
            Eval::Val(f, j, ..) => {
                if f.iter().any(|v| v.lo > 0.0 || v.hi < 0.0) {
                    continue;
                }
                Some(j)
            }
            Eval::Failure => {
                // with a parameter box: if even the centre of the piece cannot be integrated, or the zero spread
                // over the parameter box (|Y|·w(F(m))) reaches half the piece, give the parameter box back
                if dep.q.iter().any(|x| x.hi > x.lo) {
                    let pm: Vec<Iv> = b.iter().map(|x| pt(mid(x))).collect();
                    match dep.compute(&pm) {
                        Eval::Val(fm, jm, ..) => {
                            let jmid: Vec<Vec<f64>> = jm.iter().map(|r| r.iter().map(mid).collect()).collect();
                            if let Some(y) = float_inverse(&jmid) {
                                if spread(&y, &fm, &b) {
                                    return None;
                                }
                            }
                        }
                        Eval::Exit => {}
                        Eval::Failure => return None,
                    }
                }
                None
            }
        };
        let mut try_centre = false;
        if let Some(jb) = val {
            // Krawczyk on the piece itself (judge: witness::krawczyk_test)
            let m: Vec<Rational> = b.iter().map(|x| Rational::from_f64(mid(x)).unwrap()).collect();
            let rr: Vec<Rational> = b.iter().map(|x| Rational::from_f64(0.5 * (x.hi - x.lo)).unwrap()).collect();
            let pm: Vec<Iv> = m.iter().map(Iv::from_q).collect();
            if let Eval::Val(fm, jm, ..) = dep.compute(&pm) {
                let jmid: Vec<Vec<f64>> = jm.iter().map(|r| r.iter().map(mid).collect()).collect();
                if let Some(y) = float_inverse(&jmid) {
                    // spread of the zero over the parameter box, seen at the centre: |Y|·w(F(m)); once it reaches
                    // half the piece, splitting s cannot isolate the zero: give the parameter box back to be split
                    if dep.q.iter().any(|x| x.hi > x.lo) && spread(&y, &fm, &b) {
                        return None;
                    }
                    let yq: Vec<Vec<Rational>> =
                        y.iter().map(|r| r.iter().map(|x| Rational::from_f64(*x).unwrap()).collect()).collect();
                    // an unbounded evaluation inside the judge panics on a non-finite interval: not concluded
                    match without_panic(|| Some(krawczyk_test(dep, &m, &rr, &yq, &[]))) {
                        Some(rep) if rep.proved => match insert(&mut zeros, s, inner_box(&m, &rr), rep.k, jb) {
                            Insert::New | Insert::Duplicate => continue,
                            Insert::Undecided => {}
                        },
                        Some(rep) if disjoint(&rep.k, &b) => continue,
                        _ => {}
                    }
                    try_centre = true;
                }
            }
        }
        // Krawczyk on a box centred at a Newton point, with ε-inflation (witness::krawczyk)
        if try_centre && depth >= r.centre_depth {
            let mut failed_inside = false;
            if let Some(mf) = newton(dep, &b) {
                let inside = mf.iter().zip(&b).all(|(x, bi)| bi.lo <= *x && *x <= bi.hi);
                let mq: Vec<Rational> = mf.iter().map(|x| Rational::from_f64(*x).unwrap()).collect();
                let repc = without_panic(|| Some(crate::witness::krawczyk(dep, &mq, None, None, &[], &wrules)));
                if let Some(Ok(rep)) = repc {
                    if rep.proved {
                        // grow the uniqueness box while Krawczyk still proves it (radius ×2): a large U covers the
                        // neighbouring pieces, where F is too close to 0 for an interval exclusion
                        let mut rq = rep.r.clone();
                        let pmq: Vec<Iv> = mq.iter().map(Iv::from_q).collect();
                        if let Eval::Val(_, jm, ..) = dep.compute(&pmq) {
                            let jmid: Vec<Vec<f64>> = jm.iter().map(|r| r.iter().map(mid).collect()).collect();
                            if let Some(y) = float_inverse(&jmid) {
                                let yq: Vec<Vec<Rational>> = y
                                    .iter()
                                    .map(|r| r.iter().map(|x| Rational::from_f64(*x).unwrap()).collect())
                                    .collect();
                                let width = s.iter().map(|x| x.hi - x.lo).fold(0.0, f64::max);
                                while rq.iter().all(|x| 2.0 * x.to_f64() < width) {
                                    let r2: Vec<Rational> = rq.iter().map(|x| Rational::from(x * 2u32)).collect();
                                    match without_panic(|| Some(krawczyk_test(dep, &mq, &r2, &yq, &[]))) {
                                        Some(r) if r.proved => rq = r2,
                                        _ => break,
                                    }
                                }
                            }
                        }
                        let u = inner_box(&mq, &rq);
                        let jac = match dep.compute(&u) {
                            Eval::Val(_, j, ..) => j,
                            _ => vec![],
                        };
                        if let Insert::New = insert(&mut zeros, s, u, rep.k, jac) {
                            stack.push((b, depth));
                            continue;
                        }
                    } else {
                        failed_inside = inside;
                    }
                } else {
                    failed_inside = inside;
                }
            }
            // the best certificate for this parameter box failed at a Newton point inside the piece: the motion of
            // the zero with q dominates, and splitting s cannot help; give the parameter box back to be split
            if failed_inside && dep.q.iter().any(|x| x.hi > x.lo) {
                return None;
            }
        }
        if depth >= r.count_depth {
            return None;
        }
        let (w, _) = b
            .iter()
            .enumerate()
            .fold((0, -1.0), |acc, (i, x)| if x.hi - x.lo > acc.1 { (i, x.hi - x.lo) } else { acc });
        let mid = mid(&b[w]);
        let mut b1 = b.clone();
        let mut b2 = b.clone();
        b1[w] = Iv { lo: b[w].lo, hi: mid };
        b2[w] = Iv { lo: mid, hi: b[w].hi };
        stack.push((b2, depth + 1));
        stack.push((b1, depth + 1));
    }
    Some(zeros)
}

impl Section {
    /// a·F > 0 on chart(piece) × Q, proved by interval evaluation on a bisection of the box (depth ≤ 20).
    pub fn transverse(&self, c: &Field, q: &[Iv]) -> bool {
        let n = c.n;
        let k = self.piece.len();
        let mut stack: Vec<(Vec<Iv>, usize)> = vec![(self.piece.iter().chain(q).copied().collect(), 0)];
        while let Some((b, depth)) = stack.pop() {
            let mut x: Vec<Iv> = self.plane.p0.iter().map(|v| pt(*v)).collect();
            for i in 0..n {
                for j in 0..k {
                    x[i] = x[i].add(&pt(self.v[i][j]).mul(&b[j]));
                }
            }
            for (l, &pi) in self.parameters.iter().enumerate() {
                x[pi] = x[pi].add(&b[k + l]);
            }
            let ok = without_panic(|| c.f(&x).map(|f| self.plane.s(&f).lo > 0.0)).unwrap_or(false);
            if ok {
                continue;
            }
            if depth >= 20 {
                return false;
            }
            let (w, _) = b
                .iter()
                .enumerate()
                .fold((0, -1.0), |acc, (i, x)| if x.hi - x.lo > acc.1 { (i, x.hi - x.lo) } else { acc });
            let mid = mid(&b[w]);
            let mut b1 = b.clone();
            let mut b2 = b.clone();
            b1[w] = Iv { lo: b[w].lo, hi: mid };
            b2[w] = Iv { lo: mid, hi: b[w].hi };
            stack.push((b2, depth + 1));
            stack.push((b1, depth + 1));
        }
        true
    }

    /// Count the zeros of the displacement (first return to Σ = chart(s) inside N) on the s-box `s`, for every
    /// parameter of the box `q`. Return time bounded by `tmax`.
    pub fn count(&self, c: &Field, s: &[Iv], q: &[Iv], tmax: f64) -> Result<Count, String> {
        exact_section(self, c.n)?;
        if q.len() != self.parameters.len() {
            return Err("number of parameters".into());
        }
        let k = s.len();
        if self.piece.len() != k || !included(s, &self.piece) {
            return Err("the counted box must lie in the section piece".into());
        }
        if !self.transverse(c, q) {
            return Err("transversality a·F > 0 not proved on the section piece".into());
        }
        let vt: Vec<Vec<Iv>> = (0..k).map(|j| (0..c.n).map(|i| pt(self.v[i][j])).collect()).collect();
        let gi = iv_inverse(&mat_mat(&vt, &to_iv(&self.v))).ok_or("VᵀV singular")?;
        let der = Derivatives::of(c);
        let rules = Rules::standard();
        let ctx = Ctx { c, der: &der, sec: self, s, gi: &gi, tmax, rules: &rules };
        Ok(ctx.part(q.to_vec(), 0))
    }
}

/// Which face of the parameter box gave the exclusion of RP-M.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Face {
    Lower,
    Upper,
}

/// Common sign of `test` on every piece of a bisection of S × Q, or None. A piece that `test` does not decide is
/// split in s or in q: in q when the same s-piece at the centre of q is decided (or at least integrates while the
/// whole piece fails), so the parameter width is the cause; in s otherwise. An exit piece (orbits leave N) has no
/// displacement value: it is refused here (no sign).
#[allow(clippy::too_many_arguments)]
fn common_sign(
    sec: &Section,
    c: &Field,
    der: &Derivatives,
    gi: &[Vec<Iv>],
    s: &[Iv],
    q: &[Iv],
    tmax: f64,
    r: &Rules,
    test: &(dyn Fn(&Eval) -> Option<i8> + Sync),
) -> Option<i8> {
    let eval = |b: &[Iv], qb: &[Iv]| -> Eval {
        let dep = Displacement {
            field: c,
            der,
            sec,
            s: b.to_vec(),
            gi: gi.to_vec(),
            q: qb.to_vec(),
            tmax,
            rules: r.clone(),
            memo: Default::default(),
        };
        dep.compute(b)
    };
    let widest = |b: &[Iv]| -> usize {
        b.iter().enumerate().fold((0, -1.0), |acc, (i, x)| if x.hi - x.lo > acc.1 { (i, x.hi - x.lo) } else { acc }).0
    };
    let halves = |b: &[Iv], w: usize| -> (Vec<Iv>, Vec<Iv>) {
        let m = mid(&b[w]);
        let (mut b1, mut b2) = (b.to_vec(), b.to_vec());
        b1[w].hi = m;
        b2[w].lo = m;
        (b1, b2)
    };
    let mut sign: Option<i8> = None;
    let mut stack: Vec<(Vec<Iv>, Vec<Iv>, usize)> = vec![(s.to_vec(), q.to_vec(), 0)];
    while let Some((b, qb, depth)) = stack.pop() {
        let ev = eval(&b, &qb);
        match test(&ev) {
            Some(x) if sign.is_none() || sign == Some(x) => {
                sign = Some(x);
                continue;
            }
            Some(_) => return None,
            None => {}
        }
        if depth >= r.count_depth + r.parameter_depth {
            return None;
        }
        let split_q = qb.iter().any(|x| x.hi > x.lo) && {
            let qm: Vec<Iv> = qb.iter().map(|x| pt(mid(x))).collect();
            let probe = eval(&b, &qm);
            test(&probe).is_some() || (matches!(ev, Eval::Failure) && matches!(probe, Eval::Val(..)))
        };
        let (b1, b2, q1, q2) = if split_q {
            let (q1, q2) = halves(&qb, widest(&qb));
            (b.clone(), b, q1, q2)
        } else {
            let (b1, b2) = halves(&b, widest(&b));
            (b1, b2, qb.clone(), qb)
        };
        stack.push((b2, q2, depth + 1));
        stack.push((b1, q1, depth + 1));
    }
    sign
}

impl Section {
    fn prepare(&self, c: &Field, s: &[Iv], q: &[Iv]) -> Result<(Vec<Vec<Iv>>, Derivatives), String> {
        exact_section(self, c.n)?;
        if q.len() != self.parameters.len() {
            return Err("number of parameters".into());
        }
        let k = s.len();
        if self.piece.len() != k || !included(s, &self.piece) {
            return Err("the counted box must lie inside the section piece".into());
        }
        if !self.transverse(c, q) {
            return Err("transversality a·F > 0 not proved on the section piece".into());
        }
        let vt: Vec<Vec<Iv>> = (0..k).map(|j| (0..c.n).map(|i| pt(self.v[i][j])).collect()).collect();
        let gi = iv_inverse(&mat_mat(&vt, &to_iv(&self.v))).ok_or("VᵀV singular")?;
        Ok((gi, Derivatives::of(c)))
    }

    /// Sign of ∂F_i/∂q_l, proved constant on S × Q (hypothesis (a) of RP-M), or None.
    pub fn monotone(&self, c: &Field, s: &[Iv], q: &[Iv], i: usize, l: usize, tmax: f64) -> Result<Option<i8>, String> {
        self.monotone_margin(c, s, q, i, l, tmax, 0.0)
    }

    /// As `monotone`, with a margin α ≥ 0: Some(σ) proves σ ∂F_i/∂q_l > α on S × Q (α is the lower bound that RP-Φ,
    /// THEORIE-RETOUR §7 quater, needs).
    #[allow(clippy::too_many_arguments)]
    pub fn monotone_margin(
        &self,
        c: &Field,
        s: &[Iv],
        q: &[Iv],
        i: usize,
        l: usize,
        tmax: f64,
        alpha: f64,
    ) -> Result<Option<i8>, String> {
        let (gi, der) = self.prepare(c, s, q)?;
        if i >= s.len() || l >= q.len() {
            return Err("component or parameter index out of range".into());
        }
        let r = Rules::standard();
        let test = |e: &Eval| match e {
            Eval::Val(_, _, jq) if jq[i][l].lo > alpha => Some(1),
            Eval::Val(_, _, jq) if jq[i][l].hi < -alpha => Some(-1),
            _ => None,
        };
        Ok(common_sign(self, c, &der, &gi, s, q, tmax, &r, &test))
    }

    /// RP-M (THEORIE-RETOUR §6): if ∂F_i/∂q_l has the constant sign σ on S × Q and F_i has the constant sign τ on
    /// S × (face of Q in q_l), with σ·τ > 0 on the lower face or σ·τ < 0 on the upper face, then F_i ≠ 0 on S × Q:
    /// no periodic orbit of the class through S, for any parameter of Q. Returns the face that gave the proof.
    pub fn monotone_exclusion(
        &self,
        c: &Field,
        s: &[Iv],
        q: &[Iv],
        i: usize,
        l: usize,
        tmax: f64,
    ) -> Result<Option<Face>, String> {
        let Some(sigma) = self.monotone(c, s, q, i, l, tmax)? else { return Ok(None) };
        let (gi, der) = self.prepare(c, s, q)?;
        let r = Rules::standard();
        let test = |e: &Eval| match e {
            Eval::Val(f, ..) if f[i].lo > 0.0 => Some(1),
            Eval::Val(f, ..) if f[i].hi < 0.0 => Some(-1),
            _ => None,
        };
        for (face, v, wanted) in [(Face::Lower, q[l].lo, sigma), (Face::Upper, q[l].hi, -sigma)] {
            let mut qf = q.to_vec();
            qf[l] = pt(v);
            if common_sign(self, c, &der, &gi, s, &qf, tmax, &r, &test) == Some(wanted) {
                return Ok(Some(face));
            }
        }
        Ok(None)
    }
}

/// Field of a `probleme/1` file (FORMAT-ZONES §1) as a `Field` in n + m variables: the n state variables, then
/// the m parameters as state variables with zero derivative. Coefficients are enclosed from exact rationals.
/// Returns (field, m, parameter box as rationals).
pub fn problem_field(d: &serde_json::Value) -> Result<(Field, usize, Vec<(Rational, Rational)>), String> {
    let n = d["n"].as_u64().ok_or("n missing")? as usize;
    // keys of the `probleme/1` file, or their English names after `legacy::normalize` (the API path)
    let key = |en: &str, fr: &str| if d.get(en).is_some() { &d[en] } else { &d[fr] };
    let m = key("parameters", "parametres").as_array().map_or(0, |a| a.len());
    let q = |v: &serde_json::Value| -> Result<Rational, String> {
        let s = v.as_str().ok_or("coefficient: string \"p/q\" expected")?;
        s.parse::<Rational>().map_err(|e| format!("coefficient illisible {s} : {e}"))
    };
    // optional auxiliary quantities w_j = φ_j(c_j + Σ a_jl x_l), x = (state, parameters): see `flow::prim`
    let mut aux = vec![];
    if let Some(list) = d.get("aux").and_then(|a| a.as_array()) {
        for a in list {
            let f = match a["f"].as_str().ok_or("aux: f missing")? {
                "exp" => super::prim::Prim::Exp,
                g if g.starts_with('G') => {
                    super::prim::Prim::G(g[1..].parse::<usize>().map_err(|_| format!("aux: unknown function {g}"))?)
                }
                g => return Err(format!("aux: unknown function {g}")),
            };
            let coef = a["a"].as_array().ok_or("aux: a missing")?;
            if coef.len() != n + m {
                return Err("aux: a must have n + (number of parameters) entries".into());
            }
            let av = coef.iter().map(|x| Ok(Iv::from_q(&q(x)?))).collect::<Result<Vec<_>, String>>()?;
            aux.push(super::Aux { f, a: av, c: Iv::from_q(&q(&a["c"])?) });
        }
    }
    let na = aux.len();
    let poly = |comp: &serde_json::Value| -> Result<crate::poly::Poly<Iv>, String> {
        let mut mon = vec![];
        for t in comp.as_array().ok_or("polynomial: list of monomials")? {
            let ex = t[0].as_array().ok_or("exponents of the variables")?;
            let ep = t[1].as_array().ok_or("exponents of the parameters")?;
            let ew = match t.get(3) {
                Some(w) => w.as_array().ok_or("exponents of the auxiliary quantities")?.clone(),
                None => vec![serde_json::json!(0); na],
            };
            if ex.len() != n || ep.len() != m || ew.len() != na {
                return Err("length of the exponents".into());
            }
            let e: Vec<usize> = ex
                .iter()
                .chain(ep)
                .chain(&ew)
                .map(|x| crate::algcert::small_u32(x).map(|k| k as usize).ok_or("invalid polynomial exponent"))
                .collect::<Result<_, _>>()?;
            mon.push((e, Iv::from_q(&q(&t[2])?)));
        }
        Ok(super::jet::from_(n + m + na, &mon))
    };
    let field = key("field", "champ").as_array().ok_or("field missing")?;
    if field.len() != n {
        return Err("the field must have n components".into());
    }
    // Optional independent coefficient uncertainty, per homogeneous
    // degree. Fixed for each trajectory, uniformly enclosed by Iv. This
    // includes absent monomials; the origin is unchanged. The symmetric
    // radii are also correct for the negated field used in backward time.
    let mut errors = vec![];
    if let Some(v) = d.get("cubic_radii") {
        if n != 2 || na != 0 || d.get("denominator").is_some() || v.as_array().map(Vec::len) != Some(3) {
            return Err("cubic_radii requires a planar polynomial and three radii".into());
        }
        for degree in 1..=3 {
            let width = q(&v[degree - 1])?;
            if width < 0 {
                return Err("negative coefficient radius".into());
            }
            let hi = Iv::from_q(&width).hi;
            for i in 0..=degree {
                let mut powers = vec![0; n + m];
                powers[0] = i;
                powers[1] = degree - i;
                errors.push((powers, Iv { lo: -hi, hi }));
            }
        }
    }
    let mut num = vec![];
    for comp in field {
        let p = poly(comp)?;
        if errors.is_empty() {
            num.push(p);
        } else {
            let mut terms = super::jet::monomials(&p);
            terms.extend(errors.iter().cloned());
            num.push(super::jet::from_(n + m, &terms));
        }
    }
    for _ in 0..m {
        num.push(super::jet::from_(n + m + na, &[]));
    }
    let mut den = vec![None; n + m];
    if let Some(list) = d.get("denominator").and_then(|a| a.as_array()) {
        if list.len() != n {
            return Err("the denominator must have n components (null for 1)".into());
        }
        for (i, comp) in list.iter().enumerate() {
            if !comp.is_null() {
                den[i] = Some(poly(comp)?);
            }
        }
    }
    let pbox = key("box", "pave")
        .as_array()
        .ok_or("parameter box missing")?
        .iter()
        .map(|iv| Ok((q(&iv[0])?, q(&iv[1])?)))
        .collect::<Result<Vec<_>, String>>()?;
    Ok((Field { n: n + m, num, den, aux }, m, pbox))
}

/// What the count of one parameter part needs.
struct Ctx<'a> {
    c: &'a Field,
    der: &'a Derivatives,
    sec: &'a Section,
    s: &'a [Iv],
    gi: &'a [Vec<Iv>],
    tmax: f64,
    rules: &'a Rules,
}

impl Ctx<'_> {
    /// Count on S × qb; an unresolved part is split in two (widest parameter) and both halves run in parallel.
    fn part(&self, qb: Vec<Iv>, kq: usize) -> Count {
        let dep = Displacement {
            field: self.c,
            der: self.der,
            sec: self.sec,
            s: self.s.to_vec(),
            gi: self.gi.to_vec(),
            q: qb.clone(),
            tmax: self.tmax,
            rules: self.rules.clone(),
            memo: Default::default(),
        };
        let mut pieces = 0;
        let res = resolve(&dep, self.s, self.rules, &mut pieces);
        let integrations = dep.memo.lock().unwrap().len();
        match res {
            Some(z) => {
                let nz = z.iter().filter(|z| z.count).count();
                Count { bound: Some(nz), parts: vec![(qb, nz, z)], unresolved: vec![], pieces, integrations }
            }
            None if kq < self.rules.parameter_depth && qb.iter().any(|x| x.hi > x.lo) => {
                let (w, _) =
                    qb.iter()
                        .enumerate()
                        .fold((0, -1.0), |acc, (i, x)| if x.hi - x.lo > acc.1 { (i, x.hi - x.lo) } else { acc });
                let mid = mid(&qb[w]);
                let mut q1 = qb.clone();
                let mut q2 = qb;
                q1[w].hi = mid;
                q2[w].lo = mid;
                let (a, b) = rayon::join(|| self.part(q1, kq + 1), || self.part(q2, kq + 1));
                let mut out = a;
                out.bound = match (out.bound, b.bound) {
                    (Some(x), Some(y)) => Some(x.max(y)),
                    _ => None,
                };
                out.parts.extend(b.parts);
                out.unresolved.extend(b.unresolved);
                out.pieces += b.pieces + pieces;
                out.integrations += b.integrations + integrations;
                out
            }
            None => Count { bound: None, parts: vec![], unresolved: vec![qb], pieces, integrations },
        }
    }
}

/// JSON front end (`dynacert-call section …`). Input: `problem` (a `probleme/1` object), `section` = {`p0`, `a`
/// (n state coordinates), `chart` (n × k), `piece` (k intervals)}, `s` (k intervals), `q` (m intervals), `tmax`,
/// `task` = "count" | "monotone" | "monotone_exclusion" (then `component`, `parameter`). Section data must be exact in binary
/// (checked); intervals are rationals « p/q », rounded outwards.
pub fn section_json(d: &serde_json::Value) -> Result<serde_json::Value, String> {
    use serde_json::json;
    let (c, m, pbox) = problem_field(&d["problem"])?;
    let n = c.n - m;
    let q = |v: &serde_json::Value| -> Result<Rational, String> {
        match v {
            serde_json::Value::String(s) => s.parse::<Rational>().map_err(|_| format!("unreadable rational: {s}")),
            serde_json::Value::Number(x) => {
                x.as_f64().and_then(Rational::from_f64).ok_or_else(|| format!("unreadable number: {x}"))
            }
            _ => Err(format!("rational expected: {v}")),
        }
    };
    let exact = |v: &serde_json::Value| -> Result<f64, String> {
        let r = q(v)?;
        let f = r.to_f64();
        if Rational::from_f64(f).as_ref() != Some(&r) {
            return Err(format!("section data must be exact in binary: {v}"));
        }
        Ok(f)
    };
    let vec_ = |v: &serde_json::Value, len: usize| -> Result<Vec<f64>, String> {
        let a = v.as_array().ok_or("list expected")?;
        if a.len() != len {
            return Err("length of a section vector".into());
        }
        a.iter().map(&exact).collect()
    };
    let boxes = |v: &serde_json::Value| -> Result<Vec<Iv>, String> {
        v.as_array()
            .ok_or("list of intervals expected")?
            .iter()
            .map(|iv| Ok(Iv { lo: Iv::from_q(&q(&iv[0])?).lo, hi: Iv::from_q(&q(&iv[1])?).hi }))
            .collect()
    };
    let sd = &d["section"];
    let piece = boxes(&sd["piece"])?;
    let k = piece.len();
    let mut p0 = vec_(&sd["p0"], n)?;
    let mut a = vec_(&sd["a"], n)?;
    p0.resize(n + m, 0.0);
    a.resize(n + m, 0.0);
    let rows = sd["chart"].as_array().ok_or("chart: n rows expected")?;
    if rows.len() != n {
        return Err("chart: n rows expected".into());
    }
    let mut v = rows.iter().map(|r| vec_(r, k)).collect::<Result<Vec<_>, _>>()?;
    v.resize(n + m, vec![0.0; k]);
    let sec = Section { plane: Hyperplane { a, p0 }, v, parameters: (n..n + m).collect(), zone: vec![], piece };
    let s = boxes(&d["s"])?;
    let qb = boxes(&d["q"])?;
    // the parameter box must lie inside the problem's box: a certificate is about the problem it names
    if qb.len() != m {
        return Err("q: m intervals expected".into());
    }
    for (x, (lo, hi)) in qb.iter().zip(&pbox) {
        if x.lo < Iv::from_q(lo).lo || x.hi > Iv::from_q(hi).hi {
            return Err("q: outside the problem's parameter box".into());
        }
    }
    let tmax = d["tmax"].as_f64().ok_or("tmax expected")?;
    let ivs = |b: &[Iv]| b.iter().map(|x| json!([x.lo, x.hi])).collect::<Vec<_>>();
    match d["task"].as_str().unwrap_or("count") {
        "count" => {
            let r = sec.count(&c, &s, &qb, tmax)?;
            let counts: Vec<usize> = r.parts.iter().map(|p| p.1).collect();
            let exact = match (r.bound, counts.first()) {
                (Some(_), Some(&x)) if counts.iter().all(|&y| y == x) => json!(x),
                _ => serde_json::Value::Null,
            };
            let zeros: Vec<_> = r
                .parts
                .iter()
                .flat_map(|(qp, _, z)| {
                    z.iter().filter(|z| z.count).map(move |z| {
                        json!({"q": ivs(qp), "u": ivs(&z.u), "k": ivs(&z.k),
                               "dfds": z.jac.iter().map(|row| ivs(row)).collect::<Vec<_>>()})
                    })
                })
                .collect();
            Ok(json!({
                "task": "count",
                "outcome": if r.bound.is_some() { "proved" } else { "not_concluded" },
                "theorem": "RP-0",
                "bound": r.bound,
                "exact": exact,
                "parts": r.parts.len(),
                "zeros": zeros,
                "unresolved": r.unresolved.iter().map(|b| ivs(b)).collect::<Vec<_>>(),
                "pieces": r.pieces,
                "integrations": r.integrations,
                "transversality": "proved",
            }))
        }
        // Planar exclusion by the Jordan curve theorem. A trajectory
        // joining two different points of a transverse straight segment
        // rules out any cycle meeting the closed segment between them.
        // Each rational node must land strictly beyond the following one,
        // uniformly in the parameters. There is no spatial subdivision.
        "arc_chain" => {
            use rayon::prelude::*;
            if n != 2 || k != 1 || s.len() != 1 || !(tmax > 0. && tmax.is_finite()) {
                return Err("planar arc chain on one segment expected".into());
            }
            for b in [&sd["piece"], &d["s"], &d["q"]] {
                for pair in b.as_array().ok_or("interval list")? {
                    if pair.as_array().map(Vec::len) != Some(2) || q(&pair[0])? > q(&pair[1])? {
                        return Err("ordered intervals required".into());
                    }
                }
            }
            for (p, (lo, hi)) in d["q"].as_array().unwrap().iter().zip(&pbox) {
                if q(&p[0])? < *lo || q(&p[1])? > *hi {
                    return Err("outside parameter box".into());
                }
            }
            let mut nodes =
                d["nodes"].as_array().ok_or("nodes expected")?.iter().map(q).collect::<Result<Vec<_>, _>>()?;
            if nodes.first() != Some(&q(&d["s"][0][0])?) {
                return Err("first node must start the segment".into());
            }
            nodes.push(q(&d["s"][0][1])?);
            if nodes.windows(2).any(|p| p[0] >= p[1]) {
                return Err("strictly increasing chain required".into());
            }
            let (gi, der) = sec.prepare(&c, &s, &qb)?;
            let dep = Displacement {
                field: &c,
                der: &der,
                sec: &sec,
                s: s.clone(),
                gi,
                q: qb,
                tmax,
                rules: Rules::standard(),
                memo: Default::default(),
            };
            let arcs: Vec<_> = nodes
                .par_windows(2)
                .map(|p| {
                    let u = Iv::from_q(&p[0]);
                    let distance = Iv::from_q(&Rational::from(&p[1] - &p[0]));
                    let mut out = json!({"start":p[0].to_string(),"target":p[1].to_string(),"proved":false});
                    if let Ok(Eval::Val(f, _, _)) =
                        std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| dep.compute_raw(&[u])))
                    {
                        let gap = f[0].sub(&distance);
                        out["displacement"] = json!([f[0].lo, f[0].hi]);
                        out["clearance"] = json!(gap.lo);
                        out["proved"] = json!(gap.lo > 0.);
                    }
                    out
                })
                .collect();
            let ok = arcs.iter().all(|a| a["proved"] == true);
            Ok(json!({"task":"arc_chain","arcs":arcs,"outcome":if ok{"proved"}else{"not_concluded"},
                "bound":if ok{Some(0)}else{None},"transversality":"proved"}))
        }
        "monotone_exclusion" => {
            let i = d["component"].as_u64().unwrap_or(0) as usize;
            let l = d["parameter"].as_u64().unwrap_or(0) as usize;
            let face = sec.monotone_exclusion(&c, &s, &qb, i, l, tmax)?;
            Ok(json!({
                "task": "monotone_exclusion",
                "outcome": if face.is_some() { "proved" } else { "not_concluded" },
                "theorem": "RP-M",
                "bound": face.map(|_| 0),
                "exact": face.map(|_| 0),
                "face": face.map(|f| if f == Face::Lower { "lower" } else { "upper" }),
                "component": i,
                "parameter": l,
                "transversality": "proved",
            }))
        }
        "monotone" => {
            let i = d["component"].as_u64().unwrap_or(0) as usize;
            let l = d["parameter"].as_u64().unwrap_or(0) as usize;
            // optional margin α ≥ 0 (rational): proves σ ∂F_i/∂q_l > α (the lower bound RP-Φ needs)
            let alpha = match d.get("margin") {
                Some(v) => {
                    let a = crate::api::q(v)?;
                    if a < 0 {
                        return Err("monotone: margin ≥ 0 expected".into());
                    }
                    Iv::from_q(&a).hi
                }
                None => 0.0,
            };
            let sign = sec.monotone_margin(&c, &s, &qb, i, l, tmax, alpha)?;
            Ok(json!({
                "task": "monotone",
                "outcome": if sign.is_some() { "proved" } else { "not_concluded" },
                "theorem": "RP-M (a)",
                "sign": sign,
                "margin": d.get("margin").cloned().unwrap_or(json!("0")),
                "component": i,
                "parameter": l,
                "transversality": "proved",
            }))
        }
        t => Err(format!("unknown task \"{t}\": count, monotone, monotone_exclusion")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flow::jet::from_;

    #[test]
    fn invalid_exponents_do_not_change_the_field_silently() {
        let mut d: serde_json::Value =
            serde_json::from_str(include_str!("../../tests/data/separatrix_q03.json")).unwrap();
        assert!(problem_field(&d["problem"]).is_ok());
        d["problem"]["champ"][0][0][0][1] = serde_json::json!(-1);
        assert!(problem_field(&d["problem"]).is_err());
    }

    #[test]
    fn pre_advance_covers_the_last_crossing_and_respects_the_horizon() {
        // x' = y' = 1. Starting at (-s,0), the hit is (0,s) at time s.
        // The last hit is outside the initial step's Picard tube (y ≤ 0.03751).
        let one = from_(2, &[(vec![0, 0], pt(1.0))]);
        let c = Field::rational(2, vec![one.clone(), one], vec![None, None]);
        let h = Hyperplane { a: vec![1.0, 0.0], p0: vec![0.0, 0.0] };
        let x = Set::BoxDomain(vec![Iv { lo: -0.039, hi: -0.024 }, pt(0.0)]);
        let Issue::Proved((e, time)) = first_return(&c, &x, &h, &pt(0.1)) else {
            panic!("a transverse crossing is expected");
        };
        assert!(time.lo <= 0.024 && time.hi >= 0.039);
        assert!(e.tubes.iter().any(|(b, _)| contains0(&b[0]) && b[1].lo <= 0.039 && b[1].hi >= 0.039));
        assert!(matches!(first_return(&c, &x, &h, &pt(0.01)), Issue::NotConcluded(_)));
    }
}
