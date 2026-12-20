//! Certified first return around a focus of a planar polynomial field ẋ = P, ẏ = Q (linear part a positive
//! rotation). Variables (c, s, r, w) = (cos θ, sin θ, r, ln v), time θ: c' = −s, s' = c, r' = R / T with
//! R = (xP + yQ)/r, T = (xQ − yP)/r² (polynomials in c, s, r), and the scalar variational equation
//! w' = ∂_r(R/T) = (∂_r R · T − R · ∂_r T) / T², integrated with the same Taylor method. Requires T > 0 on each tube.
//! Displacement d(r0) = r(2π; r0) − r0 on the ray θ = 0; d'(r0) = e^{w(2π)} − 1.
//! After each step the angle components are intersected with exact enclosures of (cos θ, sin θ): they are known
//! functions of the time θ, so their wrapping does not accumulate.
//! `count`: exact number of zeros of d on [a, b] (cycles crossing this segment of the ray, all simple), by
//! splitting: piece without zero (0 ∉ d(J), directly or by the mean-value form d(m) + d'(J)(J − m)), or strictly
//! monotone piece with interval Newton (N = m − d(m)/d'(J) ⊂ J: exactly one zero; N ∩ J = ∅: none).
pub(crate) mod barrier;
pub(crate) mod branch;
mod compensated;
mod potential;
use super::jet::{derive, div, eval, from_, monomials, pt};
use super::{picard, two_pi, without_panic, Field, Rules};
use crate::arith::{Iv, Num};
use crate::poly::Poly;

pub struct Return {
    field: Field,
    /// (c, s, r, w, v, z): the same field with v = ∂r/∂r0 (v' = g_r v) and z = ∂²r/∂r0² (z' = g_rr v² + g_r z),
    /// g = R/T: second-order variational equation, for the Taylor form of order 2 in `count`
    field2: Field,
    t: Poly<Iv>,
    rules: Rules,
}

#[derive(Clone, Debug)]
pub struct Displacement {
    /// r(2π) − r0, for r0 in the starting interval
    pub d: Iv,
    /// w(2π) = ∫ ∂_r(R/T) dθ; d' = exp(ln_v) − 1
    pub ln_v: Iv,
}

#[derive(Clone, Debug)]
pub struct Count {
    /// exact number of zeros (None if some pieces remain unresolved)
    pub zeros: Option<usize>,
    pub pieces: usize,
    pub unresolved: Vec<(f64, f64)>,
}

type Mon = (Vec<usize>, Iv);

fn product(a: &[Mon], b: &[Mon]) -> Vec<Mon> {
    let mut out = vec![];
    for (ea, ca) in a {
        for (eb, cb) in b {
            out.push((ea.iter().zip(eb).map(|(x, y)| x + y).collect(), ca.mul(cb)));
        }
    }
    out
}

fn intersect(a: &Iv, b: &Iv) -> Option<Iv> {
    let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
    if lo > hi {
        return None;
    }
    Some(Iv { lo, hi })
}

/// Enclosures of (cos t, sin t) for 0 ≤ t ≤ 7: for t > 3 the argument is first reduced to t − 2π ∈ [−3.3, 0.8]
/// (smaller terms, tighter enclosure); then Taylor series to degree 59 with a Lagrange remainder
/// |t|^60 / 60! ≤ 7^60 / 60! < 1e−30, in directed-rounding interval arithmetic.
fn cos_sin(t: &Iv) -> (Iv, Iv) {
    let t = &if t.lo > 3.0 { t.sub(&two_pi()) } else { *t };
    let (mut c, mut s) = (Iv::zero(), Iv::zero());
    let mut term = pt(1.0); // t^n / n!
    for n in 0..60usize {
        match n % 4 {
            0 => c = c.add(&term),
            1 => s = s.add(&term),
            2 => c = c.sub(&term),
            _ => s = s.sub(&term),
        }
        term = div(&term.mul(t), &pt((n + 1) as f64)).expect("n + 1 > 0");
    }
    let rest = Iv { lo: -1e-30, hi: 1e-30 };
    (c.add(&rest), s.add(&rest))
}

/// Enclosure of e^y for a point y with |y| ≤ 3: Taylor series to degree 39 plus a Lagrange remainder
/// e^3 · 3^40 / 40! < 1e−25, in directed-rounding interval arithmetic.
fn exp_point(y: f64) -> Iv {
    let mut sum = Iv::zero();
    let mut term = pt(1.0);
    for n in 0..40usize {
        sum = sum.add(&term);
        term = div(&term.mul(&pt(y)), &pt((n + 1) as f64)).expect("n + 1 > 0");
    }
    sum.add(&Iv { lo: -1e-25, hi: 1e-25 })
}

/// Enclosure of d' = e^x − 1 from x = ln v (e^x is increasing: its values at the two ends); None if |x| may exceed 3.
fn derivative(x: &Iv) -> Option<Iv> {
    if !(x.lo >= -3.0 && x.hi <= 3.0) {
        return None;
    }
    Some(Iv { lo: exp_point(x.lo).lo, hi: exp_point(x.hi).hi }.sub(&pt(1.0)))
}

impl Return {
    /// p, q: monomials ((i, j), coefficient) of P and Q, i + j ≥ 1 (focus at 0).
    pub fn new_one(p: &[((usize, usize), Iv)], q: &[((usize, usize), Iv)]) -> Result<Self, String> {
        let mut rr = vec![];
        let mut tt = vec![];
        for (src, is_p) in [(p, true), (q, false)] {
            for &((i, j), c) in src {
                if i + j == 0 {
                    return Err("constant monomial: the focus must be at 0".into());
                }
                let d = i + j;
                // x^i y^j = r^{i+j} c^i s^j; R += r^d c^i s^j (c P_ij | s Q_ij); T += r^{d−1} c^i s^j (c Q_ij | −s P_ij)
                if is_p {
                    rr.push((vec![i + 1, j, d, 0], c));
                    tt.push((vec![i, j + 1, d - 1, 0], c.neg()));
                } else {
                    rr.push((vec![i, j + 1, d, 0], c));
                    tt.push((vec![i + 1, j, d - 1, 0], c));
                }
            }
        }
        let (r, t) = (from_(4, &rr), from_(4, &tt));
        let (dr, dt) = (monomials(&derive(&r, 2)), monomials(&derive(&t, 2)));
        let mut num = product(&dr, &tt);
        num.extend(product(&rr, &dt).into_iter().map(|(e, c)| (e, c.neg())));
        let den = product(&tt, &tt);
        let mc = from_(4, &[(vec![0, 1, 0, 0], pt(-1.0))]);
        let ms = from_(4, &[(vec![1, 0, 0, 0], pt(1.0))]);
        let field = Field {
            n: 4,
            num: vec![mc, ms, r.clone(), from_(4, &num)],
            den: vec![None, None, Some(t.clone()), Some(from_(4, &den))],
            aux: vec![],
        };
        // second order: g_r = Nr/T², g_rr = N2/T³ with Nr = R_r T − R T_r, N2 = (R_rr T − R T_rr) T − 2 T_r Nr
        let pad = |l: &[Mon], extra: &[usize]| -> Vec<Mon> {
            l.iter()
                .map(|(e, c)| {
                    let mut e = e.clone();
                    e.resize(4, 0);
                    e.extend_from_slice(extra);
                    (e, *c)
                })
                .collect()
        };
        let (drr, dtt) = (monomials(&derive(&derive(&r, 2), 2)), monomials(&derive(&derive(&t, 2), 2)));
        let mut n2a = product(&drr, &tt);
        n2a.extend(product(&rr, &dtt).into_iter().map(|(e, c)| (e, c.neg())));
        let mut n2 = product(&n2a, &tt);
        n2.extend(product(&dt, &num).into_iter().map(|(e, c)| (e, c.mul(&pt(-2.0)))));
        let v1 = [(vec![0, 0, 0, 0, 1, 0], pt(1.0))];
        let v2 = [(vec![0, 0, 0, 0, 2, 0], pt(1.0))];
        let z1 = [(vec![0, 0, 0, 0, 0, 1], pt(1.0))];
        let num6 = pad(&num, &[0, 0]);
        let mut nz = product(&pad(&n2, &[0, 0]), &v2);
        nz.extend(product(&product(&num6, &pad(&tt, &[0, 0])), &z1));
        let den3 = product(&den, &tt);
        let field2 = Field {
            n: 6,
            num: vec![
                from_(6, &pad(&[(vec![0, 1, 0, 0], pt(-1.0))], &[0, 0])),
                from_(6, &pad(&[(vec![1, 0, 0, 0], pt(1.0))], &[0, 0])),
                from_(6, &pad(&rr, &[0, 0])),
                from_(6, &num6),
                from_(6, &product(&num6, &v1)),
                from_(6, &nz),
            ],
            den: vec![
                None,
                None,
                Some(from_(6, &pad(&tt, &[0, 0]))),
                Some(from_(6, &pad(&den, &[0, 0]))),
                Some(from_(6, &pad(&den, &[0, 0]))),
                Some(from_(6, &pad(&den3, &[0, 0]))),
            ],
            aux: vec![],
        };
        Ok(Return { field, field2, t, rules: Rules::standard() })
    }

    pub fn displacement(&self, j: &Iv) -> Option<Displacement> {
        without_panic(|| self.raw_displacement(j))
    }

    fn raw_displacement(&self, j: &Iv) -> Option<Displacement> {
        let (tubes, end_) = self.turn(&[pt(1.0), pt(0.0), *j, pt(0.0)])?;
        // the polar change of variables needs θ̇ > 0, i.e. T > 0, along every tube
        for (e, _) in &tubes {
            if eval(&self.t, e).lo <= 0.0 {
                return None;
            }
        }
        Some(Displacement { d: end_[2].sub(j), ln_v: end_[3] })
    }

    /// One turn θ ∈ [0, 2π] in `steps_per_turn` equal steps (the last one absorbs the uncertainty on 2π). At most two
    /// doublings of the number of steps: a box that fails is cheaper to split (`count`) than to integrate 2^8 times finer.
    /// (d, d', d'') on the starting interval j, by the second-order variational equation
    fn displacement2(&self, j: &Iv) -> Option<(Iv, Iv, Iv)> {
        without_panic(|| {
            let (tubes, end_) = self.turn_with(&self.field2, &[pt(1.0), pt(0.0), *j, pt(0.0), pt(1.0), pt(0.0)])?;
            for (e, _) in &tubes {
                if eval(&self.t, &e[..4]).lo <= 0.0 {
                    return None;
                }
            }
            let dp = derivative(&end_[3]).and_then(|x| intersect(&x, &end_[4].sub(&pt(1.0))))?;
            Some((end_[2].sub(j), dp, end_[5]))
        })
    }

    /// Order-2 Taylor form on J = [lo, hi] (m its midpoint): d(J) ⊆ d(m) + d'(m)(J − m) + ½ d''(J)(J − m)²,
    /// d'(J) ⊆ d'(m) + d''(J)(J − m). The direct enclosure of d' pays ∫|∂²g| dθ · |J| (no cancellation along the
    /// turn); here only |d''(J)| · |J| is paid, d'' being the true second derivative plus O(|J|).
    pub fn taylor2(&self, lo: f64, hi: f64) -> Option<(Iv, Iv)> {
        let m = 0.5 * (lo + hi);
        let (dm, dpm, _) = self.displacement2(&pt(m))?;
        let (dj, dpj, ddj) = self.displacement2(&Iv { lo, hi })?;
        let h = Iv { lo, hi }.sub(&pt(m));
        let h2 = Iv { lo: 0.0, hi: h.lo.abs().max(h.hi.abs()) }.mul(&Iv { lo: 0.0, hi: h.lo.abs().max(h.hi.abs()) });
        let d = dm.add(&dpm.mul(&h)).add(&ddj.mul(&h2).mul(&pt(0.5)));
        let dp = dpm.add(&ddj.mul(&h));
        Some((intersect(&d, &dj)?, intersect(&dp, &dpj)?))
    }

    fn turn(&self, u0: &[Iv]) -> Option<(Vec<(Vec<Iv>, Iv)>, Vec<Iv>)> {
        self.turn_with(&self.field, u0)
    }

    fn turn_with(&self, field: &Field, u0: &[Iv]) -> Option<(Vec<(Vec<Iv>, Iv)>, Vec<Iv>)> {
        let duration = two_pi();
        let mut n_steps = self.rules.steps_per_turn;
        // first success: up to two doublings of the number of steps (a box that fails is cheaper to split)
        let mut best = None;
        for _ in 0..=self.rules.doublings.min(2) {
            if let Some(t) = self.turn_n(field, u0, &duration, n_steps) {
                best = Some(t);
                break;
            }
            n_steps *= 2;
        }
        let mut best = best?;
        // then the rule of THEORIE-RETOUR §7 ter.3 (step 1, in time): halve the step while it halves the width of
        // the result (truncation error dominates); stop as soon as rounding or the width of the data dominates
        let width = |u: &[Iv]| u[2..].iter().map(|x| x.hi - x.lo).sum::<f64>();
        let scale = |u: &[Iv]| u[2..].iter().map(|x| x.lo.abs().max(x.hi.abs())).sum::<f64>();
        for _ in 0..self.rules.doublings.min(2) {
            // already at the rounding level of the values: halving the step cannot help
            if width(&best.1) <= 1e3 * f64::EPSILON * scale(&best.1) {
                break;
            }
            n_steps *= 2;
            match self.turn_n(field, u0, &duration, n_steps) {
                Some(t) if width(&t.1) < 0.5 * width(&best.1) => best = t,
                _ => break,
            }
        }
        Some(best)
    }

    fn turn_n(&self, field: &Field, u0: &[Iv], duration: &Iv, n_steps: usize) -> Option<(Vec<(Vec<Iv>, Iv)>, Vec<Iv>)> {
        let h = (duration.lo / n_steps as f64).next_down();
        let hh = Iv { lo: h, hi: h };
        let mut u = u0.to_vec();
        let mut tubes = Vec::with_capacity(n_steps);
        for k in 0..n_steps {
            let (hk, t) = if k + 1 < n_steps {
                (hh, hh.mul(&pt((k + 1) as f64)))
            } else {
                (duration.sub(&hh.mul(&pt((n_steps - 1) as f64))), *duration)
            };
            if hk.lo < 0.0 {
                return None;
            }
            let (mut end_, e) = picard::step(field, &u, &hk, &self.rules)?;
            // mean-value step (1-D Lohner) on each component y ∈ {r, v, z} whose equation is y' = g_r·y + (terms free
            // of y): ∂y(h)/∂y(0) = exp ∫₀^h g_r ∈ exp(h·g_r(E)), so y(h) ∈ y_m(h) + exp(h g_r(E))·(y − m), y_m run
            // from the midpoint m (other components kept as boxes). The signed exponent keeps the cancellations of
            // g_r along the turn that the Picard box loses (its width grows like exp ∫|g_r|). Same tube E: still valid.
            let lin: &[usize] = if field.n == 6 { &[2, 4, 5] } else { &[2] };
            if let Some(fe) = field.f(&e) {
                if let Some(v) = derivative(&hk.mul(&fe[3])) {
                    let v = v.add(&pt(1.0));
                    for &i in lin {
                        if u[i].hi > u[i].lo {
                            let m = 0.5 * (u[i].lo + u[i].hi);
                            let mut um = u.clone();
                            um[i] = pt(m);
                            if let Some((em, _)) = picard::step(field, &um, &hk, &self.rules) {
                                let y = em[i].add(&v.mul(&u[i].sub(&pt(m))));
                                end_[i] = intersect(&end_[i], &y)?;
                            }
                        }
                    }
                }
            }
            let (c, s) = cos_sin(&t);
            end_[0] = intersect(&end_[0], &c)?;
            end_[1] = intersect(&end_[1], &s)?;
            tubes.push((e, hk));
            u = end_;
        }
        Some((tubes, u))
    }

    /// Exact number of zeros of d on [a, b] (0 < a < b), or on ]0, b] if a = 0 (the focus itself excluded).
    pub fn count(&self, a: f64, b: f64) -> Count {
        // tests on one piece, given d(J), d'(J) and d(m): sign of d (no zero), then interval Newton
        // N = m − d(m)/d'(J) (N ⊂ J: exactly one zero; N ∩ J = ∅: none). Returns Some(zeros) when decided.
        let decide = |lo: f64, hi: f64, dj: &Iv, dpr: &Iv, dm: Option<Iv>| -> Option<usize> {
            if dj.lo > 0.0 || dj.hi < 0.0 {
                return Some(0);
            }
            if dpr.lo > 0.0 || dpr.hi < 0.0 {
                let n = pt(0.5 * (lo + hi)).sub(&div(&dm?, dpr)?);
                if n.hi < lo || n.lo > hi {
                    return Some(0);
                } else if lo < n.lo && n.hi < hi {
                    return Some(1);
                }
            }
            None
        };
        let mut stack = vec![(a, b, 0usize)];
        let (mut zeros, mut pieces, mut remainder) = (0usize, 0usize, vec![]);
        while let Some((lo, hi, k)) = stack.pop() {
            let m = 0.5 * (lo + hi);
            let mut done = None;
            if lo == 0.0 {
                // the focus: d(0) = 0; if d' has a strict sign on [0, hi], d ≠ 0 on ]0, hi] (no cycle)
                if let Some(dp) = self.displacement(&Iv { lo, hi }) {
                    if dp.ln_v.lo > 0.0 || dp.ln_v.hi < 0.0 {
                        done = Some(0);
                    }
                }
            } else if let Some((dj, dpr)) = self.taylor2(lo, hi) {
                // order 2 (THEORIE-RETOUR §7 bis): d(J) ⊆ d(m) + d'(m)(J − m) + ½ d''(J)(J − m)²
                done = decide(lo, hi, &dj, &dpr, self.displacement2(&pt(m)).map(|x| x.0));
            } else if let Some(dp) = self.displacement(&Iv { lo, hi }) {
                // order 1 when the second-order run fails: mean-value form d(J) ⊆ d(m) + d'(J)·(J − m)
                if let (Some(dpr), Some(dm)) = (derivative(&dp.ln_v), self.displacement(&pt(m))) {
                    let dj = intersect(&dm.d.add(&dpr.mul(&Iv { lo, hi }.sub(&pt(m)))), &dp.d).unwrap_or(dp.d);
                    done = decide(lo, hi, &dj, &dpr, Some(dm.d));
                }
            }
            if let Some(z) = done {
                zeros += z;
                pieces += 1;
            } else if k >= self.rules.count_depth {
                remainder.push((lo, hi));
            } else {
                stack.push((m, hi, k + 1));
                stack.push((lo, m, k + 1));
            }
        }
        Count { zeros: if remainder.is_empty() { Some(zeros) } else { None }, pieces, unresolved: remainder }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// ẋ = μx − y − x r², ẏ = x + μy − y r²: r' = μr − r³ in time θ, solved in closed form (Bernoulli). The order-2
    /// Taylor form must contain the true d and d', and its d' must be tighter than the order-1 enclosure
    /// (here d'' is large and the order-1 run already keeps the signed exponent, so the gain is small; for a weak
    /// cycle it is ≈ C/|d''|, THEORIE-RETOUR §7 bis).
    #[test]
    fn taylor2_contains_closed_form() {
        let mu = 0.1;
        let p = [((1, 0), pt(mu)), ((0, 1), pt(-1.0)), ((3, 0), pt(-1.0)), ((1, 2), pt(-1.0))];
        let q = [((1, 0), pt(1.0)), ((0, 1), pt(mu)), ((2, 1), pt(-1.0)), ((0, 3), pt(-1.0))];
        let ret = Return::new_one(&p, &q).unwrap();
        let e = (2.0 * mu * std::f64::consts::TAU).exp();
        let r1 = |r0: f64| (mu * r0 * r0 * e / (mu + r0 * r0 * (e - 1.0))).sqrt();
        let (x, w) = (0.2, 1e-5);
        let (d, dp) = ret.taylor2(x - w, x + w).unwrap();
        for t in [-1.0, -0.3, 0.0, 0.5, 1.0] {
            let s = x + t * w;
            let h = 1e-7;
            let dd = (r1(s + h) - r1(s - h)) / (2.0 * h) - 1.0;
            assert!(d.lo - 1e-12 <= r1(s) - s && r1(s) - s <= d.hi + 1e-12, "{d:?}");
            assert!(dp.lo - 1e-7 <= dd && dd <= dp.hi + 1e-7, "{dp:?} {dd}");
        }
        let one = ret.displacement(&Iv { lo: x - w, hi: x + w }).unwrap();
        let w1 = derivative(&one.ln_v).unwrap();
        assert!(dp.hi - dp.lo <= w1.hi - w1.lo, "order 2 {dp:?} order 1 {w1:?}");
    }

    #[test]
    fn elementary_functions_contain_libm() {
        for &t in &[0.0, 0.5, 1.0, 3.0, std::f64::consts::TAU] {
            let (c, s) = cos_sin(&pt(t));
            assert!(c.lo <= t.cos() + 1e-15 && t.cos() - 1e-15 <= c.hi && c.hi - c.lo < 1e-13, "{t} {c:?}");
            assert!(s.lo <= t.sin() + 1e-15 && t.sin() - 1e-15 <= s.hi && s.hi - s.lo < 1e-13, "{t} {s:?}");
        }
        for &y in &[-3.0, -0.1, 0.0, 0.7, 3.0] {
            let e = exp_point(y);
            assert!(
                e.lo <= y.exp() * (1.0 + 1e-15) && y.exp() * (1.0 - 1e-15) <= e.hi && e.hi - e.lo < 1e-12,
                "{y} {e:?}"
            );
        }
        assert!(derivative(&pt(3.5)).is_none());
    }
}
