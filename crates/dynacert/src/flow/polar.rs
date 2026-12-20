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
use super::jet::{derive, div, eval, from_, monomials, pt};
use super::{picard, two_pi, without_panic, Field, Rules};
use crate::arith::{Iv, Num};
use crate::poly::Poly;

pub struct Return {
    field: Field,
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
            num: vec![mc, ms, r, from_(4, &num)],
            den: vec![None, None, Some(t.clone()), Some(from_(4, &den))],
        };
        Ok(Return { field, t, rules: Rules::standard() })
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
    fn turn(&self, u0: &[Iv]) -> Option<(Vec<(Vec<Iv>, Iv)>, Vec<Iv>)> {
        let duration = two_pi();
        let mut n_steps = self.rules.steps_per_turn;
        for _ in 0..=self.rules.doublings.min(2) {
            if let Some(t) = self.turn_n(u0, &duration, n_steps) {
                return Some(t);
            }
            n_steps *= 2;
        }
        None
    }

    fn turn_n(&self, u0: &[Iv], duration: &Iv, n_steps: usize) -> Option<(Vec<(Vec<Iv>, Iv)>, Vec<Iv>)> {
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
            let (mut end_, e) = picard::step(&self.field, &u, &hk, &self.rules)?;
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
        let mut stack = vec![(a, b, 0usize)];
        let (mut zeros, mut pieces, mut remainder) = (0usize, 0usize, vec![]);
        while let Some((lo, hi, k)) = stack.pop() {
            let mut done = false;
            if let Some(dp) = self.displacement(&Iv { lo, hi }) {
                let m = 0.5 * (lo + hi);
                if lo == 0.0 {
                    // the focus: d(0) = 0; if d' has a strict sign on [0, hi], d ≠ 0 on ]0, hi] (no cycle)
                    done = dp.ln_v.lo > 0.0 || dp.ln_v.hi < 0.0;
                } else if dp.d.lo > 0.0 || dp.d.hi < 0.0 {
                    done = true;
                } else if let (Some(dpr), Some(dm)) = (derivative(&dp.ln_v), self.displacement(&pt(m))) {
                    // mean-value enclosure d(J) ⊆ d(m) + d'(J)·(J − m): much tighter than the direct enclosure
                    let dj = dm.d.add(&dpr.mul(&Iv { lo, hi }.sub(&pt(m))));
                    if dj.lo > 0.0 || dj.hi < 0.0 {
                        done = true;
                    } else if dpr.lo > 0.0 || dpr.hi < 0.0 {
                        // interval Newton: N = m − d(m)/d'(J); N ⊂ J: exactly one zero; N ∩ J = ∅: none
                        if let Some(qt) = div(&dm.d, &dpr) {
                            let n = pt(m).sub(&qt);
                            if n.hi < lo || n.lo > hi {
                                done = true;
                            } else if lo < n.lo && n.hi < hi {
                                zeros += 1;
                                done = true;
                            }
                        }
                    }
                }
            }
            if done {
                pieces += 1;
            } else if k >= self.rules.count_depth {
                remainder.push((lo, hi));
            } else {
                let m = 0.5 * (lo + hi);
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
