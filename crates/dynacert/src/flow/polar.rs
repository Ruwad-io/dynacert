//! Certified first return around a focus of a planar polynomial field ẋ = P, ẏ = Q (linear part a positive
//! rotation). Variables (c, s, r) = (cos θ, sin θ, r), time θ: c' = −s, s' = c, r' = R / T with
//! R = (xP + yQ)/r, T = (xQ − yP)/r² (polynomials in c, s, r). Requires T > 0 on each tube (otherwise NotConcluded).
//! Displacement d(r0) = r(2π; r0) − r0 on the ray θ = 0; d'(r0) = exp(∫_0^{2π} ∂_r(R/T) dθ) − 1, integral
//! enclosed on the tubes (scalar variational equation, solved explicitly).
//! `count`: exact number of zeros of d on [a, b] (cycles crossing this segment of the ray, all simple), by
//! splitting: piece without zero (0 ∉ d(J)), or strictly monotone piece with interval Newton
//! (N = m − d(m)/d'(J) ⊂ J: exactly one zero; N ∩ J = ∅: none), or certain signs at both ends.
use super::jet::{derive, div, eval, from_, pt};
use super::{integrate_box, two_pi, without_panic, Field, Rules};
use crate::arith::{Iv, Num};
use crate::poly::Poly;

pub struct Return {
    field: Field,
    r: Poly<Iv>,
    t: Poly<Iv>,
    dr: Poly<Iv>,
    dt: Poly<Iv>,
    rules: Rules,
}

#[derive(Clone, Debug)]
pub struct Displacement {
    /// r(2π) − r0, for r0 in the starting interval
    pub d: Iv,
    /// ∫ ∂_r(R/T) dθ; d' = exp(ln_v) − 1
    pub ln_v: Iv,
}

#[derive(Clone, Debug)]
pub struct Count {
    /// exact number of zeros (None if some pieces remain unresolved)
    pub zeros: Option<usize>,
    pub pieces: usize,
    pub unresolved: Vec<(f64, f64)>,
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
                    rr.push((vec![i + 1, j, d], c));
                    tt.push((vec![i, j + 1, d - 1], c.neg()));
                } else {
                    rr.push((vec![i, j + 1, d], c));
                    tt.push((vec![i + 1, j, d - 1], c));
                }
            }
        }
        let (r, t) = (from_(3, &rr), from_(3, &tt));
        let mc = from_(3, &[(vec![0, 1, 0], pt(-1.0))]);
        let ms = from_(3, &[(vec![1, 0, 0], pt(1.0))]);
        let field = Field { n: 3, num: vec![mc, ms, r.clone()], den: vec![None, None, Some(t.clone())] };
        Ok(Return { dr: derive(&r, 2), dt: derive(&t, 2), field, r, t, rules: Rules::standard() })
    }

    pub fn displacement(&self, j: &Iv) -> Option<Displacement> {
        without_panic(|| self.raw_displacement(j))
    }

    fn raw_displacement(&self, j: &Iv) -> Option<Displacement> {
        let u0 = vec![pt(1.0), pt(0.0), *j];
        let tr = integrate_box(&self.field, &u0, &two_pi(), self.rules.steps_per_turn, &self.rules)?;
        let mut ln_v = Iv::zero();
        for (e, h) in &tr.tubes {
            let tv = eval(&self.t, e);
            if tv.lo <= 0.0 {
                return None;
            }
            let num = eval(&self.dr, e).mul(&tv).sub(&eval(&self.r, e).mul(&eval(&self.dt, e)));
            ln_v = ln_v.add(&div(&num, &tv.mul(&tv))?.mul(h));
        }
        let end_ = match tr.end_ {
            super::Set::BoxDomain(u) => u,
            _ => return None,
        };
        Some(Displacement { d: end_[2].sub(j), ln_v })
    }

    fn sign(&self, x: f64) -> Option<i32> {
        let d = self.displacement(&pt(x))?.d;
        if d.lo > 0.0 {
            Some(1)
        } else if d.hi < 0.0 {
            Some(-1)
        } else {
            None
        }
    }

    /// Exact number of zeros of d on [a, b] (0 < a < b), or on ]0, b] if a = 0 (the focus itself excluded).
    pub fn count(&self, a: f64, b: f64) -> Count {
        let mut stack = vec![(a, b, 0usize)];
        let (mut zeros, mut pieces, mut remainder) = (0usize, 0usize, vec![]);
        while let Some((lo, hi, k)) = stack.pop() {
            let mut done = false;
            if let Some(dp) = self.displacement(&Iv { lo, hi }) {
                if lo == 0.0 {
                    // the focus: d(0) = 0; if d' has a strict sign on [0, hi], d ≠ 0 on ]0, hi] (no cycle)
                    done = dp.ln_v.lo > 0.0 || dp.ln_v.hi < 0.0;
                } else if dp.d.lo > 0.0 || dp.d.hi < 0.0 {
                    done = true;
                } else if (dp.ln_v.lo > 0.0 || dp.ln_v.hi < 0.0) && dp.ln_v.hi < 0.5 {
                    // d' = e^{ln v} − 1 ∈ [ln.lo, ln.hi / (1 − ln.hi)] (x ≤ e^x − 1 ≤ x/(1 − x) for x < 1)
                    let dmax = div(&pt(dp.ln_v.hi), &pt(1.0).sub(&pt(dp.ln_v.hi))).map(|x| x.hi);
                    let m = 0.5 * (lo + hi);
                    if let (Some(dmax), Some(dm)) = (dmax, self.displacement(&pt(m))) {
                        let dpr = Iv { lo: dp.ln_v.lo.next_down(), hi: dmax };
                        if dpr.lo > 0.0 || dpr.hi < 0.0 {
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
                    if !done {
                        if let (Some(sa), Some(sb)) = (self.sign(lo), self.sign(hi)) {
                            if sa != sb {
                                zeros += 1;
                            }
                            done = true;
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
