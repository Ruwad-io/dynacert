//! Near a weak focus, subtracting two almost equal radii loses the
//! displacement. Integrate the derivative of an exact Lyapunov polynomial
//! over the already certified tubes instead. No approximate orbit is used.
use super::super::jet::{div, pt};
use crate::api::AffineTerm;
use crate::arith::{Iv, Num};
use crate::focal::{complex_form, focal_form, Dual, Field, QI};
use rug::Rational;

pub(super) struct Potential {
    dh: Vec<Iv>,
    ddh: Vec<Iv>,
    residual: Vec<Iv>,
    derivative: Vec<Iv>,
}

fn norm(row: &[Dual<QI>]) -> Rational {
    row.iter().map(|z| z.v.re.clone().abs() + z.v.im.clone().abs()).sum()
}
fn eval(p: &[Iv], r: Iv) -> Iv {
    p.iter().rev().fold(Iv::zero(), |a, b| a.mul(&r).add(b))
}
fn derivative(p: &[Iv]) -> Vec<Iv> {
    p.iter().enumerate().skip(1).map(|(i, a)| a.mul(&pt(i as f64))).collect()
}
impl Potential {
    pub(super) fn build(terms: [&[AffineTerm]; 2], base: &Rational) -> Option<Self> {
        // Only a reference field with exact unit rotation is eligible.
        let mut nonlinear = [vec![], vec![]];
        for (axis, row) in terms.into_iter().enumerate() {
            let mut linear = [Rational::new(), Rational::new()];
            for ((i, j), a, b) in row {
                let c = Rational::from(b * base) + a;
                if i + j == 1 {
                    linear[*j] += c;
                } else {
                    nonlinear[axis].push((*i, *j, QI::from_rat(&c)?));
                }
            }
            if linear[axis] != 0 || linear[1 - axis] != (if axis == 0 { -1 } else { 1 }) {
                return None;
            }
        }
        let coef = complex_form(&nonlinear[0], &nonlinear[1], &[])?;
        // Degree 40 keeps the two cubic tail terms small on a local disk.
        let (values, f) = focal_form(&coef, 0, 19)?;
        let n = f.len() - 1;
        let mut ray = vec![Iv::zero(); n + 1];
        for (i, row) in f.iter().enumerate() {
            let mut sum = QI::zero();
            for (p, a) in row.iter().enumerate() {
                if a.v.clone().conj() != row[i - p].v {
                    return None;
                }
                sum = sum + a.v.clone();
            }
            ray[i] = Iv::from_q(&sum.re);
        }
        let mut residual = vec![Iv::zero(); n + 3];
        for (i, value) in values.iter().enumerate() {
            // The recurrence divided the field by i. Multiply back by i.
            if value.v.re != 0 {
                return None;
            }
            residual[2 * i + 4] = Iv::from_q(&value.v.im).neg();
        }
        for d in 2..coef.len() {
            let magnitude = norm(&coef[d]);
            for k in n + 2 - d..=n {
                // Degree k in H, degree d in the field. On the unit circle
                // the two complex partials cost p+q=k for z^p conjugate(z)^q.
                let a = Iv::from_q(&(norm(&f[k]) * &magnitude * k)).hi;
                residual[k + d - 1] = residual[k + d - 1].add(&Iv { lo: -a, hi: a });
            }
        }
        let dh = derivative(&ray);
        Some(Self { ddh: derivative(&dh), dh, derivative: derivative(&residual), residual })
    }

    pub(super) fn integrand(&self, r: Iv, v: Iv, w: Iv, wr: Iv) -> Option<[Iv; 2]> {
        let a = div(&eval(&self.residual, r), &w)?;
        let b = div(&eval(&self.derivative, r).sub(&a.mul(&wr)), &w)?;
        Some([a, b.mul(&v)])
    }
    pub(super) fn endpoint(&self, x: Iv, end: Iv, integrals: [Iv; 2]) -> Option<(Iv, Iv)> {
        // h(end)-h(x) = I, h'(end)(1+d')-h'(x)=I'.
        let hull = x.hull(&end);
        let d = div(&integrals[0], &eval(&self.dh, hull))?;
        let dx = div(&integrals[1].sub(&eval(&self.ddh, hull).mul(&d)), &eval(&self.dh, end))?;
        Some((d, dx))
    }
}
