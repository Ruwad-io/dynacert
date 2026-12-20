//! A transverse simultaneous zero of the first n focal values.
//! Rotate at unit frequency and vary n distinct Cartesian coefficients.
//! Use the same recurrence for exact residuals and interval derivatives.
use super::{complex_form, focal_values, origin, Dual, Field, QI};
use crate::api::q;
use crate::arith::{Iv, Num};
use crate::witness::{self, IvGrad, System};
use rug::Rational;
use serde_json::{json, Value};
use std::ops::{Add, Mul, Neg, Sub};

#[derive(Clone, Copy)]
struct Rect(Iv, Iv);
impl Add for Rect {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self(self.0.add(&b.0), self.1.add(&b.1))
    }
}
impl Sub for Rect {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self(self.0.sub(&b.0), self.1.sub(&b.1))
    }
}
impl Mul for Rect {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self(self.0.mul(&b.0).sub(&self.1.mul(&b.1)), self.0.mul(&b.1).add(&self.1.mul(&b.0)))
    }
}
impl Neg for Rect {
    type Output = Self;
    fn neg(self) -> Self {
        Self(self.0.neg(), self.1.neg())
    }
}
impl Field for Rect {
    fn zero() -> Self {
        Self(Iv::zero(), Iv::zero())
    }
    fn one() -> Self {
        Self::from_int(1)
    }
    fn i() -> Self {
        Self(Iv::zero(), Self::one().0)
    }
    fn conj(&self) -> Self {
        Self(self.0, self.1.neg())
    }
    fn inv(&self) -> Option<Self> {
        // Only real integer divisors occur in the homological equation.
        if self.1.lo != 0. || self.1.hi != 0. {
            return None;
        }
        Some(Self(crate::flow::jet::div(&Self::one().0, &self.0)?, Iv::zero()))
    }
    fn from_rat(x: &Rational) -> Option<Self> {
        Some(Self(Iv::from_q(x), Iv::zero()))
    }
    fn is_zero(&self) -> bool {
        [self.0, self.1].iter().all(|x| x.lo == 0. && x.hi == 0.)
    }
    fn from_int(n: i64) -> Self {
        Self::from_rat(&Rational::from(n)).unwrap()
    }
}

struct Focal {
    table: Vec<Vec<Dual<QI>>>,
    n: usize,
}
impl Focal {
    fn at<K: Field>(&self, x: &[K], lift: impl Fn(&QI) -> K, grad: bool) -> Vec<Dual<K>> {
        let m = if grad { self.n } else { 0 };
        let table: Vec<Vec<_>> = self
            .table
            .iter()
            .map(|row| {
                row.iter()
                    .map(|c| {
                        let mut v = lift(&c.v);
                        for (g, t) in c.g.iter().zip(x) {
                            if !g.is_zero() {
                                v = v + lift(g) * t.clone();
                            }
                        }
                        Dual { v, g: c.g.iter().take(m).map(&lift).collect() }
                    })
                    .collect()
            })
            .collect();
        focal_values(&table, m, self.n).expect("integer divisors")
    }
}
impl System for Focal {
    fn dim(&self) -> usize {
        self.n
    }
    fn evaluate(&self, x: &[Iv]) -> Vec<IvGrad> {
        let r: Vec<_> = x.iter().map(|v| Rect(*v, Iv::zero())).collect();
        self.at(&r, |z| Rect(Iv::from_q(&z.re), Iv::from_q(&z.im)), true)
            .into_iter()
            .map(|c| IvGrad { v: c.v.1, d: c.g.into_iter().map(|v| v.1).collect() })
            .collect()
    }
    fn evaluate_exact(&self, x: &[Rational]) -> Option<Vec<Rational>> {
        let r: Vec<_> = x.iter().map(|t| QI::from_rat(t).unwrap()).collect();
        Some(self.at(&r, Clone::clone, false).into_iter().map(|c| c.v.im).collect())
    }
}

pub(crate) fn call(input: &Value) -> Result<Value, String> {
    if input["m"] != 1 {
        return Err("one radial parameter expected".into());
    }
    let field = origin::rotation(input)?;
    let eps = q(&input["coefficient_radius"])?;
    if eps <= 0 {
        return Err("positive width required".into());
    }
    let mut directions = vec![];
    let mut center = vec![];
    let mut radii = vec![];
    let rows = input["slice"].as_array().ok_or("slice required")?;
    if !(1..=6).contains(&rows.len()) {
        return Err("one to six directions expected".into());
    }
    for row in rows {
        if row.as_array().map(Vec::len) != Some(5) {
            return Err("expected [axis,i,j,offset,radius]".into());
        }
        let axis = match row[0].as_str() {
            Some("P") => false,
            Some("Q") => true,
            _ => return Err("expected P or Q".into()),
        };
        let exp = |v: &Value| v.as_u64().filter(|n| *n <= 3).map(|n| n as usize).ok_or("invalid power");
        let dir = (exp(&row[1])?, exp(&row[2])?, axis);
        if !(2..=3).contains(&(dir.0 + dir.1)) || directions.contains(&dir) {
            return Err("distinct nonlinear directions required".into());
        }
        let (m, r) = (q(&row[3])?, q(&row[4])?);
        if r <= 0 || m.clone().abs() + &r > eps {
            return Err("invalid slice bounds".into());
        }
        directions.push(dir);
        center.push(m);
        radii.push(r);
    }
    let table = complex_form(&field[0], &field[1], &directions).ok_or("invalid nonlinear field")?;
    let f = Focal { table, n: rows.len() };
    let report = witness::krawczyk(&f, &center, Some(&radii), None, &[], &witness::Rules::standard())?;
    // Strict inclusion implies ||I-YJ|| < 1 in the radius-weighted
    // infinity norm, hence full rank throughout the tested slice.
    Ok(json!({"proved":report.proved,"rank":report.proved.then_some(f.n),"slice":rows,
        "parameter":0,"coefficient_radius":input["coefficient_radius"],
        "krawczyk":report.k.iter().map(|x|[x.lo,x.hi]).collect::<Vec<_>>()}))
}
