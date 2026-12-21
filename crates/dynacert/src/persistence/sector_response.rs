//! Sharp conditional radius for a two-block quadratic bound with one driven sector.
//! Cubic formula for proposals only. The judge uses rational inequalities.
use super::{binary::fields, local_repair::approx};
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};

fn positive(v: &Value) -> Result<Q, String> {
    if v.as_str().is_some_and(|s| s.len() > 128) {
        return Err("coefficient too long".into());
    }
    let x = q(v)?;
    if x <= 0 {
        return Err("positive rational expected".into());
    }
    Ok(x)
}
struct Problem {
    a: Q,
    b: Q,
    c: Q,
    j2: Q,
    r: Q,
}
impl Problem {
    fn propose(&self) -> Value {
        // t^3+3pt=2h has one positive root. Use its real closed form.
        let p = (2. - (self.b.clone() / &self.a).to_f64()) / 3.;
        let h = (self.c.clone() / &self.a).to_f64();
        let delta = h * h + p.powi(3);
        let t = if delta >= 0. {
            let u = (h + delta.sqrt()).cbrt();
            u - p / u
        } else {
            let s = (-p).sqrt();
            2. * s * ((h / s.powi(3)).clamp(0., 1.).acos() / 3.).cos()
        };
        let k = self.j2.to_f64().sqrt() / (2. * t.hypot(1.));
        let compact = |x: f64| {
            approx(x, 1e-12).filter(|v| v > &0 && v.to_string().len() <= 128).unwrap_or_else(|| Q::from(1)).to_string()
        };
        json!({"ratio":compact(t),"multiplier":compact(k)})
    }

    fn judge(&self, w: &Value) -> Result<Value, String> {
        fields(w, &["ratio", "multiplier"])?;
        let t = positive(&w["ratio"])?;
        let k = positive(&w["multiplier"])?;
        let two = self.r.clone() * 2u32;
        let a = two.clone() * &self.a - &k;
        let b = two.clone() * &self.b - &k - self.j2.clone() / (k.clone() * 4u32);
        let det = a.clone() * &b - (two.clone() * &self.c).square();
        let z = self.a.clone() * t.clone().square() - self.c.clone() * 2u32 * &t + &self.b;
        let excess = self.j2.clone() * (t.clone().square() + 1u32) - (two * z).square();
        let verdict = if a > 0 && det > 0 {
            "below"
        } else if excess > 0 {
            "above"
        } else {
            "inconclusive"
        };
        Ok(json!({"verdict":verdict,"leading":a.to_string(),"determinant":det.to_string(),
            "direction_excess":excess.to_string(),"certificate":w}))
    }
}
pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys = ["task", "original", "added", "coupling", "force_squared", "radius", "certificate"];
    let p = Problem {
        a: positive(&d["original"])?,
        b: positive(&d["added"])?,
        c: positive(&d["coupling"])?,
        j2: positive(&d["force_squared"])?,
        r: positive(&d["radius"])?,
    };
    if p.a.clone() * &p.b <= p.c.clone().square() {
        return Err("positive definite comparison required".into());
    }
    match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys[..6])?;
            p.judge(&p.propose())
        }
        Some("verify") => {
            fields(d, &keys)?;
            p.judge(&d["certificate"])
        }
        _ => Err("expected search or verify".into()),
    }
}
