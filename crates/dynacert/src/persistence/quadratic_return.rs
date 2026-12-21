//! Mean and spatial tail bounds for a quadratic return recurrence.
//! The analytic hypotheses and physical sensor are specified in QUADRATIC_RETURN.md.
use super::sofic_entropy;
use crate::api::q;
use rug::{Integer, Rational as Q};
use serde_json::{json, Value};

struct Data {
    low: Q,
    high: Q,
    decay: Q,
    forcing: Q,
}
struct Bounds {
    mean: Q,
    tail: Q,
    gap: Q,
}
struct Rules;
impl Rules {
    // At D=12 the degree-seven Taylor minorant of exp(D/2) exceeds 256.
    const DEGREE: usize = 7;
}

fn pair(v: &Value) -> Result<&[Value], String> {
    v.as_array().filter(|a| a.len() == 2).map(Vec::as_slice).ok_or("pair expected".into())
}
fn frequency(v: &Value) -> Result<Q, String> {
    let a = pair(v)?;
    let n = a[0].as_u64().ok_or("nonnegative numerator expected")?;
    let m = a[1].as_u64().ok_or("positive denominator expected")?;
    if m == 0 || n > m {
        return Err("invalid frequency".into());
    }
    Ok(Q::from((n, m)))
}

fn decay_bound(diffusion: Q) -> Result<Q, String> {
    if diffusion <= 0 {
        return Err("positive diffusion lower bound expected".into());
    }
    let mut term = Q::from(1);
    let mut sum = term.clone();
    for j in 1..=Rules::DEGREE {
        term *= &diffusion;
        term /= 2 * j;
        sum += &term;
    }
    Ok(sum.recip())
}

impl Data {
    fn parse(d: &Value) -> Result<Self, String> {
        let a = pair(&d["offset"])?;
        let (low, high) = (q(&a[0])?, q(&a[1])?);
        if low <= 0 || high < low {
            return Err("ordered positive offset interval expected".into());
        }
        let (decay, forcing) = match d["model"].as_str() {
            Some("scalar")
                if d.get("min_diffusion").is_none()
                    && d.get("forcing_bound").is_none()
                    && d.get("dimension").is_none() =>
            {
                (Q::new(), Q::new())
            }
            Some("neumann") => {
                let dimension = d
                    .get("dimension")
                    .map_or(Some(1), Value::as_u64)
                    .filter(|&n| n > 0)
                    .ok_or("positive spatial dimension expected")?;
                // For b=ceil(log2 d), d exp(-b) <= 1. No tensor grid needed.
                let bits = u64::BITS - (dimension - 1).leading_zeros();
                let residual = q(&d["min_diffusion"])? - 2 * bits;
                let bound = decay_bound(residual)?;
                if bound >= 1 {
                    return Err("insufficient heat decay".into());
                }
                (bound, q(&d["forcing_bound"])?)
            }
            _ => return Err("model must be scalar without spatial data, or neumann".into()),
        };
        if forcing < 0 {
            return Err("absolute forcing bound must be nonnegative".into());
        }
        Ok(Self { low, high, decay, forcing })
    }
    fn envelope(&self, m: &Q) -> Q {
        self.high.clone() + m.clone() * 2
    }
    fn residual(&self, m: &Q) -> Q {
        self.decay.clone() * 2 * self.envelope(m) / (Q::from(1) - &self.decay) + &self.forcing
    }
    fn lower(&self, m: &Q, r: &Q) -> Q {
        self.low.clone() - m.clone() * 2 - (self.decay.clone() * r).square()
    }
    fn propose(&self) -> Result<Bounds, String> {
        // Integral upper bounds and a half-integral lower bound suffice here.
        let a: Q = self.high.clone() + 1;
        let mut mean: Q = Q::from(Integer::from(a.numer() / a.denom()).sqrt()) + 1;
        if mean.clone().square() < self.envelope(&mean) {
            mean += 1;
        }
        let tail = (self.residual(&mean) / (Q::from(1) - self.decay.clone().square().square())).ceil();
        let lower: Q = self.lower(&mean, &tail) * 4;
        if lower <= 0 {
            return Err("no positive sign gap certified".into());
        }
        let gap = Q::from(Integer::from(lower.numer() / lower.denom()).sqrt()) / 2;
        Ok(Bounds { mean, tail, gap })
    }
    fn check(&self, b: &Bounds) -> Result<Value, String> {
        let Bounds { mean: m, tail: r, gap: h } = b;
        let q2 = self.decay.clone().square();
        let q4 = q2.clone().square();
        if m <= &1
            || r < &0
            || h <= &0
            || m.clone().square() < self.envelope(m)
            || q4.clone() * r + self.residual(m) > *r
            || self.lower(m, r) < h.clone().square()
        {
            return Err("unproved global bound or sign separation".into());
        }
        let theta: Q = q4.clone() + (m.clone() * 2 + r) * &q2;
        if theta.clone() * 2 >= 1 || theta.clone() * r + &self.forcing > *r {
            return Err("tail estimate inconclusive".into());
        }
        let mean_rate: Q = (q2.clone() * r + 1) / h;
        let tail_rate: Q = q4 + q2 * 2 * (r.clone() * 2 + m);
        let rate = std::cmp::max(mean_rate, tail_rate);
        if rate >= 1 {
            return Err("contraction not proved".into());
        }
        Ok(json!({"mean_bound":m.to_string(),"tail_bound":r.to_string(),"sign_gap":h.to_string(),
            "heat_bound":self.decay.to_string(),"tail_factor":theta.to_string(),"contraction":rate.to_string()}))
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let data = Data::parse(d)?;
    let bounds = data.propose()?;
    let witness = data.check(&bounds)?;
    let pair = pair(&d["frequency_interval"])?;
    let (a, b) = (frequency(&pair[0])?, frequency(&pair[1])?);
    if b < a {
        return Err("reversed frequency interval".into());
    }
    let p = Q::from((1, 2)).clamp(&a, &b);
    // Reuse the synchronous-quotient entropy certificate with identity labels.
    let binary = sofic_entropy::frequency_json(&json!({"task":"search","vertices":1,
        "relation_vertices":1,"source":[[0,0,0],[0,0,1]],"relation":[[0,0,0,0],[0,0,1,1]],
        "event":[1],"frequency":[p.numer().to_u64(),p.denom().to_u64()]}))?;
    let mut terms = binary["entropy_terms"].clone();
    for term in terms.as_array_mut().ok_or("missing entropy terms")? {
        term["weight"] = json!((q(&term["weight"])? / 2u32).to_string());
    }
    let certificate = json!({"model":d["model"],"dimension":d["dimension"],"offset":d["offset"],"min_diffusion":d["min_diffusion"],
        "forcing_bound":d["forcing_bound"],"frequency_interval":pair,"bounds":witness,
        "binary":binary["certificate"],"period":2});
    match d["task"].as_str() {
        Some("search") => (),
        Some("verify") if d["certificate"] == certificate => (),
        Some("verify") => return Err("quadratic return certificate differs from reconstruction".into()),
        _ => return Err("task must be search or verify".into()),
    }
    Ok(json!({"scope":"stationary_entropy_given_quadratic_return_model","verdict":"proved",
        "attaining_positive_frequency":p.to_string(),"entropy_terms_per_time":terms,"certificate":certificate}))
}
