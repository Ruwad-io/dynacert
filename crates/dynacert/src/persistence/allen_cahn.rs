//! Signed mean for u_t = u_xx/2 + u - u^3 + f0 + f1 cos(x) on the circle.
//! The very same bound holds for every orthogonal Fourier truncation m >= 1.
//! See ALLEN_CAHN.md. No trajectory samples or integration enter the check.
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};

pub fn call_json(d: &Value) -> Result<Value, String> {
    let c = q(&d["constant"])?;
    let b = q(&d["cosine"])?;
    let f0 = q(&d["force_constant"])?;
    let f1 = q(&d["force_cosine"])?;
    let threshold = q(&d["threshold"])?;
    let t = q(&d["step"])?;
    let r = q(&d["noise"])?;
    if t <= 0 || r < 0 {
        return Err("step must be positive and noise nonnegative".into());
    }
    let floor = c.clone().abs() - b.clone().abs();
    let alpha = floor.clone().square() * Q::from((3, 4)) - Q::from(1);
    if floor <= 0 || alpha <= 0 {
        return Err("reference profile lacks a positive coercivity bound".into());
    }
    let c2 = c.clone().square();
    let lambda = c2.clone() * Q::from(3) - Q::from((1, 2));
    let eta = (f0 + c.clone() - c2 * &c).abs()
        + (f1 - lambda * &b).abs()
        + b.clone().square() * (c.abs() * Q::from(3) + b.clone().abs());
    let budget = eta.clone() * &t + &r;
    let gap = b - threshold;
    let ta = t * &alpha;
    let loss = |k: &Q| {
        let slope = Q::from((3, 2)) + k.clone() * Q::from(2) * &budget;
        slope.square() / (k.clone() * Q::from(8) * &ta) + k.clone() * &r * &budget
    };
    let k = match d["task"].as_str() {
        Some("search") => {
            let first = if budget == 0 { Q::from(1) / &ta } else { Q::from((3, 4)) / &budget };
            // Multiply the certified margin by k. Its sign is that of -a+p*k-q*k^2.
            let p = gap.clone() - Q::from((3, 4)) * &budget / &ta;
            if loss(&first) < gap || p <= 0 {
                first
            } else if budget == 0 {
                Q::from((9, 16)) / &ta / p
            } else {
                let twice_q = budget.clone().square() / &ta + Q::from(2) * &r * &budget;
                p / twice_q
            }
        }
        Some("verify") => q(&d["certificate"]["weight"])?,
        _ => return Err("expected task search or verify".into()),
    };
    if k <= 0 {
        return Err("positive weight required".into());
    }
    let margin = gap - loss(&k);
    if d["task"] == "verify" && q(&d["certificate"]["lower"])? != margin {
        return Err("incorrect lower bound".into());
    }
    Ok(json!({
        "outcome": if margin>0 {"proved"} else {"not_concluded"},
        "coercivity": alpha.to_string(), "residual_bound": eta.to_string(),
        "certificate": {"weight":k.to_string(),"lower":margin.to_string()}
    }))
}
