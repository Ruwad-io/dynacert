//! Conditional Rolle bound for a Newton-Hermite expansion in the exponent.
//! The caller supplies the expansion, a lower bound on |c_N|, and bounds
//! |(x d/dx)^j R| <= M_j x^(alpha_N+sigma). No ODE is validated here.
//! See h3-dulac-g for the identity, multiplicities and external hypotheses.
use super::rational_box;
use crate::api::q;
use rug::{ops::Pow, Rational as R};
use serde_json::{json, Value};

const MAX_ORDER: usize = 64;
const MAX_POWER: u32 = 4096;
const MAX_BITS: u32 = 4096;
const POWER_BUDGET: u64 = 131_072;

fn bits(x: &R) -> u64 {
    u64::from(x.numer().significant_bits().max(x.denom().significant_bits()))
}

pub(crate) fn call(d: &Value) -> Result<Value, String> {
    if d.as_object()
        .ok_or("object expected")?
        .keys()
        .any(|k| !matches!(k.as_str(), "nodes" | "leading_lower" | "eta" | "sigma" | "euler_bounds"))
    {
        return Err("unsupported dulac_chain field".into());
    }
    let size = d["nodes"].as_array().ok_or("nodes: expected exponent intervals")?.len();
    if !(1..=MAX_ORDER + 1).contains(&size) {
        return Err("expected 1 to 65 nodes".into());
    }
    let n = size - 1;
    let nodes = rational_box(&d["nodes"], size)?;
    let eta = q(&d["eta"])?;
    let sigma = q(&d["sigma"])?;
    let a = q(&d["leading_lower"])?;
    let bounds = d["euler_bounds"]
        .as_array()
        .filter(|v| v.len() == size)
        .ok_or("one Euler bound per order including zero required")?
        .iter()
        .map(q)
        .collect::<Result<Vec<_>, _>>()?;
    if eta <= 0 || eta > 1 || sigma <= 0 || a <= 0 || bounds.iter().any(|m| *m < 0) {
        return Err("expected 0 < eta <= 1, sigma > 0, leading_lower > 0 and nonnegative Euler bounds".into());
    }
    if [&eta, &sigma, &a]
        .into_iter()
        .chain(&bounds)
        .chain(nodes.iter().flat_map(|(l, h)| [l, h]))
        .any(|x| bits(x) > u64::from(MAX_BITS))
    {
        return Err("rational input exceeds 4096 bits".into());
    }
    let power = |v: &rug::Integer| {
        v.to_u32().filter(|&k| k <= MAX_POWER).ok_or("reduced sigma numerator and denominator must be at most 4096")
    };
    let (p, s) = (power(sigma.numer())?, power(sigma.denom())?);

    // Ascending majorants of the coefficients of prod_{i<N} (E-alpha_i).
    // Do not include the last node, whose power cancels against the tail.
    let mut coeff = vec![R::from(1)];
    for (lo, hi) in &nodes[..n] {
        let b = lo.clone().abs().max(hi.clone().abs());
        coeff.push(R::new());
        for i in (1..coeff.len()).rev() {
            coeff[i] = R::from(&coeff[i] * &b) + &coeff[i - 1];
        }
        coeff[0] *= b;
    }
    let cost: R = coeff.iter().zip(&bounds).map(|(c, m)| R::from(c * m)).sum();
    if bits(&a) * u64::from(s) + bits(&cost) * u64::from(s) + bits(&eta) * u64::from(p) > POWER_BUDGET {
        return Err("exact power comparison exceeds bit budget".into());
    }
    // Both sides are nonnegative. This difference has the required sign;
    // it is not the unpowered gap in the annihilated displacement.
    let gap = a.pow(s) - cost.clone().pow(s) * eta.pow(p);
    let mut out = json!({
        "proved":gap > 0, "scope":"conditional_displacement_zeros",
        "conditional_on":["newton_hermite_expansion","leading_lower_bound","euler_remainder_bounds"],
        "order":n, "coefficient_bounds":coeff.iter().map(ToString::to_string).collect::<Vec<_>>(),
        "remainder_cost":cost.to_string(), "powered_gap":gap.to_string(), "subdivisions":0
    });
    if gap > 0 {
        out["zeros_upper_with_multiplicity"] = json!(n);
    } else {
        out["reason"] = json!("insufficient strict margin");
    }
    Ok(out)
}
