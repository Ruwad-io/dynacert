//! Relative scalar ODE estimate on a logarithmic segment of arbitrary length.
//! See h3-identite-complete/ROLLE.md. No trajectory or jet is inferred here.
use crate::api::q;
use rug::{ops::Pow, Rational as R};
use serde_json::{json, Value};

pub(crate) fn call(d: &Value) -> Result<Value, String> {
    if d.as_object()
        .ok_or("object expected")?
        .keys()
        .any(|k| !matches!(k.as_str(), "order" | "rate_bound" | "decay" | "left" | "right"))
    {
        return Err("unsupported dulac_rolle field".into());
    }
    let n = d["order"].as_u64().filter(|v| (1..=64).contains(v)).ok_or("order must be 1 to 64")? as u32;
    let b = q(&d["rate_bound"])?;
    let sigma = q(&d["decay"])?;
    let left = q(&d["left"])?;
    let right = q(&d["right"])?;
    if sigma <= 0 || [&b, &left, &right].iter().any(|x| **x < 0) {
        return Err("positive decay and nonnegative bounds required".into());
    }
    if [&b, &left, &right, &sigma].iter().any(|r| r.numer().significant_bits().max(r.denom().significant_bits()) > 256)
    {
        return Err("bound exceeds 256 bits".into());
    }
    let two = left != 0 && right != 0;
    let factor = (left + right) * (b + 1u32).pow(n - 1) / &sigma;
    let mut max = R::new();
    let mut index = 0;
    for k in 1..n {
        // Geometric finite sum, valid also at k = sigma.
        let ratio = R::from(k) / &sigma;
        let m = k * (n - k);
        let theta = if ratio == 1 {
            factor.clone() * (m + 1)
        } else {
            factor.clone() * (ratio.clone().pow(m + 1) - 1u32) / (ratio - 1u32)
        };
        if theta > max {
            max = theta;
            index = k;
        }
    }
    let gap = R::from(1) - max.clone() * 2u32;
    let mut out = json!({"proved":gap>0,"order":n,"scope":"conditional_relative_ode",
 "conditional_on":["nonvanishing_jet","real_constant_rates","relative_residual_bound"],
 "worst_exterior_order":index,"theta_upper":max.to_string(),"gap":gap.to_string(),"subdivisions":0});
    if gap > 0 {
        out["zeros_upper_with_multiplicity"] = json!(if two { 2 * (n - 1) } else { n - 1 });
    }
    Ok(out)
}
