//! Global fold criterion for z' = (lambda I + J) z + X3(z).
//! The log-radius covariance argument is in h3-apres-q03. This judge
//! verifies its six hypotheses uniformly, using exact Fourier bounds.
use crate::api::q;
use crate::focal::{monomial_xy_to_zw, Field, QI};
use rug::{ops::Pow, Rational as R};
use serde_json::{json, Value};

fn norm(z: &QI) -> R {
    z.re.clone().abs() + z.im.clone().abs()
}
fn width(f: &[QI]) -> R {
    f.iter().enumerate().filter(|(k, _)| *k != 2).map(|(_, z)| norm(z)).sum()
}
fn add(f: &mut [QI], i: usize, weight: &R) {
    let c = QI::from_rat(weight).unwrap();
    // z^s zbar^(4-s) = exp(i(2s-4) theta) on the unit circle.
    for (v, t) in f.iter_mut().zip(monomial_xy_to_zw::<QI>(i, 4 - i)) {
        *v = v.clone() + c.clone() * t;
    }
}
pub(crate) fn call(d: &Value) -> Result<Value, String> {
    evaluate(d, false)
}

// The lower-degree uncertainties displace the equilibrium and change the
// frequency. An enclosure at a fixed lambda does not transport folds.
pub(crate) fn full(d: &Value) -> Result<Value, String> {
    evaluate(d, true)
}

fn evaluate(d: &Value, full: bool) -> Result<Value, String> {
    if d.as_object()
        .ok_or("object expected")?
        .keys()
        .any(|k| !(matches!(k.as_str(), "P" | "Q" | "delta" | "coefficient_radius") || (full && k == "lower_radii")))
    {
        return Err("unexpected field for this cubic criterion".into());
    }
    let delta = q(&d["delta"])?;
    let eps = q(&d["coefficient_radius"])?;
    if delta <= 0 || delta > R::from((1, 1000)) || eps < 0 {
        return Err("expected 0 < delta <= 1/1000, nonnegative radius".into());
    }
    let mut cubic = R::new();
    let mut translation = Vec::new();
    let mut a = vec![QI::zero(); 5];
    let mut b = a.clone();
    for (axis, name) in ["P", "Q"].iter().enumerate() {
        let row =
            d[*name].as_array().filter(|r| r.len() == 4).ok_or("cubic coefficients in descending x degree required")?;
        let mut size = eps.clone() * 4u32;
        for (i, c) in row.iter().rev().enumerate() {
            let v = q(c)?;
            size += v.clone().abs();
            add(&mut a, i + 1 - axis, &R::from(&v / &delta));
            add(&mut b, i + axis, &if axis == 0 { -v } else { v });
        }
        cubic = cubic.max(size);
        if full {
            // Row sums of the symmetric matrix representing the quadratic
            // term created by translating this cubic by a unit sup vector.
            let v = |i: usize| q(&row[i]).map(|x| x.abs() + &eps);
            let mixed = v(1)? + v(2)?;
            translation.push(mixed + (v(0)? * 3u32 + v(1)?).max(v(2)? + v(3)? * 3u32));
        }
    }
    let mut normalization = Value::Null;
    let mut lower_ok = true;
    let mut lambda_ok = true;
    let mut exact_diagram = true;
    let mut normalized_eps = eps;
    if full {
        let v = d["lower_radii"]
            .as_array()
            .filter(|v| v.len() == 3)
            .ok_or("constant, linear and quadratic radii required")?;
        let (e0, e1, e2) = (q(&v[0])?, q(&v[1])?, q(&v[2])?);
        if e0 < 0 || e1 < 0 || e2 < 0 {
            return Err("nonnegative radii required".into());
        }
        // ||(lambda I + J)^(-1)||_infinity <= 5/4 for every real lambda.
        // On the square of radius r the nonlinear and error terms have
        // derivative bounded by d1. Their value at zero is at most e0.
        let r = e0.clone() * 4u32;
        let rough = e1.clone() * 2u32 + e2.clone() * 6u32 * &r + cubic.clone() * 3u32 * r.clone().pow(2u32);
        if rough >= R::from((1, 5)) {
            return Ok(json!({"proved":false,"reason":"normalization bound","derivative_error":rough.to_string()}));
        }
        // Tighten the equilibrium enclosure, then use an entrywise bound
        // (only u, v, w and the half trace enter the linear normalization).
        let root = e0.clone() * 5u32 / (R::from(4) - rough * 5u32);
        let d1 = e1.clone() + e2.clone() * 6u32 * &root + cubic.clone() * 3u32 * root.clone().pow(2u32);
        let one = R::from(1);
        // For d<1/5, (1-d-d²)² <= 1-2d. Rationalize
        // (1+w)-frequency in the second column of the linear frame.
        let beta = one.clone() - &d1 - d1.clone().pow(2u32);
        let eta = (d1.clone() * 2u32 + d1.clone().pow(2u32) * 3u32) / (R::from(2) - d1.clone() * 3u32) / &beta;
        let gain = (beta.clone() * (one.clone() - &eta)).recip();
        // Sum of absolute coefficients in each polynomial component.
        let quadratic = (e2.clone() * 3u32 + cubic.clone() * 3u32 * &root) * &gain * (one.clone() + &eta).pow(2u32);
        // The balanced half-turn lemma uses only the radial and angular
        // projections, hence it suffices to bound the squared Euclidean norm.
        let sum: R = translation.iter().map(|t| (e2.clone() * R::from((3, 2)) + t.clone() * &root).pow(2u32)).sum();
        let projection2 = sum * (gain.clone() * 2u32 - 1u32).pow(2u32) * (one.clone() + eta.clone() * 2u32).pow(4u32);
        lower_ok = projection2.clone() * R::from(10).pow(12u32) <= delta.clone() * 144u32;
        normalized_eps += cubic * (gain * (one.clone() + eta).pow(3u32) - 1u32);
        let half = delta.clone() / 2000u32;
        lambda_ok = d1 < half && half.clone() + &d1 < delta.clone() * &beta / 1000u32;
        exact_diagram = e0 == 0 && e1 == 0;
        normalization = json!({"root_radius":root.to_string(),"derivative_error":d1.to_string(),
           "quadratic_projection_squared":projection2.to_string(),"projection_factor":"3/250000",
           "frequency_lower":beta.to_string(),"quadratic_upper":quadratic.to_string(),
           "cubic_radius":normalized_eps.to_string(),"quadratic_test":lower_ok,
           "lower_radii":v,"parameter_unchanged":exact_diagram});
    }
    let mut residual = a.clone();
    for (v, t) in residual.iter_mut().zip(&b) {
        *v = v.clone() - t.clone() - t.clone();
    }
    residual[2].re += R::from((15, 8));
    // The sum of the eight projection weights in absolute value is
    // (|cos|+|sin|)^2 <= 2. Bound perturbations after Fourier cancellation.
    let eb = normalized_eps * 2u32;
    let ea = R::from(&eb / &delta);
    let mean_a = a[2].re.clone() - &ea;
    let mean_b = b[2].re.clone() + &eb;
    let low_b = b[2].re.clone() - width(&b) - &eb;
    let high_b = mean_b.clone() + width(&b);
    let max_a = a[2].re.clone().abs() + width(&a) + &ea;
    let defect: R = residual.iter().map(norm).sum::<R>() + &ea + eb.clone() * 2u32;
    // Parseval for the nominal field and distance to constants in L2.
    let variance: R = b
        .iter()
        .enumerate()
        .filter(|(i, _)| *i != 2)
        .map(|(_, z)| z.re.clone().pow(2u32) + z.im.clone().pow(2u32))
        .sum();
    let required = (R::from((7, 20)) + &eb).pow(2u32);
    let ok = lower_ok
        && low_b >= R::from((49, 100))
        && high_b <= R::from((151, 100))
        && max_a <= R::from((113, 100))
        && defect <= R::from((3, 1000))
        && mean_a >= R::from((124, 1000))
        && mean_b <= R::from((1001, 1000))
        && variance >= required;
    let mut out = json!({"proved":ok,"delta":delta.to_string(),"coefficient_radius":d["coefficient_radius"],
 "b_range":[low_b.to_string(),high_b.to_string()],"a_abs_upper":max_a.to_string(),
 "defect_upper":defect.to_string(),"a_mean_lower":mean_a.to_string(),"b_mean_upper":mean_b.to_string(),
 "b_nominal_variance":variance.to_string(),"variance_required":required.to_string()});
    if full {
        out["normalization"] = normalization;
    }
    if ok && !exact_diagram {
        out["global_upper"] = json!(2);
        if lambda_ok {
            out["global_maximum"] = json!(2);
            out["two_simple_at"] = json!((-delta.clone() / 2000u32).to_string());
        }
    }
    if ok && exact_diagram {
        let witness = -delta.clone() / 1000u32;
        out["global_maximum"] = json!(2);
        out["two_simple_at"] = json!(witness.to_string());
        out["unique_fold_open"] = json!([(-delta * 2u32).to_string(), witness.to_string()]);
    }
    Ok(out)
}
