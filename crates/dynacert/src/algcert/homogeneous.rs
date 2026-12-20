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
    if d.as_object()
        .ok_or("object expected")?
        .keys()
        .any(|k| !matches!(k.as_str(), "P" | "Q" | "delta" | "coefficient_radius"))
    {
        return Err("only a homogeneous cubic term, delta and coefficient_radius are accepted".into());
    }
    let delta = q(&d["delta"])?;
    let eps = q(&d["coefficient_radius"])?;
    if delta <= 0 || delta > R::from((1, 1000)) || eps < 0 {
        return Err("expected 0 < delta <= 1/1000, nonnegative radius".into());
    }
    let mut a = vec![QI::zero(); 5];
    let mut b = a.clone();
    for (axis, name) in ["P", "Q"].iter().enumerate() {
        let row =
            d[*name].as_array().filter(|r| r.len() == 4).ok_or("cubic coefficients in descending x degree required")?;
        for (i, c) in row.iter().rev().enumerate() {
            let v = q(c)?;
            add(&mut a, i + 1 - axis, &R::from(&v / &delta));
            add(&mut b, i + axis, &if axis == 0 { -v } else { v });
        }
    }
    let mut residual = a.clone();
    for (v, t) in residual.iter_mut().zip(&b) {
        *v = v.clone() - t.clone() - t.clone();
    }
    residual[2].re += R::from((15, 8));
    // The sum of the eight projection weights in absolute value is
    // (|cos|+|sin|)^2 <= 2. Bound perturbations after Fourier cancellation.
    let eb = eps * 2u32;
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
    let ok = low_b >= R::from((49, 100))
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
    if ok {
        let witness = -delta.clone() / 1000u32;
        out["global_maximum"] = json!(2);
        out["two_simple_at"] = json!(witness.to_string());
        out["unique_fold_open"] = json!([(-delta * 2u32).to_string(), witness.to_string()]);
    }
    Ok(out)
}
