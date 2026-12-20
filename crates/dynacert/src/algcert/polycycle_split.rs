//! Polycycles of the invariant square under arbitrary cubic perturbations.
//! The local result concerns perturbations of the unperturbed base field.
//! The separate global test uses the full prescribed 20-coefficient box.
//! See h3-ruptures-g for the inequalities and quantifiers.
use super::rational_box;
use crate::api::q;
use rug::{ops::Pow, Rational as R};
use serde_json::{json, Value};

type Ends = (R, R);

fn diff(a: &Ends, b: &Ends) -> Ends {
    (a.0.clone() - &b.1, a.1.clone() - &b.0)
}
fn sum(a: &Ends, b: &Ends) -> Ends {
    (a.0.clone() + &b.0, a.1.clone() + &b.1)
}
fn abs_max(a: Ends) -> R {
    a.0.abs().max(a.1.abs())
}
fn orient(a: Ends, forward: bool) -> Ends {
    if forward {
        a
    } else {
        (-a.1, -a.0)
    }
}

pub(crate) fn call(d: &Value) -> Result<Value, String> {
    if d.as_object()
        .ok_or("object expected")?
        .keys()
        .any(|k| !matches!(k.as_str(), "box" | "width" | "coefficient_radius" | "inward"))
    {
        return Err("polycycle_split: unexpected key".into());
    }
    let width = q(&d["width"])?;
    let eps = q(&d["coefficient_radius"])?;
    let lambda = rational_box(&json!([d["inward"]]), 1)?.remove(0);
    if width <= 0 || width > R::from((1, 8)) || eps < 0 {
        return Err("expected 0 < width <= 1/8, nonnegative coefficient_radius".into());
    }
    let [a, b, d0, u, v, w]: [Ends; 6] = rational_box(&d["box"], 6)?.try_into().unwrap();
    let horizontal = sum(&a, &d0);
    let vertical = sum(&u, &v);
    let c = diff(&horizontal, &b);
    let z = diff(&vertical, &w);
    let speeds = [&a, &b, &c, &d0, &u, &v, &w, &z];
    let m = speeds.iter().map(|p| &p.0).min().unwrap().clone() / 2u32;
    let big = speeds.iter().map(|p| &p.1).max().unwrap().clone();
    if m <= 0 {
        return Ok(json!({"proved":false,"reason":"corner orientation"}));
    }
    let traces = [diff(&a, &u), diff(&v, &b), diff(&c, &z), diff(&w, &d0)];
    let forward = traces.iter().all(|t| t.1 < 0);
    let backward = traces.iter().all(|t| t.0 > 0);
    let mut out = json!({"proved":false,"width":width.to_string(),
        "traces":traces.iter().map(|t| [t.0.to_string(),t.1.to_string()]).collect::<Vec<_>>(),
        "base_proved":forward || backward});
    if !(forward || backward) {
        out["reason"] = json!("no common strict trace sign");
        return Ok(out);
    }
    out["base_cyclicity"] = json!(1);
    out["base_stability"] = json!(if forward { "attracting" } else { "repelling" });
    let mu = orient(lambda, forward);
    let bx = orient(diff(&b, &a), forward);
    let by = orient(diff(&u, &w), forward);
    let low = bx.0.clone().min(by.0.clone());
    let high = bx.1.clone().max(by.1.clone());
    let gap = abs_max(diff(&horizontal, &vertical));
    let offset = (abs_max(diff(&b, &d0)) + abs_max(diff(&v, &w))) / 2u32;
    // At R <= 1/4 require positive divergence. For R >= 7/16 absorb
    // linear and constant errors into the quadratic coefficient.
    let linear = offset.clone() * 2u32 + eps.clone() * 18u32;
    let inner = (bx.0 + by.0) / 4u32
        - mu.1.clone() * 4u32
        - eps.clone() * 8u32
        - linear.clone() / 4u32
        - (high.clone() * 3u32 + &gap + eps.clone() * 12u32) / 16u32;
    let outer0 = ((bx.1 + by.1) / 4u32 - mu.0.clone() * 4u32 + eps.clone() * 8u32).max(R::new());
    let outer = low.clone() * 3u32 - &gap - eps.clone() * 12u32 - linear * 16u32 / 7u32 - outer0 * 256u32 / 49u32;
    // H=x(1-x)y(1-y). On H >= h, R >= 1/8, bound -H'/R^2.
    let h = (width.clone() * (R::from(1) - &width)).pow(2u32);
    let slope = low.clone() - gap.clone() / 2u32 - offset.clone() * 8u32;
    let barrier = h.clone() * 2u32 * &slope - mu.1.clone().max(R::new()) - eps.clone() * 80u32;
    out["heart_level"] = json!(h.to_string());
    out["inner_margin"] = json!(inner.to_string());
    out["outer_margin"] = json!(outer.to_string());
    out["barrier_margin"] = json!(barrier.to_string());
    if inner <= 0 || outer <= 0 || barrier <= 0 {
        out["reason"] = json!("global margins insufficient");
        return Ok(out);
    }
    out["proved"] = json!(true);
    out["global_upper"] = json!(1);
    out["if_present"] = json!(if forward { "attracting" } else { "repelling" });
    // The full 20-coefficient uncertainty is in the original x,y basis.
    let k = m.clone() / &big / 2u32;
    let inward = mu.0.clone() * (R::from(1) - width.clone() * 2u32) - eps.clone() * 10u32;
    let tangent = k.clone() * (R::from(1) - &k) * &m - &mu.1 - eps.clone() * 10u32;
    out["strip_limit"] = json!(k.to_string());
    out["inward_margin"] = json!(inward.to_string());
    out["tangent_margin"] = json!(tangent.to_string());
    if width <= k && inward > 0 && tangent > 0 {
        out["global_count"] = json!(1);
        out["inside_square_collar"] = json!(true);
        return Ok(out);
    }
    // For outward forcing use a radial bound to exclude excursions
    // outside the disk R<2, where signs on all four lines are controlled.
    let leading = low - horizontal.1 * 5u32 / 14u32;
    let radial = leading.clone() / 2u32
        - gap / 2u32
        - offset / 2u32
        - high / 16u32
        - (-mu.0).max(R::new()) / 2u32
        - eps.clone() * 40u32;
    out["radial_margin"] = json!(radial.to_string());
    if (eps == 0 && mu.1 <= 0) || (leading > 0 && radial > 0 && -mu.1 > eps * 160u32) {
        out["global_count"] = json!(0);
    }
    Ok(out)
}
/// Homogeneous error cone: |E_i| <= b |lambda| up to amplitude L.
/// Test the full enclosing box once. Scale the collar as sqrt(|lambda|/L)
/// and retain exact endpoint margins even as |lambda| tends to zero.
pub(crate) fn cone(d: &Value) -> Result<Value, String> {
    if d.as_object()
        .ok_or("object expected")?
        .keys()
        .any(|k| !matches!(k.as_str(), "box" | "width" | "amplitude" | "relative_radius"))
    {
        return Err("unexpected field for polycycle_cone".into());
    }
    let amp = q(&d["amplitude"])?;
    let rate = q(&d["relative_radius"])?;
    let width = q(&d["width"])?;
    if amp <= 0 || rate < 0 {
        return Err("positive amplitude and nonnegative relative radius required".into());
    }
    let eps = amp.clone() * &rate;
    let mut trial = json!({"box":d["box"],"width":width.to_string(),
        "inward":[(-amp.clone()).to_string(),amp.to_string()],"coefficient_radius":eps.to_string()});
    let global = call(&trial)?;
    let mut out = json!({"proved":false,"enclosure":global,"peak_radius":eps.to_string()});
    if global["proved"] != true {
        return Ok(out);
    }
    let forward = global["if_present"] == "attracting";
    let at = |s: i32, t: &mut Value| -> Result<Value, String> {
        let r = (amp.clone() * s).to_string();
        t["inward"] = json!([r, r]);
        if s == 0 {
            t["coefficient_radius"] = json!(0);
        }
        call(t)
    };
    let side = if forward { 1 } else { -1 };
    let plus = at(side, &mut trial)?;
    let minus = at(-side, &mut trial)?;
    let zero = at(0, &mut trial)?;
    out["positive_endpoint_in_oriented_time"] = plus.clone();
    out["negative_endpoint_in_oriented_time"] = minus.clone();
    if plus["global_count"] != 1 || minus["global_count"] != 0 || zero["global_count"] != 0 {
        out["reason"] = json!("endpoint margins insufficient");
        return Ok(out);
    }
    out["proved"] = json!(true);
    out["one_simple_when_lambda_sign"] = json!(side);
    out["global_count_otherwise"] = json!(0);
    out["stability"] = global["if_present"].clone();
    out["hausdorff_squared_over_abs_lambda_upper"] = json!((width.pow(2u32) * 2u32 / amp).to_string());
    Ok(out)
}
