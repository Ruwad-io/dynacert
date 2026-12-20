//! Nondegenerate fold and uniform cycle count on a certified annulus (G-PL-1).
//!
//! See cycle::check_geometry for X(S) = S A H(S,lambda), S A > 0 and angular transversality.
//! `vars` has three entries (two state variables and one parameter). The additional data
//! `root` and `lambda0` give an interior rational double root of H. All assertions concern
//! cycles contained in the given annulus, for parameters in the given closed interval.
//!
//! At contact the displacement D of the return on a ray, in coordinate s=S, has
//! D_lambda = C H_lambda and D_ss = C H_ss, C = integral S A dt over the cycle > 0.
//! Thus their ratio is rational. The count on the entire parameter interval follows
//! from signed convexity, parameter monotonicity and two boundary tests on H.
use super::{cycle, names_json, poly_json, q_str, rational_box, verdict_json, SPoly};
use crate::input::q;
use rug::Rational;
use serde_json::{json, Value};

/// Reuses the cycle sign judge on one box, without any subdivision.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let names = names_json(d, "vars")?;
    if names.len() != 3 || names.iter().enumerate().any(|(i, n)| n.is_empty() || n == "s" || names[..i].contains(n)) {
        return Err(
            "cycle_fold: expected two state variables and one parameter, all distinct from each other and s".into()
        );
    }
    let domain = rational_box(&d["box"], 3)?;
    let (u, v) = &domain[2];
    let (a, b) = &rational_box(&json!([d["levels"]]), 1)?[0];
    let s0 = q(&d["root"])?;
    let lambda0 = q(&d["lambda0"])?;
    if !(a < &s0 && &s0 < b && u < &lambda0 && &lambda0 < v) {
        return Err("cycle_fold: root and lambda0 must be interior to the level and parameter intervals".into());
    }
    match d.get("scope").map(Value::as_str) {
        Some(Some("local")) => return local(d, &names, &lambda0, a),
        None | Some(Some("uniform")) => {}
        _ => return Err("cycle_fold: scope must be local or uniform".into()),
    }
    let h = poly_json(&d["H"], &["s".to_string(), names[2].clone()])?;
    let point = [s0, lambda0];
    let hs = h.deriv(0);
    let curvature = hs.deriv(0);
    let slope = h.deriv(1);
    let h0 = h.eval(&point);
    let hs0 = hs.eval(&point);
    let curvature0 = curvature.eval(&point);
    let slope0 = slope.eval(&point);
    let mut parts = json!({
        "root": q_str(&point[0]), "lambda0": q_str(&point[1]),
        "H": q_str(&h0), "H_s": q_str(&hs0),
        "H_ss": q_str(&curvature0), "H_lambda": q_str(&slope0)
    });
    let claim = "nondegenerate fold and uniform count of limit cycles contained in the prescribed annulus";
    if h0 != 0 || hs0 != 0 || slope0 == 0 || curvature0 == 0 {
        return Ok(verdict_json(false, claim, parts));
    }

    // Orient F = sigma H to be convex and F_lambda to decrease toward the two-cycle side.
    let sigma = if curvature0 > 0 { 1 } else { -1 };
    let tau = if (slope0 > 0) == (curvature0 > 0) { -1 } else { 1 };
    let corner = if tau > 0 { v } else { u };
    let left = h.eval(&[a.clone(), corner.clone()]) * sigma;
    let right = h.eval(&[b.clone(), corner.clone()]) * sigma;
    parts["boundary"] = json!({"sigma": sigma, "tau": tau, "lambda": q_str(corner),
                               "left": q_str(&left), "right": q_str(&right)});
    if left <= 0 || right <= 0 {
        return Ok(verdict_json(false, claim, parts));
    }
    let rect = vec![(a.clone(), b.clone()), (u.clone(), v.clone())];
    let (convex, curvature_report) = cycle::positive_on_box(&curvature.scale(&Rational::from(sigma)), &rect)?;
    let (transverse, slope_report) = cycle::positive_on_box(&slope.scale(&Rational::from(-sigma * tau)), &rect)?;
    parts["sigma_H_ss"] = curvature_report;
    parts["minus_sigma_tau_H_lambda"] = slope_report;
    if !convex || !transverse {
        return Ok(verdict_json(false, claim, parts));
    }
    let (ok, geometry) = cycle::check_geometry(d)?;
    parts["geometry"] = geometry;
    if !ok {
        return Ok(verdict_json(false, claim, parts));
    }

    let ratio = Rational::from(&slope0 / &curvature0);
    let split = ratio.clone() * (-2 * tau);
    let det = -Rational::from(&slope0 * &curvature0);
    let mut verdict = verdict_json(true, claim, parts);
    verdict["fold"] = json!({
        "levels": [q_str(a),q_str(b)], "parameters": [q_str(u),q_str(v)],
        "root": q_str(&point[0]), "lambda0": q_str(&point[1]),
        "displacement_lambda_over_ss": q_str(&ratio),
        "determinant_over_C_squared": q_str(&det),
        "split_coefficient_squared": q_str(&split),
        "count_below": if tau == 1 { 0 } else { 2 },
        "count_at": 1, "multiplicity_at": 2,
        "count_above": if tau == 1 { 2 } else { 0 },
        "inner_cycle": if sigma == 1 { "attracting" } else { "repelling" },
        "outer_cycle": if sigma == 1 { "repelling" } else { "attracting" }
    });
    Ok(verdict)
}

/// G-PL-2. Only the field at contact must factor. The parameter derivative
/// of the true displacement is the integral of grad(S) dot X_lambda dt.
fn local(d: &Value, names: &[String], lambda: &Rational, lower: &Rational) -> Result<Value, String> {
    let p = poly_json(&d["P"], names)?;
    let q = poly_json(&d["Q"], names)?;
    let specialize = |f: &SPoly| f.subst(2, lambda).remap(2, &[0, 1, 0]);
    // Send monomials, avoiding a polynomial -> text -> polynomial round-trip.
    let terms = |f: &SPoly| specialize(f).t.into_iter().map(|(e, c)| json!([e, q_str(&c)])).collect::<Vec<_>>();
    let fixed = json!({
        "vars": &names[..2], "P":terms(&p), "Q":terms(&q),
        "box":[d["box"][0],d["box"][1]], "levels":d["levels"],
        "s":d["s"], "H":d["H"], "factor":d["factor"], "root":d["root"]
    });
    let contact = cycle::call_json(&fixed)?;
    let claim = "local nondegenerate fold in a neighborhood of the double cycle; no uniform parameter radius asserted";
    if contact["outcome"] != "proved" {
        return Ok(verdict_json(false, claim, json!({"contact":contact})));
    }
    let s = poly_json(&fixed["s"], &names[..2])?;
    let l = s.deriv(0).mul(&specialize(&p.deriv(2))).add(&s.deriv(1).mul(&specialize(&q.deriv(2))));
    let domain = rational_box(&fixed["box"], 2)?;
    // The upper corner satisfies S >= b by the geometry check.
    let positive = l.eval(&[domain[0].1.clone(), domain[1].1.clone()]) > 0;
    let g = s.sub(&SPoly::constant(2, lower.clone()));
    let oriented = if positive { l } else { l.neg() };
    let (ok, sign) = cycle::constrained_sign(&oriented, &g, &domain)?;
    let inner_attracts = contact["parts"]["attracting_side"] == "inner";
    let mut result = verdict_json(
        ok,
        claim,
        json!({"contact":contact,"transversality":sign,
        "orientation": if positive {1} else {-1}}),
    );
    if ok {
        result["local_fold"] = json!({
            "root": d["root"], "lambda0":q_str(lambda),
            "two_cycle_side": if inner_attracts == positive {"below"} else {"above"},
            "inner_cycle": if inner_attracts {"attracting"} else {"repelling"},
            "outer_cycle": if inner_attracts {"repelling"} else {"attracting"}
        });
    }
    Ok(result)
}
