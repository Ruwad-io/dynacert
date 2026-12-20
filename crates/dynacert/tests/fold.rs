//! G-PL-1. Compare exact contact and uniform assertions, including the direction of unfolding.
use serde_json::{json, Value};

fn ellipse() -> Value {
    serde_json::from_str(include_str!("data/fold_ellipse.json")).unwrap()
}

fn run(d: &Value) -> Value {
    dynacert::api::call("cycle_fold", d).unwrap()
}

#[test]
fn nonlinear_ellipse_has_exact_uniform_counts_and_return_ratio() {
    let v = run(&ellipse());
    assert_eq!(v["outcome"], "proved", "{v}");
    let f = &v["fold"];
    assert_eq!(f["count_below"], 0);
    assert_eq!(f["count_at"], 1);
    assert_eq!(f["multiplicity_at"], 2);
    assert_eq!(f["count_above"], 2);
    assert_eq!(f["inner_cycle"], "attracting");
    assert_eq!(f["outer_cycle"], "repelling");
    assert_eq!(f["displacement_lambda_over_ss"], "-5/16");
    assert_eq!(f["determinant_over_C_squared"], "5");
    assert_eq!(f["split_coefficient_squared"], "5/8");
    assert_eq!(v["parts"]["boundary"]["left"], "15/64");
    assert_eq!(v["parts"]["boundary"]["right"], "29/64");
}

#[test]
fn reversed_signs_and_shifted_parameter() {
    // At lambda=1/10 the circular cycle has negative curvature; two cycles occur below.
    let mut d = ellipse();
    d["P"] = json!("-y-x*((x^2+y^2-1)^2+(l-1/10))");
    d["Q"] = json!("x-y*((x^2+y^2-1)^2+(l-1/10))");
    d["s"] = json!("x^2+y^2");
    d["factor"] = json!(2);
    d["H"] = json!("-(s-1)^2-(l-1/10)");
    d["lambda0"] = json!("1/10");
    let v = run(&d);
    assert_eq!(v["outcome"], "proved", "{v}");
    let f = &v["fold"];
    assert_eq!(f["count_below"], 2);
    assert_eq!(f["count_above"], 0);
    assert_eq!(f["inner_cycle"], "repelling");
    assert_eq!(f["outer_cycle"], "attracting");
    assert_eq!(f["displacement_lambda_over_ss"], "1/2");
    assert_eq!(f["determinant_over_C_squared"], "-2");
    assert_eq!(f["split_coefficient_squared"], "1");
}

#[test]
fn bad_contact_bad_covariance_and_missing_uniform_signs_never_prove() {
    for h in [
        "(s-1)^2-l+1/1000000",       // no root
        "(s-1)-l",                   // simple root
        "(s-1)^3-l",                 // higher contact
        "(s-1)^2-l^2",               // no unfolding
        "(s-1)^2-l*(1-3*(s-1))",     // parameter derivative changes sign
        "(s-1)^2*(1-2*(s-1)^2)-l/2", // curvature changes sign
    ] {
        let mut d = ellipse();
        d["H"] = json!(h);
        // Keep the transport identity valid so only the contact/sign tests can reject.
        let lifted = h.replace('s', "(x^2+2*y^2)");
        d["P"] = json!(format!("-2*y*(3+x)+x*(2+y)*({lifted})"));
        d["Q"] = json!(format!("x*(3+x)+y*(2+y)*({lifted})"));
        let v = run(&d);
        assert_eq!(v["outcome"], "not_concluded", "{v}");
        assert!(v.get("fold").is_none());
    }
}

#[test]
fn a_local_fold_does_not_imply_the_count_on_a_larger_box() {
    let mut d = ellipse();
    d["box"][2] = json!([-1, 1]);
    let v = run(&d);
    assert_eq!(v["outcome"], "not_concluded", "{v}");
    assert!(v.get("fold").is_none());
}

#[test]
fn invalid_transport_is_rejected_even_when_scalar_part_passes() {
    let mut d = ellipse();
    d["factor"] = json!("2*(2+y)+1/1000000");
    let v = run(&d);
    assert_eq!(v["outcome"], "not_concluded", "{v}");
    assert!(v.get("fold").is_none());
}

#[test]
fn boundary_contact_and_missing_parameter_are_refused() {
    for (key, value) in [
        ("root", json!("1/2")),
        ("lambda0", json!("1/8")),
        ("vars", json!(["x", "y"])),
        ("vars", json!(["x", "y", "s"])),
    ] {
        let mut d = ellipse();
        d[key] = value;
        assert!(dynacert::api::call("cycle_fold", &d).is_err());
    }
}

#[test]
fn nonseparable_perturbation_proves_only_a_local_fold() {
    let mut d: Value = serde_json::from_str(include_str!("data/fold_local.json")).unwrap();
    let v = run(&d);
    assert_eq!(v["outcome"], "proved", "{v}");
    assert_eq!(v["local_fold"]["two_cycle_side"], "below");
    assert!(v.get("fold").is_none());
    // Shift the parameter and reverse the unfolding. Keep the same contact field.
    for key in ["P", "Q"] {
        d[key] = json!(d[key].as_str().unwrap().replace("+l*", "+(1/16-l)*"));
    }
    d["lambda0"] = json!("1/16");
    let v = run(&d);
    assert_eq!(v["outcome"], "proved", "{v}");
    assert_eq!(v["local_fold"]["two_cycle_side"], "above");
    // Quadratic parameter dependence gives no first-order unfolding.
    for key in ["P", "Q"] {
        d[key] = json!(d[key].as_str().unwrap().replace("(1/16-l)", "(1/16-l)^2"));
    }
    assert_eq!(run(&d)["outcome"], "not_concluded");
    d["scope"] = json!("unknown");
    assert!(dynacert::api::call("cycle_fold", &d).is_err());
}
