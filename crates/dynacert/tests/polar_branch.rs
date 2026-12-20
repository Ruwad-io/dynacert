//! Independent checks using r' = r (lambda - a r^2), theta' = 1.
use dynacert::api::call;
use serde_json::{json, Value};
use std::f64::consts::TAU;

fn field(minus_a: &str) -> Value {
    json!({
        "m":1, "box":[["-1/500","1/500"]],
        "P":[[[0,1],[-1,0]],[[1,0],[0,1]],[[3,0],[minus_a,0]],[[1,2],[minus_a,0]]],
        "Q":[[[1,0],[1,0]],[[0,1],[0,1]],[[2,1],[minus_a,0]],[[0,3],[minus_a,0]]],
        "ray":["1/20","1/5"]
    })
}

fn branch(minus_a: &str) -> Value {
    let mut input = field(minus_a);
    input["alpha"] = json!("1/4");
    input["lambda0"] = json!("0");
    input["segments"] = json!([["1/10", "101/1000"]]);
    input
}

fn contains(segment: &Value, key: &str, expected: f64) {
    let interval = &segment[key];
    let lo = interval[0].as_f64().unwrap();
    let hi = interval[1].as_f64().unwrap();
    assert!(lo <= expected && expected <= hi, "{key}: {expected} outside {interval}");
}

#[test]
fn encloses_radial_return_jets_and_both_stabilities() {
    for (minus_a, a, stability) in [("-1/10", 0.1, "attracting"), ("1/10", -0.1, "repelling")] {
        let out = call("return_branch", &branch(minus_a)).unwrap();
        assert_eq!(out["proved"], true, "{out}");
        assert_eq!(out["connected"], true);
        assert_eq!(out["stability"], stability);
        let s = &out["segments"][0];
        assert_eq!(s["proved"], true);
        for x in [0.1, 0.1005, 0.101] {
            let lambda = a * x * x;
            let z = 2.0 * TAU * lambda;
            contains(s, "lambda", lambda);
            contains(s, "slope", 2.0 * a * x);
            contains(s, "at_root", (-z).exp_m1());

            // At lambda = 0 the return is x / sqrt(1 + z).
            let b = 1.0 + z;
            contains(s, "reference", x * (b.powf(-0.5) - 1.0));
            contains(s, "dx_reference", b.powf(-1.5) - 1.0);
            contains(s, "dl", TAU * x * (1.0 + z / 2.0) / b.powf(1.5));
            contains(s, "dxl", TAU * (1.0 - z / 2.0) / b.powf(2.5));
        }
    }
}

#[test]
fn pure_dilation_passes_covering_but_cannot_prove_strict_slope() {
    let out = call("return_branch", &branch("0")).unwrap();
    let s = &out["segments"][0];
    assert!(s["dl"][0].as_f64().unwrap() > 0.25);
    assert!(s["left"][1].as_f64().unwrap() < 0.0);
    assert!(s["right"][0].as_f64().unwrap() > 0.0);
    assert!(s["endpoint"][0].as_f64().unwrap() > 0.05);
    assert!(s["endpoint"][1].as_f64().unwrap() < 0.2);
    for key in ["reference", "dx_reference", "lambda", "at_root"] {
        contains(s, key, 0.0);
    }
    assert_eq!(s["proved"], false);
    assert_eq!(out["proved"], false);
    assert_eq!(out["stability"], "unresolved");
    let mut flat = branch("0");
    flat["criterion"] = json!("graph");
    let graph = call("return_branch", &flat).unwrap();
    assert_eq!(graph["proved"], true);
    assert_eq!(graph["criterion"], "graph");
    assert!(graph.get("stability").is_none());
    contains(&graph["segments"][0], "lambda", 0.0);
}

#[test]
fn branch_requires_strict_margins_and_nonnegative_width() {
    for (key, value, reason) in [
        ("alpha", json!("0"), "positive parameter margin"),
        ("lambda0", json!("-1/500"), "interior reference"),
        ("lambda0", json!("1/500"), "interior reference"),
        ("coefficient_radius", json!("-1/1000000000"), "negative coefficient radius"),
    ] {
        let mut input = branch("-1/10");
        input[key] = value;
        let err = call("return_branch", &input).unwrap_err();
        assert!(err.contains(reason), "{key}: {err}");
    }
}

#[test]
fn perturbed_radial_branch_encloses_moved_parameter() {
    let mut d = branch("-1/10");
    d["coefficient_radius"] = json!("1/1000000000");
    let r = call("return_branch", &d).unwrap();
    assert_eq!(r["proved"], true);
    let s = &r["segments"][0];
    assert_eq!(s["compensated"], false);
    assert_eq!(s["focal_intersection"], false);
    for x in [0.1, 0.101] {
        for t in [-1e-9, 1e-9] {
            // Moving both diagonal linear coefficients translates lambda.
            contains(s, "lambda", 0.1 * x * x - t);
        }
    }
}

#[test]
fn local_success_does_not_bridge_a_gap() {
    let mut input = branch("-1/10");
    input["segments"] = json!([["1/10", "1004/10000"], ["1006/10000", "101/1000"]]);
    let out = call("return_branch", &input).unwrap();
    for i in 0..2 {
        assert_eq!(out["segments"][i]["proved"], true, "{out}");
    }
    assert_eq!(out["connected"], false);
    assert_eq!(out["proved"], false);
    assert_eq!(out["stability"], "unresolved");
}

fn barrier() -> Value {
    let mut input = field("-1/10");
    input["seed"] = json!("1/10");
    input["radius"] = json!("1");
    // Strictly contain the full seed band [1/15, 1/5].
    input["ray"] = json!(["1/20", "1/4"]);
    input["coefficient_radius"] = json!("1/1000000000");
    input["half_turn"] = json!(["1/50", "11/500"]);
    input
}

#[test]
fn inward_boundary_and_half_turn_are_robust() {
    let mut input = barrier();
    let out = call("polar_barrier", &input).unwrap();
    assert_eq!(out["proved"], true, "{out}");
    assert_eq!(out["boundary_alternatives"][0], out["arcs"]);
    assert!(out["double_root_gap"].as_f64().unwrap() > 0.0);
    contains(&out, "seed_radius_band", 1.0 / 15.0);
    contains(&out, "seed_radius_band", 0.2);
    let half = &out["half_turn"];
    assert_eq!(half["proved"], true);
    assert!(half["variation_upper"].as_f64().unwrap() < half["gap_lower"].as_f64().unwrap());

    // A thinner ring leaves too little room for the same half-turn.
    input["half_turn"] = json!(["1/50", "20001/1000000"]);
    let thin = call("polar_barrier", &input).unwrap();
    assert_eq!(thin["half_turn"]["proved"], false, "{thin}");
    assert_eq!(thin["proved"], false);
}

#[test]
fn cannot_exclude_a_boundary_circle_or_use_a_noninterior_seed_band() {
    let mut input = barrier();
    input["P"] = json!([[[0, 1], [-1, 0]]]);
    input["Q"] = json!([[[1, 0], [1, 0]]]);
    input["coefficient_radius"] = json!("0");
    let out = call("polar_barrier", &input).unwrap();
    assert_eq!(out["proved"], false);
    assert_eq!(out["reason"], "possible boundary maximum");

    let mut input = barrier();
    input["ray"] = json!(["1/20", "1/5"]);
    let out = call("polar_barrier", &input).unwrap();
    assert_eq!(out["half_turn"]["proved"], true);
    assert_eq!(out["proved"], false);
}

#[test]
fn barrier_rejects_invalid_geometry_and_negative_radius() {
    for (key, value, reason) in [
        ("seed", json!("1/20"), "ray start < seed"),
        ("radius", json!("1/4"), "ray end < radius"),
        ("coefficient_radius", json!("-1/10000"), "negative perturbation radius"),
        ("half_turn", json!(["0", "1/50"]), "positive disk radius"),
    ] {
        let mut input = barrier();
        input[key] = value;
        let err = call("polar_barrier", &input).unwrap_err();
        assert!(err.contains(reason), "{key}: {err}");
    }
}
