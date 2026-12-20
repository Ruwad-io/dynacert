//! Analytic oracles for the signed polar displacement and the half-turn.
use dynacert::api::call;
use serde_json::{json, Value};
use std::f64::consts::PI;

fn radial(segments: Value) -> Value {
    // r' = r^3/10, theta' = 1. The auxiliary parameter has no effect.
    json!({
        "m":1, "box":[["-1/1000000","1/1000000"]], "coefficient_radius":0,
        "P":[[[0,1],[-1,0]],[[3,0],["1/10",0]],[[1,2],["1/10",0]]],
        "Q":[[[1,0],[1,0]],[[2,1],["1/10",0]],[[0,3],["1/10",0]]],
        "segments":segments
    })
}

fn contains(interval: &Value, expected: f64) {
    let lo = interval[0].as_f64().unwrap();
    let hi = interval[1].as_f64().unwrap();
    // Allow rounding in the analytic oracle only. Zero must be enclosed exactly.
    let tol = 32.0 * f64::EPSILON * expected.abs();
    assert!(lo <= expected + tol && expected - tol <= hi, "{expected} outside {interval}");
}

fn check_radial(segment: &Value, x: f64) {
    let z = 4.0 * PI / 10.0;
    let u = z * x * x;
    contains(&segment["half_turn"], x / (1.0 - u / 2.0).sqrt());

    // P(x)=x/sqrt(1-z*x^2). Generate [X^j]P(x+X) using
    // (1-z*x^2) P'' = 3*z*x P'. Subtract the identity only at orders 0,1.
    let jet = segment["jet"].as_array().unwrap();
    assert!(jet.len() >= 14);
    let log = (-u).ln_1p();
    contains(&jet[0], x * (-0.5 * log).exp_m1());
    contains(&jet[1], (-1.5 * log).exp_m1());
    let mut p = x / (1.0 - u).sqrt();
    let mut q = (1.0 - u).powf(-1.5);
    for (j, interval) in jet[2..].iter().enumerate() {
        let j = j as f64;
        let next = z * (x * (2.0 * j + 3.0) * (j + 1.0) * q + j * (j + 2.0) * p) / ((j + 2.0) * (j + 1.0) * (1.0 - u));
        contains(interval, next);
        (p, q) = (q, next);
    }
}

#[test]
fn adjacent_signed_segments_enclose_normalized_jets_and_pair_cycles() {
    let input = radial(json!([["-9/10000", "1/10000"], ["1/10000", "1/2000"]]));
    let out = call("return_wall", &input).unwrap();
    assert_eq!(out["connected"], true);
    assert_eq!(out["proved"], true, "{out}");
    assert_eq!(out["order"], 13);
    assert_eq!(out["sign"], 1);
    assert!(out["paired_margin"].as_f64().unwrap() > 0.0);
    assert_eq!(out["cycle_bound"], 6);
    let left = &out["segments"][0];
    let right = &out["segments"][1];
    for x in [-0.0009, -0.0004, 0.0, 0.0001] {
        check_radial(left, x);
    }
    for x in [0.0001, 0.0003, 0.0005] {
        check_radial(right, x);
    }
    contains(&left["jet"][13], 924.0 * (PI / 10.0).powi(6));
    assert!(right["half_turn"][1].as_f64().unwrap() < 0.0009);
    for segment in [left, right] {
        assert!(segment["jet"][13][0].as_f64().unwrap() > 0.0);
    }
}

#[test]
fn strict_wall_alone_does_not_pair_the_half_turn() {
    let mut input = radial(json!([["-1/4000", "3/4000"]]));
    input["order"] = json!(3);
    let out = call("return_wall", &input).unwrap();
    assert_eq!(out["proved"], true, "{out}");
    assert!(out["paired_margin"].as_f64().unwrap() < 0.0);
    assert_eq!(out["cycle_bound"], Value::Null);
}

#[test]
fn two_strict_slopes_do_not_cover_the_gap_at_zero() {
    let mut input = radial(json!([["-11/1000", "-1/100"], ["1/100", "11/1000"]]));
    input["order"] = json!(1);
    let out = call("return_wall", &input).unwrap();
    for (i, x) in [-0.0105, 0.0105].into_iter().enumerate() {
        let local = &out["segments"][i];
        assert_eq!(local["proved"], true, "{out}");
        assert!(local["jet"][1][0].as_f64().unwrap() > 0.0);
        check_radial(local, x);
    }
    assert_eq!(out["connected"], false);
    assert_eq!(out["proved"], false);
    assert_eq!(out["cycle_bound"], Value::Null);
}

#[test]
fn angular_cancellation_gives_identity_but_nontrivial_half_turn() {
    // r' = r^2 sin(theta), so 1/r(theta) = 1/x + cos(theta) - 1.
    let mut input = radial(json!([["199/1000", "1/5"]]));
    input["P"] = json!([[[0, 1], [-1, 0]], [[1, 1], [1, 0]]]);
    input["Q"] = json!([[[1, 0], [1, 0]], [[0, 2], [1, 0]]]);
    let out = call("return_wall", &input).unwrap();
    let segment = &out["segments"][0];
    for x in [0.199, 0.1995, 0.2] {
        contains(&segment["half_turn"], x / (1.0 - 2.0 * x));
    }
    let jet = segment["jet"].as_array().unwrap();
    assert!(jet.len() >= 14);
    for interval in jet {
        contains(interval, 0.0);
    }
    assert_eq!(segment["proved"], false);
    assert_eq!(out["proved"], false);
    assert_eq!(out["cycle_bound"], Value::Null);
}

#[test]
fn wrong_sign_does_not_certify_the_positive_third_derivative() {
    let mut input = radial(json!([["1/100", "11/1000"]]));
    input["order"] = json!(3);
    input["sign"] = json!(-1);
    let out = call("return_wall", &input).unwrap();
    assert!(out["segments"][0]["jet"][3][0].as_f64().unwrap() > 0.0);
    assert_eq!(out["proved"], false);
    assert_eq!(out["cycle_bound"], Value::Null);
}

#[test]
fn rejects_invalid_orders_and_orientation() {
    for (key, value) in [("order", 0), ("order", 2), ("order", 15), ("sign", 0)] {
        let mut input = radial(json!([["0", "1/1000"]]));
        input[key] = json!(value);
        assert!(call("return_wall", &input).is_err(), "{key}={value}");
    }
}

#[test]
fn hermite_extension_requires_a_matching_graph() {
    let mut d = radial(json!([["-21/1000", "1/50"]]));
    d["P"].as_array_mut().unwrap().push(json!([[1, 0], [0, 1]]));
    d["Q"].as_array_mut().unwrap().push(json!([[0, 1], [0, 1]]));
    d["order"] = json!(3);
    d["outer"] = json!({"box":[["-1/1000","1/1000"]],"lambda0":0,"alpha":"1/50",
       "ray":["1/100","1/20"],"segments":[["1/50","21/1000"]]});
    let r = call("return_count", &d).unwrap();
    assert_eq!(r["proved"], true, "{r}");
    assert_eq!(r["cycle_bound"], 1);
    assert_eq!(r["sharp"], false);
    assert_eq!(r["positive_cutoff"], "21/1000");
    d["outer"]["P"] = json!([]);
    assert!(call("return_count", &d).is_err());
    d["outer"].as_object_mut().unwrap().remove("P");
    d["outer"]["box"] = json!([["0", "1/1000"]]);
    assert!(call("return_count", &d).is_err());
}
