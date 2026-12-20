//! Tests of mh_cells (THEORIE-MH §I.4 bis): one proved case, one refused case.
use dynacert::mh_cells::call_json;
use serde_json::json;

/// Linear field X = diag(−1, 2, 3) x: the plane with normal e₁ grows at rate 2 + 3 = 5, so ψ' ≡ 5 on the chart.
fn input(c: &str) -> serde_json::Value {
    json!({
        "field": [[[[1, 0, 0], "-1"]], [[[0, 1, 0], "2"]], [[[0, 0, 1], "3"]]],
        "cells": [[["-1", "0"], ["-1", "1"], ["0", "1"], ["-1/8", "1/8"], ["-1/8", "1/8"]],
                     [["0", "1"], ["-1", "1"], ["0", "1"], ["-1/8", "1/8"], ["-1/8", "1/8"]]],
        "dx": 1, "dn": 1, "scale": "1", "c": c
    })
}

#[test]
fn rate_below_five_is_proved() {
    let s = call_json(&input("4")).unwrap();
    assert_eq!(s["cells"]["proved_count"], 2, "{s}");
}

#[test]
fn rate_above_five_is_refused() {
    let s = call_json(&input("6")).unwrap();
    assert!(s["lp"]["margin"].as_f64().unwrap() < 0.0, "{s}");
    assert!(s.get("cells").is_none());
}

#[test]
fn bad_input_is_refused() {
    let mut e = input("4");
    e["cells"][0][0] = json!(["1", "0"]);
    assert!(call_json(&e).is_err());
}

#[test]
fn api_command_matches_direct_call() {
    let via_api = dynacert::api::call("mh_cells", &input("4")).unwrap();
    assert_eq!(via_api["cells"], call_json(&input("4")).unwrap()["cells"], "{via_api}");
}
