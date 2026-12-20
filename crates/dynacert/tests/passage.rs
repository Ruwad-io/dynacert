//! Tests of the "passage_tube" command (tube of lemma TL along an arc, judged exactly).
use serde_json::json;

/// x' = 1, y' = y/2, z' = −z: the arc from the origin is γ(t) = (t, 0, 0). The target box [1, 2] × [−1, 1]² scaled
/// by 3/4 is entered at x = 9/8, so the duration is 9/8 (by hand). The tube must pass the exact judge, its exit
/// face lie in the target and its entry rectangle in the source.
#[test]
fn passage_linear_saddle_proved() {
    let field = json!([[[[0, 0, 0], "1"]], [[[0, 1, 0], "1/2"]], [[[0, 0, 1], "-1"]]]);
    let d = json!({"n": 3, "field": field, "x0": ["0", "0", "0"],
        "target": [["1", "2"], ["-1", "1"], ["-1", "1"]], "source": [["-1/2", "1/2"], ["-1", "1"], ["-1", "1"]],
        "slices": 8, "h": "1/10"});
    let r = dynacert::api::call("passage_tube", &d).unwrap();
    assert_eq!(r["ok"], json!(true), "{}", r["judge"]);
    assert_eq!(r["exit_in_target"], json!(true));
    assert_eq!(r["entry_in_source"], json!(true));
    let tt = r["build"]["duration"].as_f64().unwrap();
    assert!((tt - 1.125).abs() < 1e-9, "duration {tt}");
    // the certificate is self-contained: the generic judge accepts it as it stands
    let g = dynacert::api::call("graph", &r["certificate"]).unwrap();
    assert!(
        g["failing_slices"].as_array().unwrap().is_empty() && g["failing_junctions"].as_array().unwrap().is_empty()
    );
}

/// Same field, ellipsoidal target {(x − 3/2)² + y² + z² ≤ 1/4}: scaled by 3/4 it is entered at x = 3/2 − 3/8 = 9/8.
#[test]
fn passage_ellipsoid_target() {
    let field = json!([[[[0, 0, 0], "1"]], [[[0, 1, 0], "1/2"]], [[[0, 0, 1], "-1"]]]);
    let d = json!({"n": 3, "field": field, "x0": ["0", "0", "0"],
        "target": {"center": ["3/2", "0", "0"], "P": [["1", "0", "0"], ["0", "1", "0"], ["0", "0", "1"]], "level": "1/4"},
        "slices": 8, "h": "1/10"});
    let r = dynacert::api::call("passage_tube", &d).unwrap();
    assert_eq!(r["ok"], json!(true), "{}", r["judge"]);
    assert_eq!(r["exit_in_target"], json!(true));
    let tt = r["build"]["duration"].as_f64().unwrap();
    assert!((tt - 1.125).abs() < 1e-9, "duration {tt}");
}

/// A tampered certificate (core moved off the orbit by 1/2 on one slice) is refused by the judge.
#[test]
fn passage_tampered_certificate_refused() {
    let field = json!([[[[0, 0, 0], "1"]], [[[0, 1, 0], "1/2"]], [[[0, 0, 1], "-1"]]]);
    let d = json!({"n": 3, "field": field, "x0": ["0", "0", "0"],
        "target": [["1", "2"], ["-1", "1"], ["-1", "1"]], "slices": 8, "h": "1/10"});
    let r = dynacert::api::call("passage_tube", &d).unwrap();
    let mut c = r["certificate"].clone();
    // the y-component of the core gets the linear term 1/2 (it should be 0: the orbit is the x-axis)
    c["vertices"][0]["slices"][3]["gamma"][1][1] = json!("1/2");
    let g = dynacert::api::call("graph", &c).unwrap();
    assert!(!g["failing_slices"].as_array().unwrap().is_empty());
}

/// No entry into the target before tmax, or a malformed input: refused, never "ok".
#[test]
fn passage_refuses() {
    let field = json!([[[[0, 0, 0], "1"]], [[[0, 1, 0], "1/2"]], [[[0, 0, 1], "-1"]]]);
    let d = json!({"n": 3, "field": field, "x0": ["0", "0", "0"],
        "target": [["-2", "-1"], ["-1", "1"], ["-1", "1"]], "slices": 8, "h": "1/10"});
    assert!(dynacert::api::call("passage_tube", &d).is_err());
    let mut d2 = d.clone();
    d2["target"] = json!([["1", "2"], ["-1", "1"]]);
    assert!(dynacert::api::call("passage_tube", &d2).is_err());
}
