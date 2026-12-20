//! separatrix_loop: the saddle loop of q03 (H(3), PLAN-H3 §11.6), λ ∈ [−1e−6, 1e−6].
use serde_json::Value;

fn q03() -> Value {
    let txt = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/separatrix_q03.json")).unwrap();
    serde_json::from_str(&txt).unwrap()
}

#[test]
fn q03_saddle_loop_is_proved_and_contains_the_floating_point_hits() {
    let r = dynacert::api::call("separatrix_loop", &q03()).unwrap();
    assert_eq!(r["outcome"], "proved");
    assert_eq!(r["winding"].as_i64().unwrap().abs(), 1);
    // independent floating-point hits (polycycles-g/ZONE-Q03-BOUCLE): x_s ≈ 0.46561, x_u ≈ 0.4657
    let gap = r["gap"].as_array().unwrap();
    let (lo, hi) = (gap[0].as_f64().unwrap(), gap[1].as_f64().unwrap());
    assert!(lo < 0.4656 && 0.4657 < hi && hi < 0.5, "gap {lo} {hi}");
}

#[test]
fn a_line_point_outside_the_loop_is_refused() {
    // from p0 = (−1, 0) the half-line x > −1 is first met downward, at x ≈ −0.43: no barrier
    let mut d = q03();
    d["line"]["p0"] = serde_json::json!([-1, 0]);
    let r = dynacert::api::call("separatrix_loop", &d);
    assert!(r.is_err() || r.unwrap()["outcome"] != "proved");
}

#[test]
fn a_direction_off_the_line_is_refused() {
    let mut d = q03();
    d["line"]["v"] = serde_json::json!([1, 1]);
    assert!(dynacert::api::call("separatrix_loop", &d).is_err());
}
