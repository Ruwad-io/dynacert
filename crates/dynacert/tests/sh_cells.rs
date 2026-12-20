//! Tests of sh_cells (THEORIE-SH, Lemma SH-N): cover of the maximal invariant set by cells.
use dynacert::sh_cells::call_json;
use serde_json::json;

/// Saddle X = (x, −y, −z) on [−2, 2]³: Inv = {0}; the cells of the origin must stay.
fn input(tau: Option<&str>) -> serde_json::Value {
    let mut d = json!({
        "field": [[[[1, 0, 0], "1"]], [[[0, 1, 0], "-1"]], [[[0, 0, 1], "-1"]]],
        "box": [["-2", "2"], ["-2", "2"], ["-2", "2"]], "h0": "1", "levels": 1
    });
    if let Some(t) = tau {
        d["tau"] = json!(t);
    }
    d
}

#[test]
fn face_graph_prunes_and_keeps_the_origin() {
    // Grid planes where a component vanishes leave spurious two-cycles: the face graph is sound but prunes little
    // (here nothing). The time-τ graph is the useful one.
    let s = call_json(&input(None)).unwrap();
    let cells = s["cells"].as_array().unwrap();
    assert!(cells.contains(&json!([3, 3, 3])) && cells.contains(&json!([4, 4, 4])), "{s}");
}

#[test]
fn time_tau_graph_keeps_the_origin() {
    let s = call_json(&input(Some("1"))).unwrap();
    let cells = s["cells"].as_array().unwrap();
    assert!(cells.iter().any(|c| c == &json!([3, 3, 3]) || c == &json!([4, 4, 4])), "{s}");
    assert_eq!(s["levels"][1]["failed_enclosures"], 0, "{s}");
    assert!(cells.len() < 512, "nothing pruned: {}", cells.len());
}

#[test]
fn bad_input_is_refused() {
    let mut e = input(None);
    e["h0"] = json!("-1");
    assert!(call_json(&e).is_err());
}

/// Lorenz-type linear test: X = (−x, −y, −z), W = x² + y² + z²: Ẇ < 0 off the origin, so {W < 1/4} absorbs.
fn sink(m: &str) -> serde_json::Value {
    json!({
        "field": [[[[1, 0, 0], "-1"]], [[[0, 1, 0], "-1"]], [[[0, 0, 1], "-1"]]],
        "constraints": [[[[2, 0, 0], "1"], [[0, 2, 0], "1"], [[0, 0, 2], "1"], [[0, 0, 0], "-1"]]],
        "box": [["-2", "2"], ["-2", "2"], ["-2", "2"]], "h0": "1/2", "levels": 0, "tau": "1/2",
        "absorbing": {"w": [[[2, 0, 0], "1"], [[0, 2, 0], "1"], [[0, 0, 2], "1"]], "m": m, "h": "1/8"}
    })
}

#[test]
fn absorbing_ball_is_proved_and_used() {
    let s = call_json(&sink("1/4")).unwrap();
    assert_eq!(s["absorbing"]["not_proved"], 0, "{s}");
    assert!(!s["cells"].as_array().unwrap().is_empty());
}

#[test]
fn absorbing_ball_with_wrong_derivative_is_refused() {
    // reversed field X = (x, y, z): Ẇ > 0, the claim must fail
    let mut e = sink("1/4");
    e["field"] = json!([[[[1, 0, 0], "1"]], [[[0, 1, 0], "1"]], [[[0, 0, 1], "1"]]]);
    let s = call_json(&e).unwrap();
    assert!(s["absorbing"]["not_proved"].as_u64().unwrap() > 0, "{s}");
}

#[test]
fn constraint_set_outside_the_box_is_refused() {
    let mut e = sink("1/4");
    e["box"] = json!([["-1/2", "1/2"], ["-2", "2"], ["-2", "2"]]);
    assert!(call_json(&e).is_err());
}

/// Non-regression on Lorenz (σ = 10, β = 8/3, r = 28) in the classical absorbing ball x² + y² + (z − 38)² ≤ 1800:
/// the time-τ graph with Lohner sheets removes most cells and keeps the cells of the three equilibria.
#[test]
fn lorenz_cover_shrinks_and_keeps_equilibria() {
    let d = json!({
        "field": [[[[0, 1, 0], "10"], [[1, 0, 0], "-10"]],
                  [[[1, 0, 0], "28"], [[0, 1, 0], "-1"], [[1, 0, 1], "-1"]],
                  [[[1, 1, 0], "1"], [[0, 0, 1], "-8/3"]]],
        "constraints": [[[[2, 0, 0], "1"], [[0, 2, 0], "1"], [[0, 0, 2], "1"], [[0, 0, 1], "-76"], [[0, 0, 0], "-356"]]],
        "box": [["-44", "44"], ["-44", "44"], ["-6", "82"]], "h0": "2", "levels": 0, "tau": "1/10"
    });
    let s = call_json(&d).unwrap();
    let l = &s["levels"][0];
    assert_eq!(l["failed_enclosures"], 0, "{l}");
    assert!(l["kept"].as_u64().unwrap() * 2 < l["candidates"].as_u64().unwrap(), "{l}");
    let cells = s["cells"].as_array().unwrap();
    // grid lo = (−44, −44, −6), h = 2: origin → (22, 22, 3); C± ≈ (±8.49, ±8.49, 27) → (26, 26, 16), (17, 17, 16)
    for c in [[22, 22, 3], [26, 26, 16], [17, 17, 16]] {
        assert!(cells.contains(&json!(c)), "{c:?} missing");
    }
}
