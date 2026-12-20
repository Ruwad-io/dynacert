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
