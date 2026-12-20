//! Tests of mh_cellules (THEORIE-MH §I.4 bis): one proved case, one refused case.
use gnoyau::mh_cellules::appeler_json;
use serde_json::json;

/// Linear field X = diag(−1, 2, 3) x: the plane with normal e₁ grows at rate 2 + 3 = 5, so ψ' ≡ 5 on the chart.
fn entree(c: &str) -> serde_json::Value {
    json!({
        "champ": [[[[1, 0, 0], "-1"]], [[[0, 1, 0], "2"]], [[[0, 0, 1], "3"]]],
        "cellules": [[["-1", "0"], ["-1", "1"], ["0", "1"], ["-1/8", "1/8"], ["-1/8", "1/8"]],
                     [["0", "1"], ["-1", "1"], ["0", "1"], ["-1/8", "1/8"], ["-1/8", "1/8"]]],
        "dx": 1, "dn": 1, "echelle": "1", "c": c
    })
}

#[test]
fn rate_below_five_is_proved() {
    let s = appeler_json(&entree("4")).unwrap();
    assert_eq!(s["cellules"]["prouvees"], 2, "{s}");
}

#[test]
fn rate_above_five_is_refused() {
    let s = appeler_json(&entree("6")).unwrap();
    assert!(s["lp"]["marge"].as_f64().unwrap() < 0.0, "{s}");
    assert!(s.get("cellules").is_none());
}

#[test]
fn bad_input_is_refused() {
    let mut e = entree("4");
    e["cellules"][0][0] = json!(["1", "0"]);
    assert!(appeler_json(&e).is_err());
}
