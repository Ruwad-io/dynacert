//! Invalid RP-Phi requests must fail before numerical subdivision.
use dynacert::api::call;
use serde_json::json;

#[test]
fn rejects_missing_dimension_zero_margin_and_reversed_segments() {
    let base = json!({
        "m":1, "box":[["-1","1"]], "lambda0":"0", "alpha":"1",
        "P":[[[0,1],[-1,0]]], "Q":[[[1,0],[1,0]]],
        "segments":[["1","2"]]
    });
    for (key, value, reason) in [
        ("box", json!([]), "parameter interval"),
        ("box", json!([[0, 1], [0, 1]]), "parameter interval"),
        ("box", json!([[1, -1]]), "parameter interval"),
        ("alpha", json!("0"), "alpha > 0"),
        ("lambda0", json!("2"), "lambda0 outside"),
        ("P", json!([[[1], [1, 0]]]), "two exponents"),
        ("P", json!([[[u64::MAX, 0], [1, 0]]]), "degree overflow"),
        // Both rationals round to the same binary64 number.
        ("segments", json!([["9007199254740993/9007199254740992", "1"]]), "segment 0 < a < b"),
    ] {
        let mut bad = base.clone();
        bad[key] = value;
        let err = call("return_folds", &bad).unwrap_err();
        assert!(err.contains(reason), "{key}: {err}");
    }
}
