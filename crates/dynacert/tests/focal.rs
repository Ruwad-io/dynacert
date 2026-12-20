//! Benches of `focal` (families are tests, never in the module).
use serde_json::Value;

fn run(file: &str) -> Value {
    let d: Value = serde_json::from_str(&std::fs::read_to_string(file).unwrap()).unwrap();
    dynacert::api::call("focal_rank", &d).unwrap()
}

#[test]
fn darboux_cd31_rank_11() {
    // Darboux centre CD31 (Yu–Tian, arXiv 2612.20120), a = 2: 11 independent linear parts (Christopher: 11).
    let r = run("tests/data/focal_cd31_a2.json");
    assert_eq!(r["independent"], 11);
    assert_eq!(r["re_zero"], true);
}

#[test]
fn z2_reversible_centre_rank_3() {
    // Z2-equivariant cubic, reversible centre: rank 3 only.
    let r = run("tests/data/focal_z2_reversible.json");
    assert_eq!(r["independent"], 3);
}

#[test]
fn not_an_equilibrium_is_refused() {
    let d = serde_json::json!({"f": [[1, 0, "1"]], "g": [[0, 1, "1"]], "point": ["1", "0"], "kmax": 3});
    assert!(dynacert::api::call("focal_rank", &d).is_err());
}
