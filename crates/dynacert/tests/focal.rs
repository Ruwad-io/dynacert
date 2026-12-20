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

fn curve(d: serde_json::Value) -> Value {
    dynacert::api::call("focal_curve", &d).unwrap()
}

#[test]
fn stable_sign_convention() {
    // ż = i z + z² z̄ : ṙ = r³, unstable, so c_1 = 2 (same sign and scale as c_0 = 2σ).
    let r = curve(serde_json::json!({"complex": [{"p": 2, "q": 1, "c": ["1", "0"], "d": []}], "params": 0, "kmax": 2}));
    assert_eq!(r["orders"][1]["order"], 0);
    assert_eq!(r["orders"][1]["leading"], "2");
    assert_eq!(r["k_end"], 1);
}

#[test]
fn hopf_one_cycle_along_a_curve() {
    // σ = −ε, a = 1: c_0 = −2ε, c_1 = 2, edge polynomial −2 + 2u: one small cycle.
    let r = curve(serde_json::json!({"complex": [{"p": 2, "q": 1, "c": ["1", "0"], "d": []}], "params": 0,
                                     "sigma": ["0", "-1"], "kmax": 2}));
    assert_eq!(r["cycles"], 1);
}

#[test]
fn degenerate_hopf_two_cycles_one_edge() {
    // σ = ε², a = −3ε, b = 1 (ż = (σ + i) z + a z² z̄ + b z³ z̄²): polynomial 2 − 6u + 2u², two positive roots.
    let d = serde_json::json!({"complex": [{"p": 2, "q": 1, "c": ["0", "0"], "d": [["1", "0"]]},
                                           {"p": 3, "q": 2, "c": ["1", "0"], "d": [["0", "0"]]}],
                               "params": 1, "curve": [["0", "-3"]], "sigma": ["0", "0", "1"], "kmax": 3});
    let r = curve(d);
    assert_eq!(r["k_end"], 2);
    assert_eq!(r["cycles"], 2);
}

#[test]
fn degenerate_hopf_no_cycle_when_roots_are_negative() {
    // σ = ε², a = +3ε, b = 1: polynomial 2 + 6u + 2u² has no positive root: zero cycles (not a failure).
    let d = serde_json::json!({"complex": [{"p": 2, "q": 1, "c": ["0", "0"], "d": [["1", "0"]]},
                                           {"p": 3, "q": 2, "c": ["1", "0"], "d": [["0", "0"]]}],
                               "params": 1, "curve": [["0", "3"]], "sigma": ["0", "0", "1"], "kmax": 3});
    assert_eq!(curve(d)["cycles"], 0);
}

#[test]
fn curve_refuses_a_linear_term() {
    let d = serde_json::json!({"complex": [{"p": 1, "q": 0, "c": ["1", "0"], "d": []}], "params": 0, "kmax": 2});
    assert!(dynacert::api::call("focal_curve", &d).is_err());
}
