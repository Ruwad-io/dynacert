//! Tests of the exact 2-D CAD sign certificate (dynacert::cad2), cases from THEORIE-CHERKAS §10–§11.
use dynacert::api::call;
use serde_json::json;

/// f + α g for the network ((1,1),(−1,0),(0,−1)) with α = −λ: λx² − 2x + 1 ≥ 0 on x > 0 when tr = (1 − λ)/λ < 0.
#[test]
fn lemma_b_simple_network() {
    let d = json!({"h": [[2, 1, 1], [1, 0, -2], [0, 0, 1]], "a": null,
                   "condition": {"num": [[0, 1], [1, -1]], "den": [[1, 1]], "sign": -1}});
    let r = call("cad2", &d).unwrap();
    assert_eq!(r["verdict"], "nonnegative", "{r}");
    // on the other side (tr > 0) the discriminant 4(1 − λ) is positive: a negative point must be found
    let d2 = json!({"h": [[2, 1, 1], [1, 0, -2], [0, 0, 1]], "a": null,
                    "condition": {"num": [[0, 1], [1, -1]], "den": [[1, 1]], "sign": 1}});
    assert_eq!(call("cad2", &d2).unwrap()["verdict"], "negative");
}

/// A root very close to the boundary must be seen (referee report RAPPORT-LIENARD-1, point S2).
#[test]
fn root_next_to_the_boundary() {
    // (x − 10⁻⁷)(x − 2)(x − 3) = x³ − (5 + ε)x² + (6 + 5ε)x − 6ε, negative on ]0, ε[
    let d = json!({"h": [[3, 0, 1], [2, 0, "-50000001/10000000"], [1, 0, "60000005/10000000"], [0, 0, "-6/10000000"]],
                   "a": null, "condition": {"num": [[0, 1]], "den": [[0, 1]], "sign": 1}});
    let r = call("cad2", &d).unwrap();
    assert_eq!(r["verdict"], "negative", "{r}");
}

/// Zhang's monotonicity for ((3,1),(−1,0),(1,−1)): H = 3λ²x³ − 2λ²x² − 12λx² + 7λx + 24x − 8 on x > 1/λ.
/// It fails on tr = (8 − λ)/λ > 0 and holds on λ < 5.
#[test]
fn zhang_resisting_network() {
    let h = json!([[3, 2, 3], [2, 2, -2], [2, 1, -12], [1, 1, 7], [1, 0, 24], [0, 0, -8]]);
    let a = json!({"num": [[0, 1]], "den": [[1, 1]]});
    let fail = json!({"h": h, "a": a, "condition": {"num": [[0, 8], [1, -1]], "den": [[1, 1]], "sign": 1}});
    let r = call("cad2", &fail).unwrap();
    assert_eq!(r["verdict"], "negative", "{r}");
    let ok = json!({"h": h, "a": a, "condition": {"num": [[0, 5], [1, -1]], "den": [[0, 1]], "sign": 1}});
    let r = call("cad2", &ok).unwrap();
    assert_eq!(r["verdict"], "nonnegative", "{r}");
}

/// An identically zero projection polynomial is a refusal, never a pass.
#[test]
fn zero_projection_is_refused() {
    // H = x (x − 1)² has a double root for every λ: the discriminant vanishes identically
    let d = json!({"h": [[3, 0, 1], [2, 0, -2], [1, 0, 1]], "a": null,
                   "condition": {"num": [[0, 1]], "den": [[0, 1]], "sign": 1}});
    assert!(call("cad2", &d).is_err());
}
