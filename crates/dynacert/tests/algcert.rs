//! Benches of `algcert` (THEORIE-CERTIFICATS-ALGEBRIQUES). Families are tests, never in the module.
//! Data files `tests/data/algcert_*.json` come from the sympy proposers of the thread (pistes/certificats-algebriques-g);
//! the judge re-checks every identity and sign exactly.
use serde_json::{json, Value};

fn call(name: &str, d: &Value) -> Value {
    dynacert::api::call(name, d).unwrap()
}
fn file(name: &str) -> Value {
    serde_json::from_str(&std::fs::read_to_string(format!("tests/data/{name}")).unwrap()).unwrap()
}
fn proved(v: &Value) -> bool {
    v["outcome"] == "proved"
}

// ---------- CA-T1, CA-T2 ----------

#[test]
fn vandermonde_odd_powers_are_ect_up_to_zero() {
    // x, x³, x⁵, x⁷: W_k = x^{e_k} · (non-zero constant) ; normalisation removes the zero at x = 0
    let r = call("chebyshev", &json!({"vars": ["x"], "functions": ["x", "x^3", "x^5", "x^7"], "interval": [0, "1/2"]}));
    assert!(proved(&r), "{r}");
    assert_eq!(r["parts"][3]["x_power"], 10); // e_3 = (1 + 3 + 5 + 7) − 3·4/2
}

#[test]
fn dependent_family_is_refused() {
    let r = call("chebyshev", &json!({"vars": ["x"], "functions": ["x", "2*x"], "interval": [0, 1]}));
    assert!(!proved(&r));
    assert_eq!(r["parts"][1]["outcome"], "false");
}

#[test]
fn bautin_like_family_with_parameter() {
    // φ_k = x^{2k+1}(1 + a x²), a ∈ [−1, 1], on [0, 1/4]
    let r = call(
        "chebyshev",
        &json!({"vars": ["x", "a"], "functions": ["x*(1+a*x^2)", "x^3*(1+a*x^2)", "x^5*(1-a*x)"],
                "interval": [0, "1/4"], "box": [[-1, 1]]}),
    );
    assert!(proved(&r), "{r}");
}

#[test]
fn sign_change_is_not_proved() {
    // (x − 1/3, 1): W_0 vanishes at 1/3 (refuted on [1/10, 1]; on [0, 1] the first witness may be the excluded end
    // point x = 0, which only gives "not concluded")
    let r = call("chebyshev", &json!({"vars": ["x"], "functions": ["x - 1/3", "1"], "interval": ["1/10", 1]}));
    assert!(!proved(&r));
    assert_eq!(r["parts"][0]["normalised_wronskian"]["outcome"], "false");
    let r = call("chebyshev", &json!({"vars": ["x"], "functions": ["x - 1/3", "1"], "interval": [0, 1]}));
    assert!(!proved(&r));
}

#[test]
fn remainders_ca_t2() {
    // φ_0 = x + ρ_0, φ_1 = x³ + ρ_1 with |ρ_i^{(j)}| ≤ 10⁻³ x^{5 − j}
    let rem = json!({"order": 5, "bounds": ["1/1000", "1/1000"]});
    let r = call(
        "chebyshev",
        &json!({"vars": ["x"], "functions": ["x", "x^3"], "interval": [0, "1/2"], "remainders": [rem, rem]}),
    );
    assert!(proved(&r), "{r}");
    // a remainder as large as the leading term cannot be certified
    let big = json!({"order": 1, "bounds": [2, 2]});
    let r = call(
        "chebyshev",
        &json!({"vars": ["x"], "functions": ["x", "x^3"], "interval": [0, "1/2"], "remainders": [big, null]}),
    );
    assert!(!proved(&r));
}

// ---------- CA-T3 ----------

#[test]
fn abelian_petrov_quadratic_hamiltonian() {
    // H = y²/2 + x²/2 − x³/3 (B = 1/2, m = 1), I_0 = ∮ y dx, I_1 = ∮ x y dx (s = 1): Chebyshev up to x1 = 9/10
    let r = call(
        "chebyshev_abelian",
        &json!({"vars": ["x"], "A": "x^2/2 - x^3/3", "B": "1/2", "m": 1, "s": 1, "f": ["1", "x"], "x1": "9/10"}),
    );
    assert!(proved(&r), "{r}");
}

#[test]
fn abelian_condition_s_refused() {
    let d = json!({"vars": ["x"], "A": "x^2/2", "B": 1, "m": 1, "s": 1, "f": ["1", "x", "x^2", "x^3"], "x1": "1/2"});
    assert!(dynacert::api::call("chebyshev_abelian", &d).is_err());
}

#[test]
fn abelian_arc_must_stay_regular() {
    // beyond the saddle x = 1 of A = x²/2 − x³/3 the arc is not a graph: not concluded
    let r = call(
        "chebyshev_abelian",
        &json!({"vars": ["x"], "A": "x^2/2 - x^3/3", "B": "1/2", "m": 1, "s": 1, "f": ["1", "x"], "x1": "11/10"}),
    );
    assert!(!proved(&r));
}

// ---------- log-polynomials ----------

#[test]
fn logpoly_sign_basic() {
    // 1 + x log x > 0 on ]0, 1/2] (x |log x| ≤ 1/e)
    let r = call("logpoly_sign", &json!({"vars": ["x", "L"], "P": "1 + x*L", "delta": "1/2"}));
    assert!(proved(&r), "{r}");
    // 1 + log x changes sign at 1/e
    let r = call("logpoly_sign", &json!({"vars": ["x", "L"], "P": "1 + L", "delta": "1/2"}));
    assert_eq!(r["report"]["outcome"], "false", "{r}");
    // x² (log x)² − x³ > 0 near 0, with a parameter: L² + a x on ]0, 1/10], a ∈ [−1, 1]
    let r = call(
        "logpoly_sign",
        &json!({"vars": ["x", "L", "a"], "P": "x^2*L^2 + a*x^3", "delta": "1/10", "box": [[-1, 1]]}),
    );
    assert!(proved(&r), "{r}");
}

#[test]
fn chebyshev_log_dulac_scale() {
    // (1, log x, x, x log x) on ]0, 1/10]: the first terms of a Dulac expansion near a saddle of ratio 1
    let r = call("chebyshev_log", &json!({"vars": ["x", "L"], "functions": ["1", "L", "x", "x*L"], "delta": "1/10"}));
    assert!(proved(&r), "{r}");
}

// ---------- centres ----------

#[test]
fn darboux_quartic_component_modulo_ideal() {
    // linear + cubic homogeneous: component X (A = 3, B = 0, C = 1, |D| = 2), invariant quartic, V = f^{5/2}
    let r = call("centre_darboux", &file("algcert_quartic_X.json"));
    assert!(proved(&r), "{r}");
}

#[test]
fn darboux_wrong_exponent_fails() {
    let mut d = file("algcert_quartic_X.json");
    d["curves"][0]["a"] = json!("2");
    let r = call("centre_darboux", &d);
    assert!(!proved(&r));
}

#[test]
fn darboux_on_a_box_lotka_volterra_like() {
    // Kukles quadratic on its component a + c = 0, written with c = −a, a, b in a box: invariant conic, V = f
    let d = json!({"vars": ["x", "y", "a", "b"], "P": "-y", "Q": "x + a*x^2 + b*x*y - a*y^2",
        "curves": [{"f": "a^2*x^2 - a^2*y^2 + a*b*x*y + 2*a*x + b*y + 1", "K": "b*x - 2*a*y", "a": 1}],
        "box": [[-2, 2], [-2, 2]]});
    let r = call("centre_darboux", &d);
    assert!(proved(&r), "{r}");
}

#[test]
fn reversible_and_not() {
    let d = json!({"vars": ["x", "y", "a", "c"], "P": "-y + a*x*y", "Q": "x + c*x^2 + y^2", "R": [[1, 0], [0, -1]],
                   "box": [[-1, 1], [-1, 1]]});
    assert!(proved(&call("centre_reversible", &d)));
    let d = json!({"vars": ["x", "y"], "P": "-y + x^2", "Q": "x + x*y", "R": [[1, 0], [0, -1]]});
    assert!(!proved(&call("centre_reversible", &d)));
}

#[test]
fn composition_nicklason() {
    let r = call("centre_composition", &file("algcert_nicklason.json"));
    assert!(proved(&r), "{r}");
    let mut d = file("algcert_nicklason.json");
    d["F"]["num"] = json!("-(w-1)^2*(w+2)*(w^3+3*w+3)");
    let r = call("centre_composition", &d);
    assert!(!proved(&r));
}

// ---------- focal values, ideals, CA-BN ----------

#[test]
fn focal_values_exact() {
    // ẋ = −y + x(x² + y²), ẏ = x: V_1 = ⟨2x²(x² + y²)⟩ = 1
    let r = call("focal_values", &json!({"vars": ["x", "y"], "P": "-y + x*(x^2+y^2)", "Q": "x", "N": 1}));
    assert_eq!(r["focal_values"][0], "1");
    // Kukles: V_1 = −b(a + c)/4 (independent sympy computation, same normalisation)
    let r = call(
        "focal_values",
        &json!({"vars": ["x", "y", "a", "b", "c"], "P": "-y",
                                         "Q": "x + a*x^2 + b*x*y + c*y^2", "N": 2}),
    );
    let v1 = r["focal_values"][0].as_str().unwrap().to_string();
    let c = call(
        "ideal_cofactors",
        &json!({"vars": ["a", "b", "c"], "target": v1, "generators": ["a*b + b*c"],
                                            "cofactors": ["-1/4"]}),
    );
    assert_eq!(c["outcome"], "proved");
}

#[test]
fn bautin_closed_kukles() {
    let r = call("bautin_closed", &file("algcert_kukles.json"));
    assert!(proved(&r), "{r}");
    let mut d = file("algcert_kukles.json");
    d["cover"]["cofactors"]["0,0"] = json!(["-3", "0", "0"]);
    assert!(!proved(&call("bautin_closed", &d)));
}
