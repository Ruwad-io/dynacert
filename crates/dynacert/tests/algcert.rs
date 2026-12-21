//! Benches of `algcert` (THEORIE-CERTIFICATS-ALGEBRIQUES). Families are tests, never in the module.
//! Data files `tests/data/algcert_*.json` come from the sympy proposers of the research notes (certificats-algebriques-g);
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

// ---------- CA-GB, CA-RAD: radical Bautin ideal ----------

#[test]
fn groebner_check_basis_and_normal_forms() {
    // reduced grevlex basis of (x² − y, xy − 2), as msolve returns it
    let d = json!({"vars": ["x", "y"], "basis": ["y^2 - 2*x", "x*y - 2", "x^2 - y"], "order": "grevlex",
                   "reduce": ["x^3 - 2", "x"]});
    let r = call("groebner_check", &d);
    assert!(proved(&r), "{r}");
    assert_eq!(r["reduce"][0]["in_ideal"], true); // x³ − 2 = x(x² − y) + (xy − 2)
    assert_eq!(r["reduce"][1]["in_ideal"], false);
    // dropping an element breaks Buchberger's criterion
    let r = call("groebner_check", &json!({"vars": ["x", "y"], "basis": ["x*y - 2", "x^2 - y"]}));
    assert!(!proved(&r));
}

fn kukles_two_lines() -> Value {
    json!([{"kind": "graph", "pivots": ["b"], "generators": ["b"]},
           {"kind": "graph", "pivots": ["a"], "generators": ["a+c"]}])
}

#[test]
fn radical_kukles_and_a_non_radical_ideal() {
    let elim = json!({"basis": ["t0 + t1 - 1", "a*t1 + c*t1", "b*t1 - b", "a*b + b*c"], "cofactors": {"3": ["-4"]}});
    let d = json!({"vars": ["a", "b", "c"], "generators": ["-1/4*a*b - 1/4*b*c"], "components": kukles_two_lines(),
                   "elimination": elim});
    let r = call("ideal_radical", &d);
    assert!(proved(&r), "{r}");
    // (b²(a + c)) has the same variety but is not radical: ab + bc is not in it, no cofactors exist
    let mut d2 = d.clone();
    d2["generators"] = json!(["a*b^2 + b^2*c"]);
    d2["elimination"]["cofactors"] = json!({});
    let r = call("ideal_radical", &d2);
    assert!(!proved(&r));
    // a corrupted basis (an S-pair does not reduce) is caught
    let mut d3 = d.clone();
    d3["elimination"]["basis"] = json!(["t0 + t1 - 1", "a*t1 + c*t1", "a*b + b*c"]);
    let r = call("ideal_radical", &d3);
    assert!(!proved(&r));
    // b² is not a graph generator
    let mut d4 = d.clone();
    d4["components"][0]["generators"] = json!(["b^2"]);
    let r = call("ideal_radical", &d4);
    assert!(!proved(&r));
}

#[test]
fn radical_smooth_component() {
    // the circle x² + y² − 1: 1 = −g + (x/2)(2x) + (y/2)(2y)
    let d = json!({"vars": ["x", "y"], "generators": ["2*x^2 + 2*y^2 - 2"],
                   "components": [{"kind": "smooth", "generators": ["x^2 + y^2 - 1"], "membership": [["2"]],
                                   "unit": {"generators": ["-1"], "minors": {"0": "x/2", "1": "y/2"}}}],
                   "contained": [["1/2"]]});
    let r = call("ideal_radical", &d);
    assert!(proved(&r), "{r}");
    // (x² + y²)² − … : the double circle is not certified (the unit identity fails for (x² + y² − 1)²)
    let mut d2 = d.clone();
    d2["components"][0]["generators"] = json!(["(x^2 + y^2 - 1)^2"]);
    let r = call("ideal_radical", &d2);
    assert!(!proved(&r));
}

#[test]
fn bautin_kukles_strong() {
    // CA-BN + CA-RAD: V_k ∈ (V_1, V_2, V_3) for every k (data from the proposer radical.py: sympy + msolve)
    let mut d = file("algcert_kukles.json");
    d["radical"] = file("algcert_kukles_radical.json");
    let r = call("bautin_closed", &d);
    assert!(proved(&r), "{r}");
    assert!(r["statement"].as_str().unwrap().contains("Bautin ideal"));
    // a wrong cofactor of the eliminated generator breaks the radical part
    d["radical"]["elimination"]["cofactors"]["3"] = json!(["-2", "0", "0"]);
    assert!(!proved(&call("bautin_closed", &d)));
}

// ---------- CA-LT/R: Dulac remainders ----------

#[test]
fn chebyshev_log_with_remainders() {
    // g_0 = 1, g_1 = x log x + ρ, |θ^j ρ| ≤ x²: W_θ = x(L + 1 + t x) < 0 on ]0, 1/10]
    let d = json!({"vars": ["x", "L"], "functions": ["1", "x*L"], "delta": "1/10",
                   "remainders": [null, {"eta": 1, "b": 2, "c": 0}]});
    let r = call("chebyshev_log", &d);
    assert!(proved(&r), "{r}");
    assert_eq!(r["remainder_variables"].as_array().unwrap().len(), 2);
    // (1, L, x) with a remainder O(x²(1 − L)) on x
    let d = json!({"vars": ["x", "L"], "functions": ["1", "L", "x"], "delta": "1/10",
                   "remainders": [null, null, {"eta": "1/2", "b": 2, "c": 1}]});
    assert!(proved(&call("chebyshev_log", &d)));
    // a remainder as large as the function itself: not concluded
    let d = json!({"vars": ["x", "L"], "functions": ["1", "x*L"], "delta": "1/10",
                   "remainders": [null, {"eta": 1, "b": 0, "c": 0}]});
    assert!(!proved(&call("chebyshev_log", &d)));
}

// ---------- CG-COMP/J ----------

#[test]
fn composition_modulo_an_ideal() {
    // G = w²/2 (involution v = −w, K = v + w), F = a w + c w²: F is even iff a = 0
    let d = json!({"vars": ["w", "a", "c"], "x": "w", "G": "w^2/2", "F": "a*w + c*w^2", "base": 0, "K": "v + w",
                   "quotients": {"G": "(w - v)/2", "F": "c*(w - v)"},
                   "ideal": {"generators": ["a"], "cofactors": {"K | num(F(w) − F(v))": ["w - v"]}}});
    let r = call("centre_composition", &d);
    assert!(proved(&r), "{r}");
    // modulo (c) the same cofactor does not close the identity
    let mut d2 = d.clone();
    d2["ideal"]["generators"] = json!(["c"]);
    assert!(!proved(&call("centre_composition", &d2)));
}

#[test]
fn huge_exponents_are_refused_not_truncated() {
    // rapporteur v0.4, P1: 2³² + 1 used to be read as 1
    let d = json!({"vars": ["x"], "generators": [[[[4294967297u64], 1]]],
                   "components": [{"kind": "graph", "generators": ["x"], "pivots": ["x"]}], "contained": [["1"]]});
    assert!(dynacert::api::call("ideal_radical", &d).is_err());
    let d = json!({"vars": ["x", "L"], "functions": ["1", "x*L"], "delta": "1/10",
                   "remainders": [null, {"eta": 1, "b": 2, "c": 4294967296u64}]});
    assert!(dynacert::api::call("chebyshev_log", &d).is_err());
}
