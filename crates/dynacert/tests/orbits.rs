//! Tests of the "orbits" command (floating-point orbit search, not a proof).
mod common;
use serde_json::{json, Value};

/// Limit cycle r = 1 of θ' = 1, r' = μ r (1 − r²), times z' = λ z, as a cubic field:
/// x' = −y + μ x (1 − x² − y²), y' = x + μ y (1 − x² − y²), z' = λ z.
/// Section {y = 0}, crossed upward (dir +1) at x > 0. Proved by hand: the return time is 2π for every point
/// (θ' = 1), the fixed point is (x, z) = (1, 0), and DP there is diag(e^{−4πμ}, e^{2πλ}) (the radial equation
/// linearised at r = 1 is ρ' = −2μ ρ).
fn cycle(mu: f64, lam: f64) -> Value {
    // exact rationals p/q (the field parser reads fractions, not decimals)
    let q = |x: f64| format!("{}/1024", (x * 1024.0).round() as i64);
    let (m, l, mm) = (q(mu), q(lam), q(-mu));
    json!([
        [[[0, 1, 0], "-1"], [[1, 0, 0], m], [[3, 0, 0], mm.clone()], [[1, 2, 0], mm.clone()]],
        [[[1, 0, 0], "1"], [[0, 1, 0], m], [[2, 1, 0], mm.clone()], [[0, 3, 0], mm.clone()]],
        [[[0, 0, 1], l]]
    ])
}

#[test]
fn orbits_saddle_of_a_cycle_proved_by_hand() {
    let (mu, lam) = (0.25, 0.125);
    // points near the cycle, plus two far points: Newton steps are refused beyond 0.2 × the diameter of the sample
    let mut pts: Vec<Value> =
        (0..40).map(|k| json!([1.0 + 0.01 * ((k as f64) * 0.7).sin(), 1e-3 * ((k as f64) * 1.3).cos()])).collect();
    pts.push(json!([0.5, -0.5]));
    pts.push(json!([1.5, 0.5]));
    let d = json!({"n": 3, "field": cycle(mu, lam), "section": {"i": 1, "c": 0.0, "dir": 1}, "task": "saddles", "points": pts, "nmax": 1});
    let r = dynacert::api::call("orbits", &d).unwrap();
    let s = &r["saddles"][0];
    let g = |v: &Value| v.as_f64().unwrap();
    assert_eq!(r["saddles"].as_array().unwrap().len(), 1, "{r}");
    assert!((g(&s["q"][0]) - 1.0).abs() < 1e-11 && g(&s["q"][1]).abs() < 1e-11, "{s}");
    assert!((g(&s["t"]) - 2.0 * std::f64::consts::PI).abs() < 1e-11, "{s}");
    let (lu, ls) = ((2.0 * std::f64::consts::PI * lam).exp(), (-4.0 * std::f64::consts::PI * mu).exp());
    assert!((g(&s["lam"][0]) - lu).abs() < 1e-9 * lu && (g(&s["lam"][1]) - ls).abs() < 1e-9, "{s}");
    // returns of other points: same time 2π
    let d = json!({"n": 3, "field": cycle(mu, lam), "section": {"i": 1, "c": 0.0, "dir": 1}, "task": "returns", "points": [[0.7, 0.01], [1.3, -0.02]]});
    for rr in dynacert::api::call("orbits", &d).unwrap()["returns"].as_array().unwrap() {
        assert!((g(&rr["t"]) - 2.0 * std::f64::consts::PI).abs() < 1e-11, "{rr}");
    }
}

#[test]
fn orbits_refuses_malformed_input() {
    let base =
        json!({"n": 3, "field": cycle(0.25, 0.125), "section": {"i": 1, "c": 0.0, "dir": 1}, "points": [[1.0, 0.0]]});
    let mut d = base.clone();
    d["task"] = json!("periodic");
    assert!(dynacert::api::call("orbits", &d).is_err());
    let mut d = base.clone();
    d["task"] = json!("returns");
    d["points"] = json!([[1.0, 0.0, 0.0]]);
    assert!(dynacert::api::call("orbits", &d).is_err());
    let mut d = base;
    d["task"] = json!("returns");
    d["section"]["i"] = json!(3);
    assert!(dynacert::api::call("orbits", &d).is_err());
}

/// Non-regression against the Python research code (gtubes section.py, m17.selles; scipy DOP853 at rtol 1e-12)
/// on Sprott B, section {z = 0} crossed downward: five returns with their derivative, and the 22 saddles of
/// period ≤ 4 found from the 300 sampled returns (same list, same order). The data file keeps its French keys.
#[test]
fn orbits_sprott_b_same_as_python() {
    let Some(p) = common::data_root("catalogue-cibles/m17/donnees_rust/retours_B.json") else { return };
    let d: Value = serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap();
    let base = json!({"n": 3, "field": d["champ"], "section": {"i": 2, "c": 0.0, "dir": -1}});
    let g = |v: &Value| v.as_f64().unwrap();
    let mut e = base.clone();
    e["task"] = json!("returns");
    e["points"] = Value::Array(d["retours"].as_array().unwrap().iter().map(|r| r["q"].clone()).collect());
    let r = dynacert::api::call("orbits", &e).unwrap();
    for (a, b) in r["returns"].as_array().unwrap().iter().zip(d["retours"].as_array().unwrap()) {
        for j in 0..2 {
            assert!((g(&a["q"][j]) - g(&b["q2"][j])).abs() < 1e-11, "{a} {b}");
            for k in 0..2 {
                assert!(
                    (g(&a["dp"][j][k]) - g(&b["M"][j][k])).abs() < 1e-9 * (1.0 + g(&b["M"][j][k]).abs()),
                    "{a} {b}"
                );
            }
        }
        assert!((g(&a["t"]) - g(&b["T"])).abs() < 1e-11);
    }
    let mut e = base;
    e["task"] = json!("saddles");
    e["points"] = Value::Array(d["pts"].as_array().unwrap()[20..].to_vec());
    e["nmax"] = json!(4);
    let r = dynacert::api::call("orbits", &e).unwrap();
    let (a, b) = (r["saddles"].as_array().unwrap(), d["selles"].as_array().unwrap());
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(b) {
        assert_eq!(x["period"], y["n"]);
        for j in 0..2 {
            assert!((g(&x["q"][j]) - g(&y["q"][j])).abs() < 1e-9, "{x} {y}");
        }
        assert!((g(&x["lam"][0]) - g(&y["lam"][0])).abs() < 1e-6 * g(&y["lam"][0]).abs(), "{x} {y}");
        assert!((g(&x["t"]) - g(&y["T"])).abs() < 1e-9);
    }
}

/// Homoclinic points of the period-1 saddle of Sprott B: each one, mapped m times, lands on the local stable
/// manifold (unstable coordinate zero, stable coordinate b). Checked here by an independent call ("returns"),
/// not against the Python reference (its run is too slow to keep as a test).
#[test]
fn orbits_homoclinics_land_on_the_stable_manifold() {
    let Some(p) = common::data_root("catalogue-cibles/m17/donnees_rust/retours_B.json") else { return };
    let d: Value = serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap();
    let base = json!({"n": 3, "field": d["champ"], "section": {"i": 2, "c": 0.0, "dir": -1}});
    let g = |v: &Value| v.as_f64().unwrap();
    let mut e = base.clone();
    e["task"] = json!("saddles");
    e["points"] = Value::Array(d["pts"].as_array().unwrap()[20..].to_vec());
    e["nmax"] = json!(1);
    let sad = dynacert::api::call("orbits", &e).unwrap()["saddles"][0].clone();
    let mut e = base.clone();
    e["task"] = json!("homoclinics");
    e["period"] = json!(1);
    e["p"] = sad["q"].clone();
    e["lam"] = sad["lam"].clone();
    e["vec"] = sad["vec"].clone();
    e["mmax"] = json!(5);
    let h = dynacert::api::call("orbits", &e).unwrap()["homoclinics"].as_array().unwrap().clone();
    assert!(!h.is_empty(), "no homoclinic point found");
    let (q, v) = ([g(&sad["q"][0]), g(&sad["q"][1])], &sad["vec"]);
    let (eu, es) = ([g(&v[0][0]), g(&v[1][0])], [g(&v[0][1]), g(&v[1][1])]);
    let det = eu[0] * es[1] - eu[1] * es[0];
    for x in &h {
        let (s, m) = (g(&x["s"]), x["m"].as_u64().unwrap());
        let mut e = base.clone();
        e["task"] = json!("returns");
        e["k"] = json!(m);
        e["points"] = json!([[q[0] + s * eu[0], q[1] + s * eu[1]]]);
        let r = dynacert::api::call("orbits", &e).unwrap();
        let y = [g(&r["returns"][0]["q"][0]) - q[0], g(&r["returns"][0]["q"][1]) - q[1]];
        // coordinates in the basis (e_u, e_s)
        let a = (y[0] * es[1] - y[1] * es[0]) / det;
        let b = (eu[0] * y[1] - eu[1] * y[0]) / det;
        assert!(a.abs() < 1e-8 * (1.0 + b.abs()), "{x}: unstable coordinate {a}");
        assert!((b - g(&x["b"])).abs() < 1e-6 * (1.0 + b.abs()), "{x}: stable coordinate {b}");
    }
}
