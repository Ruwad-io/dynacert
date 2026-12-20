//! Tests of the "tubes" command (floating-point tube construction, not a proof).
mod common;
use serde_json::{json, Value};

/// x' = 1, y' = a y, z' = −b z, tube along γ(t) = (t, 0, 0) from the section {x = 0}, entry direction e_y.
/// Proved by hand: the tangent vector e_y is transported to e^{a t} e_y, it is already transverse to V = e_x
/// (no correction along V), so the unstable column is c1(t) = ρ e^{(a − η) t} e_y and Λ_u = e^{a T}.
#[test]
fn tubes_linear_case_proved_by_hand() {
    let (a, eta, rho, tt): (f64, f64, f64, f64) = (0.5, 0.125, 1e-2, 2.0);
    let d = json!({"n": 3, "field": [[[[0, 0, 0], "1"]], [[[0, 1, 0], "1/2"]], [[[0, 0, 1], "-1"]]], "i": 0,
        "x0": [0.0, 0.0, 0.0], "e_u": [0.0, 1.0, 0.0], "T": tt, "eta": eta, "rho": rho, "b0": 1e-3, "h": 0.1});
    let r = dynacert::api::call("tubes", &d).unwrap();
    let g = |v: &Value| v.as_f64().unwrap();
    assert!((g(&r["info"]["lambda_u"]) - (a * tt).exp()).abs() < 1e-12, "{}", r["info"]);
    let nodes = r["nodes"].as_array().unwrap();
    assert_eq!(nodes.len(), 21);
    for x in nodes {
        let t = g(&x["t"]);
        assert!((g(&x["g"][0][0]) - t).abs() < 1e-13 && g(&x["g"][0][1]).abs() < 1e-15, "{x}");
        let c1 = &x["c"][0][0];
        assert!(g(&c1[0]).abs() < 1e-15 && g(&c1[2]).abs() < 1e-15, "{x}");
        assert!((g(&c1[1]) - rho * ((a - eta) * t).exp()).abs() < 1e-12, "t = {t}: {c1}");
        // the stable column is e_z up to the rest of a generic start vector: it is transported backward over
        // 4T, which shrinks its e_y part by e^{−(a + b) 4T} = e^{−12} relative to its e_z part
        let c2 = &x["c"][1][0];
        let bound = 1e-5 * g(&c2[2]).abs();
        assert!(g(&c2[0]).abs() < 1e-15 && g(&c2[1]).abs() < bound && g(&c2[2]).abs() > 0.0, "{x}");
    }
    // its walls are those of a well-built tube: every margin positive
    let w = dynacert::api::call("walls", &json!({"n": 3, "field": d["field"], "nodes": r["nodes"]})).unwrap();
    let m = &w["margins"][0];
    for v in [&m["D"], &m["T"], &m["faces"][0]["p"], &m["faces"][0]["m"], &m["faces"][1]["p"], &m["faces"][1]["m"]] {
        assert!(g(v) > 0.0, "{m}");
    }
}

#[test]
fn tubes_refuses_malformed_input() {
    let d = json!({"n": 3, "field": [[[[0, 0, 0], "1"]], [[[0, 1, 0], "1"]], [[[0, 0, 1], "-1"]]], "i": 0,
        "x0": [0.0, 0.0, 0.0], "e_u": [0.0, 1.0, 0.0], "T": 1.0, "eta": 0.1, "rho": 1e-2, "b0": 1e-3, "h": 2.0});
    assert!(dynacert::api::call("tubes", &d).is_err());
    let mut d2 = d.clone();
    d2["h"] = json!(0.1);
    d2["n"] = json!(4);
    assert!(dynacert::api::call("tubes", &d2).is_err());
}

/// Non-regression against the Python research code (tubes2s.tube2, scipy solve_ivp) on one tube of Sprott B
/// (period-1 saddle, 601 nodes): core curve within 1e-10, columns within 1e-7 of their size, Λ_u within 1e-9.
/// The data file keeps its French keys.
#[test]
fn tubes_sprott_b_same_as_python() {
    let Some(p) = common::data_root("catalogue-cibles/m17/donnees_rust/tube2_B.json") else { return };
    let d: Value = serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap();
    let e = json!({"n": 3, "field": d["champ"], "i": d["i"], "x0": d["x0"], "e_u": d["eu3"], "T": d["T"], "eta": d["eta"],
        "rho": d["rho"], "b0": d["b0"], "h": d["h"]});
    let r = dynacert::api::call("tubes", &e).unwrap();
    let g = |v: &Value| v.as_f64().unwrap();
    for (k, rel) in [("Lambda_u", "lambda_u"), ("b_fin_rel", "b_end_rel"), ("b_max_rel", "b_max_rel")] {
        let (a, b) = (g(&r["info"][rel]), g(&d["info"][k]));
        assert!((a - b).abs() < 1e-9 * b.abs(), "{k}: {a} {b}");
    }
    let (a, b) = (r["nodes"].as_array().unwrap(), d["noeuds"].as_array().unwrap());
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(b) {
        for c in 0..3 {
            assert!((g(&x["g"][0][c]) - g(&y["g"][0][c])).abs() < 1e-10 * (1.0 + g(&y["g"][0][c]).abs()));
            for j in 0..2 {
                let size = (0..3).map(|q| g(&y["C"][j][0][q]).abs()).fold(0.0, f64::max);
                assert!((g(&x["c"][j][0][c]) - g(&y["C"][j][0][c])).abs() < 1e-7 * size, "{x} {y}");
            }
        }
    }
}
