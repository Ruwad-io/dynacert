//! Non-regression of the "walls" command against the Python wall control (gp_murs.marges_tube, numpy) on the 16
//! tubes of a real Sprott G chain (dump G2_1, 9 616 nodes), exported by catalogue-cibles/m17/exporter_murs.py (research repository; the data file
//! keeps its French keys: champ, echelles, tubes[].noeuds, nom, ref).
//! Tolerances: 1e-5 relative for column scales ≥ 0.3 (both codes are floating point; the Python Hermite solve
//! loses about 2e-6, see below), 1e-3 for scale 1e-3 (det of tiny columns, ill-conditioned in both codes).
//! A 40-digit reference (mpmath, same formulas) for tube B1, scale (1, 0.3), face Um gives 3.56291050351594:
//! Rust is within 1e-9 of it, Python within 3e-6.
mod common;
use serde_json::{json, Value};

#[test]
fn walls_sprott_g_same_as_python() {
    let Some(p) = common::data_root("catalogue-cibles/m17/donnees_rust/murs_G2_1.json") else { return };
    let d: Value = serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap();
    let mut seen = 0;
    for tube in d["tubes"].as_array().unwrap() {
        let e = json!({"n": 3, "field": d["champ"], "nodes": tube["noeuds"], "scales": d["echelles"]});
        let r = dynacert::api::call("walls", &e).unwrap();
        for (k, m) in r["margins"].as_array().unwrap().iter().enumerate() {
            let tol = if d["echelles"][k][1].as_f64().unwrap() < 0.01 { 1e-3 } else { 1e-5 };
            let f = &m["faces"];
            for (w, v) in [
                ("D", &m["D"]),
                ("T", &m["T"]),
                ("Up", &f[0]["p"]),
                ("Um", &f[0]["m"]),
                ("Sp", &f[1]["p"]),
                ("Sm", &f[1]["m"]),
            ] {
                let (a, b) = (v.as_f64().unwrap(), tube["ref"][k][w].as_f64().unwrap());
                assert!((a - b).abs() <= tol * (1.0 + b.abs()), "{} scale {k} {w}: rust {a}, python {b}", tube["nom"]);
                seen += 1;
            }
            if tube["nom"] == "B1" && k == 1 {
                let um = f[0]["m"].as_f64().unwrap();
                assert!((um - 3.56291050351594).abs() < 1e-8, "B1 Um {um}");
            }
        }
    }
    assert_eq!(seen, 16 * 4 * 6);
}

#[test]
fn walls_refuses_malformed_input() {
    let e = json!({"n": 3, "field": [[[[0, 1, 0], "1"]], [[[1, 0, 0], "-1"]], [[[0, 0, 1], "-1"]]], "nodes": []});
    assert!(dynacert::api::call("walls", &e).is_err());
}

#[test]
fn walls_linear_case_proved_by_hand() {
    // u' = (1, y, −z): along γ(t) = (t, 0, 0), columns c1 = (0, a, 0) (unstable), c2 = (0, 0, a) (stable).
    // With X = γ(h s) + z1 c1 + z2 c2, ∂_s X = (h, 0, 0) and V(X) = (1, a z1, −a z2) = (1/h) ∂_s X + z1 c1 − z2 c2,
    // so W_0 = 1/h, W_1 = z1, W_2 = −z2. Faces (divided by h): Up = Um = Sp = Sm = 1/h; T = W_0 h = 1; D = h a².
    let (a, h) = (0.5, 0.1);
    let node = |t: f64| {
        json!({"t": t, "g": [[t, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
        "c": [[[0.0, a, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], [[0.0, 0.0, a], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]]})
    };
    let e = json!({"n": 3, "field": [[[[0, 0, 0], "1"]], [[[0, 1, 0], "1"]], [[[0, 0, 1], "-1"]]], "nodes": [node(0.0), node(h)]});
    let r = dynacert::api::call("walls", &e).unwrap();
    let m = &r["margins"][0];
    let g = |v: &Value| v.as_f64().unwrap();
    for (v, expected) in [
        (g(&m["faces"][0]["p"]), 1.0 / h),
        (g(&m["faces"][0]["m"]), 1.0 / h),
        (g(&m["faces"][1]["p"]), 1.0 / h),
        (g(&m["faces"][1]["m"]), 1.0 / h),
        (g(&m["T"]), 1.0),
        (g(&m["D"]), h * a * a),
    ] {
        assert!((v - expected).abs() < 1e-12, "{v} instead of {expected}");
    }
}

#[test]
fn walls_dimension_4_linear_case() {
    // u' = (1, y, −z, −2w), one unstable and two stable columns of length a: W = (1/h, z1, −z2, −2 z3).
    // Faces / h: U = 1/h; first stable column 1/h; second 2/h. T = 1, D = h a³ (LU path, n ≠ 3).
    let (a, h) = (0.5, 0.1);
    let col = |k: usize| {
        let mut v = vec![0.0; 4];
        v[k] = a;
        json!([v, vec![0.0; 4], vec![0.0; 4]])
    };
    let node = |t: f64| json!({"t": t, "g": [[t, 0.0, 0.0, 0.0], [1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0]], "c": [col(1), col(2), col(3)]});
    let field = json!([[[[0, 0, 0, 0], "1"]], [[[0, 1, 0, 0], "1"]], [[[0, 0, 1, 0], "-1"]], [[[0, 0, 0, 1], "-2"]]]);
    let r = dynacert::api::call("walls", &json!({"n": 4, "field": field, "nodes": [node(0.0), node(h)]})).unwrap();
    let m = &r["margins"][0];
    let g = |v: &Value| v.as_f64().unwrap();
    let expected = [(0, 1.0 / h), (1, 1.0 / h), (2, 2.0 / h)];
    for (j, v) in expected {
        assert_eq!(m["faces"][j]["type"], if j == 0 { "U" } else { "S" });
        for c in ["p", "m"] {
            assert!((g(&m["faces"][j][c]) - v).abs() < 1e-9, "face {j}{c}: {}", g(&m["faces"][j][c]));
        }
    }
    assert!((g(&m["T"]) - 1.0).abs() < 1e-12 && (g(&m["D"]) - h * a * a * a).abs() < 1e-12, "{m}");
}
