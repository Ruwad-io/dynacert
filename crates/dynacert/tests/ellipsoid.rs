//! Tests of the "ellipsoid_trap" command (exact invariant ellipsoid around an attracting equilibrium).
use serde_json::json;

fn rat(v: &serde_json::Value) -> f64 {
    let s = v.as_str().unwrap();
    match s.split_once('/') {
        Some((a, b)) => a.parse::<f64>().unwrap() / b.parse::<f64>().unwrap(),
        None => s.parse().unwrap(),
    }
}

/// x' = −x + y², y' = −y: equilibrium 0, A = −I. Certified; and on sampled boundary points L_V L < 0 (independent check
/// in floating point of what the exact certificate claims).
#[test]
fn ellipsoid_planar_quadratic() {
    let d = json!({"n": 2, "field": [[[[1, 0], "-1"], [[0, 2], "1"]], [[[0, 1], "-1"]]], "center": ["0", "0"]});
    let r = dynacert::api::call("ellipsoid_trap", &d).unwrap();
    assert_eq!(r["ok"], json!(true), "{r}");
    let p: Vec<Vec<f64>> = r["region"]["P"]
        .as_array()
        .unwrap()
        .iter()
        .map(|row| row.as_array().unwrap().iter().map(rat).collect())
        .collect();
    let lv = rat(&r["region"]["level"]);
    assert!(lv > 0.0);
    for k in 0..2000 {
        let th = k as f64 * std::f64::consts::TAU / 2000.0;
        let (c, s) = (th.cos(), th.sin());
        let q = p[0][0] * c * c + 2.0 * p[0][1] * c * s + p[1][1] * s * s;
        let rr = (lv / q).sqrt();
        let (x, y) = (rr * c, rr * s);
        let v = [-x + y * y, -y];
        let lvl = 2.0 * ((p[0][0] * x + p[0][1] * y) * v[0] + (p[1][0] * x + p[1][1] * y) * v[1]);
        assert!(lvl < 0.0, "theta {th}: L_V L = {lvl}");
    }
}

/// Lorenz r = 10 around (a rational point near) C+: the bench of THEORIE-PONT §8.
#[test]
fn ellipsoid_lorenz_cplus() {
    let d = json!({"n": 3, "field": [[[[1, 0, 0], "-10"], [[0, 1, 0], "10"]],
        [[[1, 0, 0], "10"], [[0, 1, 0], "-1"], [[1, 0, 1], "-1"]], [[[1, 1, 0], "1"], [[0, 0, 1], "-8/3"]]],
        "center": ["7348469/1500000", "7348469/1500000", "9"]});
    let r = dynacert::api::call("ellipsoid_trap", &d).unwrap();
    assert_eq!(r["ok"], json!(true), "{r}");
    assert!(rat(&r["region"]["level"]) > 0.05);
}

/// Unstable equilibrium: no certificate. Cubic field: refused.
#[test]
fn ellipsoid_refusals() {
    let d = json!({"n": 2, "field": [[[[1, 0], "1"]], [[[0, 1], "-1"]]], "center": ["0", "0"]});
    assert_eq!(dynacert::api::call("ellipsoid_trap", &d).unwrap()["ok"], json!(false));
    let d = json!({"n": 2, "field": [[[[3, 0], "-1"]], [[[0, 1], "-1"]]], "center": ["0", "0"]});
    assert!(dynacert::api::call("ellipsoid_trap", &d).is_err());
}
