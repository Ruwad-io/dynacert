//! Toric Dulac certificates (THEORIE-DT): class 𝒯₁ = {a log x + b log y + μx + νy}, SAGE search,
//! exact AM-GM judge, pseudo-moments when no certificate exists.
//! Examples (in tests only, never in the tool):
//! 1. a proved case: the planar field of Boros–Banaji–Hofbauer's §6 example, robust certificate;
//! 2. a refused case: a Hopf network at its Hopf value λ* = 1, where the dual returns the Dirac
//!    measure at the equilibrium (THEORIE-DT DT-3(c)); and an input refused;
//! 3. non-regression: the 84 residual networks of the Banaji question (external data), where the
//!    exact polynomial P_θ must equal the second judge's (sympy) for the certificate of THEORIE.md §2,
//!    and the SAGE search must conclude at λ = 1/10, 1, 10.
mod common;

use dynacert::api;
use serde_json::{json, Value};

fn search(f1: Value, f2: Value) -> Value {
    api::call("toric_dulac", &json!({"field": {"f1": f1, "f2": f2}, "degree": 1, "mode": "search"})).unwrap()
}

#[test]
fn proved_bbh_example_robust_and_rejudged() {
    let f1 = json!([[2, 0, "1"], [1, 1, "-1"], [0, 1, "1"]]);
    let f2 = json!([[2, 0, "2"], [1, 1, "-1"]]);
    let out = search(f1.clone(), f2.clone());
    assert_eq!(out["verdict"], "robust", "{out}");
    assert_eq!(out["sign"], "-");
    assert!(out["margin"].as_f64().unwrap() > 0.05);
    // the exact certificate, given back to the judge alone, gives the same verdict
    let again = api::call(
        "toric_dulac",
        &json!({"field": {"f1": f1, "f2": f2}, "mode": "judge", "sign": "-",
                "theta": out["theta"], "circuits": out["circuits"]}),
    )
    .unwrap();
    assert_eq!(again["verdict"], "robust", "{again}");
}

/// f1 = x² − λxy, f2 = x² − y: equilibrium (1/λ, 1/λ²), trace zero at λ* = 1 (Hopf).
fn hopf(lambda: &str) -> Value {
    search(json!([[2, 0, "1"], [1, 1, format!("-{lambda}")]]), json!([[2, 0, "1"], [0, 1, "-1"]]))
}

#[test]
fn refused_at_hopf_value_dual_is_dirac_at_equilibrium() {
    let out = hopf("1");
    assert_eq!(out["verdict"], "not_concluded", "{out}");
    assert!(out["margin"].as_f64().unwrap() < 1e-6);
    // equilibrium (1, 1): m(p) = (p^α / σ_S(p))_α is uniform over the 6 monomials of the support
    let pm = out["pseudo_moments"].as_array().expect("pseudo-moments");
    assert_eq!(pm.len(), 6);
    for e in pm {
        let y = e[2].as_f64().unwrap();
        assert!((y - 1.0 / 6.0).abs() < 1e-4, "pseudo-moment {e} ≠ 1/6");
    }
}

#[test]
fn proved_past_hopf_value() {
    let out = hopf("2");
    assert_eq!(out["verdict"], "robust", "{out}");
}

#[test]
fn input_refused() {
    assert!(api::call("toric_dulac", &json!({"degree": 1})).is_err());
    let bad = json!({"field": {"f1": [[2, 0, "1"]], "f2": [[0, 1, "-1"]]}, "mode": "polynomial", "theta": ["1"]});
    assert!(api::call("toric_dulac", &bad).is_err());
    let bad_mode = json!({"field": {"f1": [[2, 0, "1"]], "f2": [[0, 1, "-1"]]}, "mode": "guess"});
    assert!(api::call("toric_dulac", &bad_mode).is_err());
}

fn as_set(p: &Value) -> std::collections::BTreeMap<(u64, u64), rug::Rational> {
    p.as_array()
        .unwrap()
        .iter()
        .map(|t| ((t[0].as_u64().unwrap(), t[1].as_u64().unwrap()), t[2].as_str().unwrap().parse().unwrap()))
        .filter(|(_, c): &(_, rug::Rational)| *c != 0)
        .collect()
}

/// External data: `banaji-cycle/sorties/comparaison_rust.json`, written by
/// `banaji-cycle/code/export_comparaison_rust.py` (84 networks × 3 values of λ).
#[test]
fn residual_networks_match_second_judge() {
    let Some(path) = common::data_root("banaji-cycle/sorties/comparaison_rust.json") else { return };
    let data: Vec<Value> = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    assert_eq!(data.len(), 252);
    let (mut same_p, mut skipped, mut concluded) = (0, 0, 0);
    let mut open = vec![];
    for e in &data {
        if e.get("skip").is_some() {
            skipped += 1;
            continue;
        }
        let p =
            api::call("toric_dulac", &json!({"field": e["field"], "mode": "polynomial", "theta": e["theta"]})).unwrap();
        assert_eq!(as_set(&p["polynomial"]), as_set(&e["P"]), "P differs for {}", e["g"]);
        same_p += 1;
        let s = api::call("toric_dulac", &json!({"field": e["field"], "mode": "search"})).unwrap();
        if s["verdict"] == "not_concluded" {
            open.push(format!("case {} g {} λ {}: {}", e["case"], e["g"], e["lambda"], s["reason"]));
        } else {
            concluded += 1;
        }
    }
    eprintln!("P identical: {same_p}, skipped (θ irrational): {skipped}, search concluded: {concluded}");
    for o in &open {
        eprintln!("not concluded: {o}");
    }
    assert_eq!(same_p + skipped, 252);
    assert!(open.is_empty(), "{} not concluded", open.len());
}

// ---------------------------------------------------------------- Dulac–Cherkas mode (THEORIE-CHERKAS)

fn cherkas(extra: Value) -> Result<Value, String> {
    let mut d = json!({"mode": "cherkas",
        "field": {"f1": [[2, 0, "6/5"], [1, 1, "-6/5"]], "f2": [[2, 0, "1"], [0, 1, "-1"]]},
        "kappa": "-1/2", "support": [[0, 1], [2, 1]], "gamma": [1, 1]});
    for (k, v) in extra.as_object().unwrap() {
        d[k] = v.clone();
    }
    dynacert::api::call("toric_dulac", &d)
}

#[test]
fn cherkas_parts_match_the_formula() {
    use dynacert::toric_dulac::{cherkas_parts, Field};
    use rug::Rational;
    // f = (x², −y): div = 2x − 1; V = x y: xy·M = xy (y·x² ... ) computed by hand:
    // M_{(1,1)} = z^{(1,1)} (1·f1/x + 1·f2/y + κ div) = xy (x − 1 + κ(2x − 1)); times xy.
    let f = Field {
        f1: dynacert::dulac::PolyXQ::from_affine(0, &[((2, 0), vec![Rational::from(1)])]),
        f2: dynacert::dulac::PolyXQ::from_affine(0, &[((0, 1), vec![Rational::from(-1)])]),
    };
    let kappa = Rational::from((-1, 2));
    let (psi, ls, shift) = cherkas_parts(&f, &kappa, &[(1, 1)], None, 1);
    assert!(psi.is_empty());
    assert_eq!(shift, (0, 0));
    // xy·xy·(x − 1 + κ(2x − 1)) = x²y²((1 + 2κ) x − (1 + κ)) = 0·x³y² − (1/2) x²y²
    let l = &ls[0];
    assert_eq!(l.get(&(3, 2)), None);
    assert_eq!(l.get(&(2, 2)), Some(&Rational::from((-1, 2))));
    // the same V written on the lattice (1/2)Z² gives the same polynomial in (x^{1/2}, y^{1/2})
    let (_, ls2, _) = cherkas_parts(&f, &kappa, &[(2, 2)], None, 2);
    assert_eq!(ls2[0].get(&(4, 4)), Some(&Rational::from((-1, 2))));
}

#[test]
fn cherkas_mode_runs_and_refuses_bad_input() {
    let out = cherkas(json!({})).expect("cherkas mode runs");
    assert_eq!(out["class"], "log_convex");
    assert!(out["verdict"].is_string());
    assert!(cherkas(json!({"gamma": [0, 1]})).is_err(), "gamma in the support is refused");
    assert!(cherkas(json!({"kappa": "0"})).is_err(), "kappa = 0 is refused");
    assert!(cherkas(json!({"class": "log_convex", "gamma": null})).is_err());
}
