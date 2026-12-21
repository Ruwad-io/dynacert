//! Exact sign, zero sets and counterexamples without subdivision.
mod common;
use dynacert::api::call;
use serde_json::{json, Value};

fn input(vars: &[&str], f: &str) -> Value {
    json!({"vars":vars,"f":f,"equalities":[],"inequalities":[],"completion":true})
}

fn replay(d: &Value, expected: &str) -> Value {
    let r = call("contact_auto", d).unwrap();
    assert_eq!(r["outcome"], expected, "{d} -> {r}");
    assert_eq!(r["subdivisions"], 0);
    if expected == "proved" {
        let cmd = r["judge_command"].as_str().unwrap();
        let v = call(cmd, &r["certificate"]).unwrap();
        assert_eq!(v, r["judge"]);
        assert_eq!(v["outcome"], "proved");
        if cmd == "contact_matrix" {
            assert_eq!(r["h"], r["certificate"]["h"]);
        } else {
            assert_eq!(r["h"], v["h"]);
        }
    } else if expected == "refuted" {
        let v = call("contact_auto", &r["counterexample"]).unwrap();
        assert_eq!(v["outcome"], "refuted");
        assert_eq!(v["judge"], r["judge"]);
    } else {
        assert!(r.get("certificate").is_none() && r.get("counterexample").is_none());
    }
    r
}

#[test]
fn multiplicities_and_signed_leading_coefficients() {
    let r = replay(&input(&["x"], "x^4-10*x^3+37*x^2-60*x+36"), "proved");
    assert_eq!(r["h"], json!(["x^2 - 5*x + 6"]));
    let r = replay(&input(&["x"], "3*x^4*(x+3)^6*(x^2+2)"), "proved");
    assert_eq!(r["extraction"]["factorization"]["cofactor"], "3*t^2 + 6");
    for p in ["-3", "-x^4", "x^5", "x^3*(x+1)^2", "(x^2-2)^3", "(x-2)*(x-3)"] {
        replay(&input(&["x"], p), "refuted");
    }
    for p in ["0", "3", "(x^2+1)^2", "(x^2-2)^6", "x^4*(x-3)^8"] {
        replay(&input(&["x"], p), "proved");
    }
}

#[test]
fn open_endpoints_and_nonempty_intervals() {
    let mut d = input(&["x"], "x*(1-x)");
    d["inequalities"] = json!(["2*x", "1-x", "3-x"]);
    let r = replay(&d, "proved");
    assert_eq!(r["judge"]["parts"]["sign"]["odd_roots_interior"], 0);
    let mut forged = r["certificate"].clone();
    forged["inequalities"] = json!(["x"]);
    assert_eq!(call("contact_auto", &forged).unwrap()["outcome"], "not_concluded");
    d["inequalities"] = json!(["x+1", "1-x"]);
    replay(&d, "refuted");
    d["inequalities"] = json!(["x-1", "1-x"]);
    replay(&d, "proved");
    d["inequalities"] = json!(["x-2", "1-x"]);
    replay(&d, "not_concluded");
}

#[test]
fn every_small_multiplicity_pattern_respects_the_domain() {
    for i in 1..=4 {
        for j in 1..=4 {
            for k in 1..=4 {
                let p = format!("(x+1)^{i}*x^{j}*(1-x)^{k}");
                let mut d = input(&["x"], &p);
                d["inequalities"] = json!(["1+x", "1-x"]);
                replay(&d, if j % 2 == 0 { "proved" } else { "refuted" });
                d["inequalities"] = json!(["x", "1-x"]);
                replay(&d, "proved");
            }
        }
    }
}

#[test]
fn lifted_curve_and_domain_mutations() {
    let mut d = input(&["x", "y"], "(x-y^2)^2+(y-3)^2-1/100");
    d["equalities"] = json!(["x-y^2"]);
    let r = replay(&d, "refuted");
    assert_eq!(r["judge"]["negative_curve"], json!(["t^2", "t"]));
    let mut cert = r["counterexample"].clone();
    cert["negative_curve"] = json!(["1", "t"]);
    assert_eq!(call("contact_auto", &cert).unwrap()["outcome"], "not_concluded");
    cert = r["counterexample"].clone();
    cert["inequalities"] = json!(["-y"]);
    assert_eq!(call("contact_auto", &cert).unwrap()["outcome"], "not_concluded");
    d["inequalities"] = json!(["-y"]);
    let mut proof = replay(&d, "proved")["certificate"].clone();
    proof["inequalities"] = json!([]);
    let v = call("contact_matrix", &proof).unwrap();
    assert_eq!(v["parts"]["identity"]["ok"], true);
    assert_eq!(v["parts"]["matrix"]["profiles"][0]["nonnegative"], false);
    assert_eq!(v["outcome"], "not_concluded");
}

#[test]
fn nonlinear_profile_and_malformed_terms() {
    let d = input(&["x", "y"], "(x^2+y^2-1)^2*(1+(x^2+y^2)^2)");
    let r = replay(&d, "proved");
    assert_eq!(r["h"], json!(["x^2 + y^2 - 1"]));
    let mut cert = r["certificate"].clone();
    cert["matrix_proof"]["profiles"][0][2] = json!("x");
    assert_eq!(call("contact_matrix", &cert).unwrap()["outcome"], "not_concluded");
    cert["matrix_proof"]["profiles"][0][0] = json!(1);
    assert!(call("contact_matrix", &cert).is_err());
}

#[test]
fn signed_circuit_equality_and_wrong_weights() {
    let r = replay(&input(&["x", "y"], "x^2+y^2-2*x*y"), "proved");
    assert_eq!(r["judge"]["parts"]["tight"], true);
    assert_eq!(r["h"], json!(["-2*x*y + 2*y^2", "2*x^2 - 2*x*y"]));
    let mut cert = r["certificate"].clone();
    for weights in [json!(["1/3", "2/3"]), json!([0, 1]), json!([1, 1])] {
        cert["completion_proof"]["circuit_weights"] = weights;
        assert_eq!(call("contact_auto", &cert).unwrap()["outcome"], "not_concluded");
    }
    let mut cert = r["certificate"].clone();
    cert["f"] = json!("x^2+y^2-3*x*y");
    assert_eq!(call("contact_auto", &cert).unwrap()["outcome"], "not_concluded");
    replay(&input(&["x", "y"], "x^2+y^2-3*x*y"), "refuted");
    let v = replay(&input(&["x", "y"], "1+x^4*y^2+x^2*y^4-2*x^2*y^2"), "proved");
    assert_eq!(v["judge"]["parts"]["tight"], false);
}

#[test]
fn budgets_and_selectors_are_checked() {
    replay(&input(&["x"], "x^66"), "not_concluded");
    for (name, value) in [
        ("dilations", json!(true)),
        ("completion", json!(0)),
        ("negative_curve", json!(["0"])),
        ("completion_proof", json!({})),
    ] {
        let mut d = input(&["x"], "x^2");
        d[name] = value;
        assert!(call("contact_auto", &d).is_err());
    }
}

#[test]
fn replay_archived_examples() {
    let Some(dir) = common::data_root("g-contact-profils") else { return };
    let read = |path| serde_json::from_slice::<Value>(&std::fs::read(path).unwrap()).unwrap();
    let cases = [
        "racines",
        "negatif",
        "chaine",
        "courbe",
        "cercle",
        "oblique",
        "produit",
        "triple",
        "poids",
        "motzkin",
        "contraint",
        "centre",
        "local",
        "rationnel",
        "bord",
        "fenetre",
        "signe",
        "strict",
        "exces",
        "combine",
        "croisement",
        "translation",
        "conjugue",
        "sextique",
        "determinant",
        "sphere",
        "refus",
    ];
    for name in cases {
        let f = format!("{name}.json");
        let d = read(dir.join(&f));
        let expected = match name {
            "negatif" | "triple" | "courbe" | "local" | "fenetre" | "exces" => "refuted",
            "refus" => "not_concluded",
            _ => "proved",
        };
        assert_eq!(replay(&d, expected), read(dir.join("rust").join(f)));
    }
    let manual = read(dir.join("manuel/refus.json"));
    let refused = read(dir.join("refus.json"));
    for key in ["f", "vars", "inequalities", "equalities"] {
        assert_eq!(manual[key], refused[key]);
    }
    let judge = call("contact_matrix", &manual).unwrap();
    assert_eq!(judge["outcome"], "proved");
    assert_eq!(judge, read(dir.join("manuel/juge.json")));
}

#[test]
fn shared_variables_and_algebraic_section() {
    for (p, equation) in [("(x^2+y^2-25)^2+(x+y-5)^2", "x^2 + y^2 - 25"), ("(x^2+y^2-2)^2+y^2", "x^2 + y^2 - 2")] {
        let r = replay(&input(&["x", "y"], p), "proved");
        assert_eq!(r["h"][0], equation);
        let mut cert = r["certificate"].clone();
        cert["h"][0] = json!("x^2+y^2");
        assert_eq!(call("contact_matrix", &cert).unwrap()["outcome"], "not_concluded");
    }
    let section = replay(&input(&["x", "y"], "(x^2+y^2-3)^2+(x-y)^2"), "proved");
    assert_eq!(section["extraction"]["shifts"][0]["source"], "section");
    for b in 1..=7 {
        let p = format!("(x^2+y^2-25)^2+(x+y-{b})^2");
        let v = replay(&input(&["x", "y"], &p), "proved");
        assert_eq!(v["h"][0], "x^2 + y^2 - 25");
    }
    let v = replay(&input(&["x", "y"], "(x^3+y^3-9)^2+(x+y-3)^2"), "proved");
    assert_eq!(v["extraction"]["shifts"][0]["source"], "coefficient");
    replay(&input(&["x", "y"], "(x^2+y^2-25)^2+(x*y-12)^2"), "not_concluded");
}
