//! Exact contact and one-box LP regression tests.
use dynacert::api::call;
use serde_json::{json, Value};

fn quartic() -> Value {
    serde_json::from_str(include_str!("data/cycle_quartic.json")).unwrap()
}

fn round(h: &str, speed: &str) -> Value {
    let radial = h.replace('s', "(x^2+y^2)");
    json!({"vars":["x","y"],"P":format!("x*({radial})-y*({speed})"),"Q":format!("y*({radial})+x*({speed})"),
        "s":"x^2+y^2","H":h,"factor":2,"levels":["1/2","3/2"],"root":1,"box":[[-2,2],[-2,2]]})
}

#[test]
fn quartic_double_with_exact_lp_margins() {
    let out = call("cycle_contact", &quartic()).unwrap();
    assert_eq!(out["outcome"], "proved", "{out}");
    assert_eq!(out["parts"]["attracting_side"], "inner");
    assert_eq!(out["parts"]["quotient"], "s + 1");
    for key in ["angular_numerator", "factor"] {
        let report = &out["parts"]["geometry"][key];
        assert_eq!(report["subdivisions"], 0);
        assert!(report["engine"].is_string());
        assert!(report["lower"].as_str().unwrap().parse::<rug::Rational>().unwrap() > 0);
    }
}

#[test]
fn negative_quotient_reverses_attraction() {
    let out = call("cycle_contact", &round("-(s-1)^2", "1")).unwrap();
    assert_eq!(out["outcome"], "proved", "{out}");
    assert_eq!(out["parts"]["attracting_side"], "outer");
}

#[test]
fn simple_triple_extra_root_and_stationary_levels_are_rejected() {
    for (h, speed) in [("s-1", "1"), ("(s-1)^3", "1"), ("(s-1)^2*(4*s-5)", "1"), ("(s-1)^2", "0"), ("0", "1")] {
        let out = call("cycle_contact", &round(h, speed)).unwrap();
        assert_eq!(out["outcome"], "not_concluded", "{h} {speed}: {out}");
    }
}

#[test]
fn exact_identity_rejects_small_errors() {
    let mut d = quartic();
    d["P"] = json!(format!("{}+1/100000000000000000000000", d["P"].as_str().unwrap()));
    let out = call("cycle_contact", &d).unwrap();
    assert_eq!(out["outcome"], "not_concluded");
    assert_eq!(out["parts"]["geometry"]["lie_identity"], false);
}

#[test]
fn nested_powers_cannot_wrap_to_a_false_lie_identity() {
    for bad in ["((x^65536)^65536)-1", "x^99999*x^2", "x^100001"] {
        let mut d = quartic();
        d["P"] = json!(format!("{}+{bad}", d["P"].as_str().unwrap()));
        assert!(call("cycle_contact", &d).unwrap_err().contains("exponent"));
    }
}

#[test]
fn invalid_geometry_or_domain_is_refused() {
    for (key, value) in [
        ("s", json!("x^2-y^2")),
        ("s", json!("x^2")),
        ("s", json!("x^2+y^2+1")),
        ("vars", json!(["x", "x"])),
        ("root", json!("3/2")),
        ("levels", json!([0, 2])),
        ("box", json!([[-1, 1], [-1, 1]])),
        ("box", json!([[2, 3], [-1, 1]])),
    ] {
        let mut d = quartic();
        d[key] = value;
        assert!(call("cycle_contact", &d).is_err(), "{d}");
    }
}
