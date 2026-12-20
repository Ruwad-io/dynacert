//! The basis extractor proposes h. Its success is always independently
//! checkable through the original exact contact_matrix API.
use dynacert::api::call;
use serde_json::{json, Value};

fn prove(d: &Value) -> Value {
    let v = call("contact_basis", d).unwrap();
    assert_eq!(v["outcome"], "proved", "{v}");
    let cert = &v["certificate"];
    for field in ["vars", "inequalities", "equalities", "f"] {
        assert_eq!(cert[field], d[field]);
    }
    assert_eq!(cert["h"], v["h"]);
    assert_eq!(v["subdivisions"], 0);
    let replay = call("contact_matrix", cert).unwrap();
    assert_eq!(replay["outcome"], "proved");
    assert_eq!(v["judge"], replay);
    v
}

fn cusp() -> Value {
    json!({"vars":["x","y","z"],"inequalities":["x"],"equalities":[],
        "f":"2*((y^2-x^3)^2+z^2)+x*(y^2-x^3+z)^2+(y*(y^2-x^3)-x*z)^2",
        "parameters":["t"],"charts":[["t^2","t^3",0]]})
}

#[test]
fn monomial_supports_generate_the_three_axes_without_charts() {
    let result = prove(&json!({"vars":["x","y","z"],"inequalities":[],"equalities":[],
       "f":"2*x^2*y^2+3*x^2*z^2+2*y^2*z^2+2*x^2*y*z-2*x*y*z^2"}));
    assert_eq!(result["h"], json!(["y*z", "x*z", "x*y"]));
    assert_eq!(result["attempts"][0]["stage"], "constant");
}

#[test]
fn cusp_requires_crossed_directions_and_a_strict_matrix() {
    let result = prove(&cusp());
    assert_eq!(result["h"], json!(["z", "x^3 - y^2"]));
    assert_eq!(result["attempts"][0]["outcome"], "not_concluded");
    assert_eq!(result["attempts"][1]["outcome"], "proved");
    let mut bad = result["certificate"].clone();
    bad["h"][1] = json!("x^3+y^2");
    assert_eq!(call("contact_matrix", &bad).unwrap()["outcome"], "not_concluded");
}

#[test]
fn intersection_of_charts_and_nonmonic_pivots() {
    let d = json!({"vars":["x","y","z"],"inequalities":[],"equalities":[],
        "f":"2*z^2+2*x^4-4*x^2*y^2+2*y^4+2*x^2*z-2*y^2*z",
        "parameters":["t"],"charts":[["2*t","2*t",0],["3*t","-3*t",0]]});
    let v = prove(&d);
    assert_eq!(v["h"], json!(["z", "x^2 - y^2"]));
    assert_eq!(v["extraction"]["monomials"], 10);
}

#[test]
fn the_twisted_cubic_has_three_quadratic_relations() {
    let v = prove(&json!({"vars":["x","y","z"],"inequalities":[],"equalities":[],
        "f":"(x^2-y)^2+(x*y-z)^2+(y^2-x*z)^2+(x^2-y+z-x*y)^2",
        "parameters":["t"],"charts":[["t","t^2","t^3"]]}));
    assert_eq!(v["extraction"]["rank"], 7);
    assert_eq!(v["extraction"]["relations"], 3);
    assert_eq!(v["h"].as_array().unwrap().len(), 3);
}

#[test]
fn charts_must_vanish_and_the_judge_must_find_all_zeros() {
    let mut d = json!({"vars":["x","y"],"inequalities":[],"equalities":[],
        "f":"x^2*y^2","parameters":["t"],"charts":[["t",0]]});
    let v = call("contact_basis", &d).unwrap();
    assert_eq!(v["h"], json!(["y"]));
    assert_eq!(v["outcome"], "not_concluded");
    assert!(v.get("certificate").is_none());
    d["charts"] = json!([["t", 1]]);
    let v = call("contact_basis", &d).unwrap();
    assert_eq!(v["extraction"]["chart"], 0);
    assert_eq!(v["outcome"], "not_concluded");
    assert!(v.get("attempts").is_none());
    d["charts"] = json!([["t", 0], [0, "t"]]);
    assert_eq!(prove(&d)["h"], json!(["x*y"]));
}

#[test]
fn no_false_positive_at_higher_order_or_budget_limits() {
    for f in ["x^4", "0"] {
        let v = call("contact_basis", &json!({"vars":["x"],"inequalities":[],"equalities":[],"f":f})).unwrap();
        assert_eq!(v["outcome"], "not_concluded");
        assert!(v.get("certificate").is_none());
    }
    let mut d = cusp();
    d["f"] = json!("z^40");
    let v = call("contact_basis", &d).unwrap();
    assert_eq!(v["extraction"]["reason"], "chart monomial budget");
    assert_eq!(v["outcome"], "not_concluded");
}

#[test]
fn malformed_inputs_are_not_reinterpreted_as_other_searches() {
    for (field, val) in [
        ("vars", json!(["x", "y", "y"])),
        ("charts", json!([])),
        ("charts", json!([["t", 0]])),
        ("parameters", json!(["t", "t"])),
        ("h", json!(["z"])),
        ("basis", json!([])),
        ("multiplier", json!(1)),
    ] {
        let mut d = cusp();
        d[field] = val;
        assert!(call("contact_basis", &d).is_err(), "{d}");
    }
    let mut d = cusp();
    d.as_object_mut().unwrap().remove("charts");
    assert!(call("contact_basis", &d).is_err());
}
