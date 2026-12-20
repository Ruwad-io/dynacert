//! Signed weight equations are discovered from the expanded polynomial only.
use dynacert::api::call;
use serde_json::{json, Value};

fn data(vars: &[&str], f: &str) -> Value {
    json!({"vars":vars,"f":f,"equalities":[],"inequalities":[]})
}
fn checked(d: &Value) -> Value {
    let v = call("contact_auto", d).unwrap();
    assert_eq!(v["outcome"], "proved", "{v}");
    assert_eq!(v["subdivisions"], 0);
    for key in ["f", "vars", "equalities", "inequalities"] {
        assert_eq!(v["certificate"][key], d[key]);
    }
    assert_eq!(v["certificate"]["h"], v["h"]);
    let judge = call("contact_matrix", &v["certificate"]).unwrap();
    assert_eq!(judge["outcome"], "proved");
    assert_eq!(v["judge"], judge);
    v
}

#[test]
fn singular_cusp_from_an_expanded_input() {
    let mut d=data(&["x","y","z"],"x^7+x^6*y^2+2*x^6-2*x^4*y^2+2*x^4*y*z-2*x^4*z-2*x^3*y^4-4*x^3*y^2+x^2*z^2+x*y^4-2*x*y^3*z+2*x*y^2*z+x*z^2+y^6+2*y^4+2*z^2");
    d["inequalities"] = json!(["x"]);
    let v = checked(&d);
    assert_eq!(v["h"], json!(["z", "x^3 - y^2"]));
    assert_eq!(v["extraction"]["max_dimension"], 1);
    assert_eq!(v["extraction"]["relations"], 23);
    assert_eq!(v["attempts"][1]["stage"], "affine");
}

#[test]
fn twisted_cubic_and_signed_union() {
    let v = checked(&data(
        &["x", "y", "z"],
        "2*x^4-2*x^3*y+2*x^2*y^2-4*x^2*y+x^2*z^2+2*x^2*z-2*x*y^2*z+2*x*y^2-4*x*y*z+y^4+2*y^2-2*y*z+2*z^2",
    ));
    assert_eq!(v["extraction"]["rank"], 7);
    assert_eq!(v["h"], json!(["x*z - y^2", "x*y - z", "x^2 - y"]));
    let lines = checked(&data(&["x", "y", "z"], "2*z^2+2*x^4-4*x^2*y^2+2*y^4+2*x^2*z-2*y^2*z"));
    assert_eq!(lines["h"], json!(["z", "x^2 - y^2"]));
    assert_eq!(lines["extraction"]["anchors"], 5);
}

#[test]
fn negative_weights_and_higher_dimensional_families() {
    let v = checked(&data(&["x", "y"], "x^2*y^2-2*x*y+1"));
    assert_eq!(v["h"], json!(["x*y - 1"]));
    assert_eq!(v["extraction"]["example"]["weight_equations"], json!([["1", "1"]]));
    let surface = checked(&data(&["x", "y", "z"], "x^2*y^2-2*x*y*z+z^2"));
    assert_eq!(surface["extraction"]["max_dimension"], 2);
    assert_eq!(surface["h"], json!(["x*y - z"]));
}

#[test]
fn parameter_exponents_need_not_be_bounded_by_the_input_degree() {
    let v =
        checked(&data(&["a", "b", "c", "d", "e"], "a^4-2*a^2*b+b^4-2*b^2*c+b^2+c^4-2*c^2*d+c^2+d^4-2*d^2*e+d^2+e^2"));
    assert_eq!(v["extraction"]["max_dimension"], 1);
    assert_eq!(v["extraction"]["relations"], 4);
    assert_eq!(v["h"].as_array().unwrap().len(), 4);
}

#[test]
fn missed_component_and_absent_anchor_are_not_proofs() {
    let v = call("contact_auto", &data(&["x", "y", "z"], "4*x^6-4*x^3*y^2+y^4+z^2")).unwrap();
    assert_eq!(v["extraction"]["anchors"], 1);
    assert_eq!(v["h"], json!(["z", "y", "x"]));
    assert_eq!(v["outcome"], "not_concluded");
    assert!(v.get("certificate").is_none());
    let v = call("contact_auto", &data(&["x"], "(x-2)^2")).unwrap();
    assert_eq!(v["outcome"], "not_concluded");
    assert_eq!(v["extraction"]["reason"], "no signed anchor");
}

#[test]
fn limits_and_unsupported_fields_fail_closed() {
    let v = call("contact_auto", &data(&["a", "b", "c", "d", "e", "f", "g", "h"], "a^2")).unwrap();
    assert_eq!(v["outcome"], "not_concluded");
    assert_eq!(v["extraction"]["reason"], "sign pattern budget");
    for key in ["h", "matrix", "charts", "parameters", "basis", "points"] {
        let mut d = data(&["x"], "x^2");
        d[key] = json!([]);
        assert!(call("contact_auto", &d).is_err());
    }
}
