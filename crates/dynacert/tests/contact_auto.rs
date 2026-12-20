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

fn scaled(vars: &[&str], f: &str) -> Value {
    let mut d = data(vars, f);
    d["dilations"] = json!(true);
    d
}

#[test]
fn old_missed_cusp_and_nonunit_anchors_are_recovered_on_request() {
    let mut d = scaled(&["x", "y", "z"], "4*x^6-4*x^3*y^2+y^4+z^2");
    let v = checked(&d);
    assert_eq!(v["extraction"]["method"], "scaled_laurent_families");
    assert_eq!(v["extraction"]["max_dimension"], 1);
    assert_eq!(v["h"], json!(["z", "x^3 - 1/2*y^2"]));
    assert!(v["certificate"].get("dilations").is_none());
    d["dilations"] = json!(false);
    assert_eq!(call("contact_auto", &d).unwrap()["outcome"], "not_concluded");
    let v = checked(&scaled(&["x"], "x^2-4*x+4"));
    assert_eq!(v["h"], json!(["x - 2"]));
}

#[test]
fn integer_cosets_keep_both_irrational_branches() {
    let v = checked(&scaled(&["x", "y", "z"], "x^4-4*x^2*y^2+4*y^4+z^2"));
    assert_eq!(v["h"], json!(["z", "x^2 - 2*y^2"]));
    let v = checked(&scaled(&["x"], "x^4-4*x^2+4"));
    assert_eq!(v["h"], json!(["x^2 - 2"]));
    assert_eq!(v["extraction"]["rank"], 2);
}

#[test]
fn scaled_curve_relations_include_dependent_proposals() {
    let v = checked(&scaled(&["x", "y", "z"], "x^4-4*x^2*y+4*y^2+x^2*y^2-6*x*y*z+9*z^2+x^2*z^2-4/3*x*y^2*z+4/9*y^4"));
    assert_eq!(v["h"], json!(["x*z - 2/3*y^2", "x*y - 3*z", "x^2 - 2*y"]));
    assert_eq!(v["extraction"]["rank"], 7);
    let v = checked(&scaled(
        &["a", "b", "c", "d", "e"],
        "a^4-4*a^2*b+4*b^2+9*b^4+30*b^2*c+25*c^2+49*c^4-154*c^2*d+121*d^2+169*d^4-442*d^2*e+289*e^2",
    ));
    assert_eq!(v["extraction"]["max_dimension"], 1);
    assert_eq!(v["h"].as_array().unwrap().len(), 4);
}

#[test]
fn negative_signed_ratio_and_positive_dimensional_surface() {
    let v = checked(&scaled(&["x", "y", "z"], "9*x^4*y^2+42*x^3*y*z+49*x^2*z^2+9*x^2*y^2+42*x*y*z+49*z^2"));
    assert_eq!(v["extraction"]["max_dimension"], 2);
    assert_eq!(v["h"], json!(["x*y + 7/3*z"]));
    assert_eq!(v["attempts"][1]["stage"], "affine");
}

#[test]
fn absence_of_real_families_negative_input_and_limits_fail_closed() {
    for f in ["x^4-10*x^3+37*x^2-60*x+36", "x^4+4*x^2+4", "x^2-4*x+4+x^5"] {
        let v = call("contact_auto", &scaled(&["x"], f)).unwrap();
        assert_eq!(v["outcome"], "not_concluded");
        assert_eq!(v["extraction"]["reason"], "no verified Laurent family");
        assert!(v.get("certificate").is_none());
    }
    let v = call("contact_auto", &scaled(&["x", "y", "z"], "x^4-4*x^2*y^2+4*y^4-z^2")).unwrap();
    assert_eq!(v["outcome"], "not_concluded");
    assert!(v.get("certificate").is_none());
    let v = call("contact_auto", &scaled(&["a", "b", "c", "d", "e", "f", "g", "h"], "a^2")).unwrap();
    assert_eq!(v["extraction"]["reason"], "dilation support budget");
    for invalid in [json!(0), json!("true"), json!(null), json!([1, 2])] {
        let mut d = scaled(&["x"], "x^2");
        d["dilations"] = invalid;
        assert!(call("contact_auto", &d).is_err());
    }
}
