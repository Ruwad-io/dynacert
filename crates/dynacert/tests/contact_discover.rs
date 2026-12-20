//! Discovery is untrusted. Every success must survive a fresh API replay.
use dynacert::api::call;
use serde_json::{json, Value};

fn prove(d: &Value) -> Value {
    let v = call("contact_discover", d).unwrap();
    assert_eq!(v["outcome"], "proved", "{v}");
    let cert = &v["certificate"];
    for field in ["vars", "inequalities", "equalities", "h", "f", "matrix", "multiplier"] {
        if let Some(original) = d.get(field) {
            assert_eq!(original, &cert[field]);
        }
    }
    let fresh = call("contact_matrix", cert).unwrap();
    assert_eq!(fresh, v["judge"]);
    assert_eq!(fresh["outcome"], "proved");
    cert.clone()
}

fn refuse(d: &Value) {
    let v = call("contact_discover", d).unwrap();
    assert_eq!(v["outcome"], "not_concluded", "{v}");
    assert!(v.get("certificate").is_none());
}

fn cusp() -> Value {
    json!({"vars":["x","y","z"],"inequalities":["x"],"equalities":[],
        "h":["y^2-x^3","z"],"multiplier":1,
        "f":"2*((y^2-x^3)^2+z^2)+x*(y^2-x^3+z)^2+(y*(y^2-x^3)-x*z)^2",
        "basis":[[0,1],[1,1]],"vectors":[[0,["y","-x"]]]})
}

#[test]
fn singular_contact_and_extra_zeros() {
    let mut d = cusp();
    let mut cert = prove(&d);
    cert["matrix_proof"]["margin"] = json!(0);
    assert_eq!(call("contact_matrix", &cert).unwrap()["outcome"], "not_concluded");
    d["f"] = json!("x*(y^2-x^3)^2+z^2");
    refuse(&d);
}

#[test]
fn fixed_graph_requires_all_cofactors() {
    let d = json!({"vars":["x","y"],"equalities":["y-x^2"],"inequalities":[],
        "h":["x"],"f":"y","multiplier":"1+y","matrix":[["1+y"]],
        "identity_cofactors":["1+y"],"multiplier_cofactors":[[[1]]],
        "matrix_cofactors":[[[1]]],"basis":[[0,"x"]]});
    prove(&d);
    for field in ["identity_cofactors", "multiplier_cofactors", "matrix_cofactors"] {
        let mut bad = d.clone();
        bad[field] = if field == "identity_cofactors" { json!([0]) } else { json!([[[0]]]) };
        refuse(&bad);
    }
}

#[test]
fn synthesize_multiplier_and_matrix_or_only_one_of_them() {
    let mut d = json!({"vars":["x"],"equalities":[],"inequalities":[],
        "h":["x"],"f":"x^2","basis":[[0,"x"]],"matrix":[["1+x^2"]]});
    let cert = prove(&d);
    assert_ne!(cert["multiplier"], json!("1"));
    d.as_object_mut().unwrap().remove("matrix");
    d["f"] = json!("(1+x^2)*x^2");
    prove(&d);
    d["multiplier"] = json!(1);
    d["basis"] = json!([]);
    refuse(&d);
    d["basis"] = json!([[0, "x"]]);
    prove(&d);
}

#[test]
fn tiny_constant_error_and_zero_matrix_margin_must_fail() {
    let mut d = json!({"vars":["x"],"inequalities":[],"equalities":[],
        "h":["x"],"f":"x^2","multiplier":1,"basis":[[0,1],[0,"x"]]});
    prove(&d);
    d["f"] = json!("x^2+1/10000000000000000000000000000000000000000");
    refuse(&d);
    d["f"] = json!("x^4");
    refuse(&d);
    d["f"] = json!("x^2");
    d["matrix"] = json!([["1+1/10000000000000000000000000"]]);
    refuse(&d);
}

#[test]
fn malformed_dictionary_or_requested_target_is_an_error() {
    for (field, data) in [
        ("vectors", json!([[0, ["x"]]])),
        ("basis", json!([[0, "x", "y"]])),
        ("basis", json!([[2, 1]])),
        ("matrix", json!([[1, 2], [0, 1]])),
        ("matriix", json!([[1, 0], [0, 1]])),
        ("multiplier_proof", json!({})),
        ("multiplier", Value::Null),
        ("matrix_cofactors", json!([[[1]]])),
    ] {
        let mut d = cusp();
        d[field] = data;
        assert!(call("contact_discover", &d).is_err(), "{d}");
    }
}
