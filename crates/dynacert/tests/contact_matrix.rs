//! Regression and falsification tests for the contact matrix judge.
use dynacert::api::call;
use serde_json::{json, Value};

fn check(d: &Value) -> Value {
    call("contact_matrix", d).unwrap()
}

// Graph y=x^2 with x>=0. All three identities require equality cofactors.
fn graph() -> Value {
    json!({
        "vars":["x","y"], "inequalities":["x"], "equalities":["y-x^2"],
        "f":"y*(1+x)", "h":["x"], "multiplier":"1+y", "matrix":[["(1+y)*(1+x)"]],
        "identity_cofactors":["(1+y)*(1+x)"],
        "multiplier_proof":{"margin":1,"squares":[[0,1,["x"]]],"cofactors":[[[1]]]},
        "matrix_proof":{"margin":1,"squares":[[0,1,["x"]],[1,1,[1]],[1,1,["x"]]],"cofactors":[[["1+x"]]]}
    })
}

#[test]
fn graph_requires_all_three_checks() {
    let v = check(&graph());
    assert_eq!(v["outcome"], "proved", "{v}");
    for (path, part) in [
        ("/identity_cofactors/0", "identity"),
        ("/multiplier_proof/cofactors/0/0/0", "multiplier"),
        ("/matrix_proof/cofactors/0/0/0", "matrix"),
        ("/inequalities/0", "matrix"),
    ] {
        let mut d = graph();
        *d.pointer_mut(path).unwrap() = json!(0);
        let v = check(&d);
        assert_eq!(v["outcome"], "not_concluded");
        for name in ["identity", "multiplier", "matrix"] {
            assert_eq!(v["parts"][name]["ok"], name != part, "{v}");
        }
    }
}

#[test]
fn exact_decomposition_does_not_replace_sign_checks() {
    for (key, part) in [("matrix_proof", "matrix"), ("multiplier_proof", "multiplier")] {
        for (margin, weight) in [(0, 1), (-1, 2), (2, -1)] {
            let mut d = graph();
            d[key]["margin"] = json!(margin);
            d[key]["squares"].as_array_mut().unwrap().push(json!([0, weight, [1]]));
            let v = check(&d);
            assert_eq!(v["outcome"], "not_concluded");
            assert_eq!(v["parts"][part]["ok"], false);
            assert_eq!(v["parts"][part]["residuals"], json!([]));
        }
    }
}

#[test]
fn malformed_inputs_are_not_silently_truncated() {
    for (path, replacement) in [
        ("/vars", json!(["x", "x"])),
        ("/vars", json!(["x", "1"])),
        ("/h", json!([])),
        ("/matrix", json!([[1, 2], [2, 1]])),
        ("/identity_cofactors", json!([])),
        ("/multiplier_proof/cofactors", json!([])),
        ("/matrix_proof/cofactors/0", json!([[1, 0]])),
        ("/matrix_proof/squares/0", json!([0, 1, [1], 7])),
        ("/matrix_proof/squares/0/0", json!(2)),
        ("/matrix_proof/squares/0/1", json!(0.5)),
        ("/matrix_proof/squares/0/2", json!([1, 0])),
        ("/f", json!([[[1, 0], 1, 1]])),
        ("/inequalities", Value::Null),
    ] {
        let mut d = graph();
        *d.pointer_mut(path).unwrap() = replacement;
        assert!(call("contact_matrix", &d).is_err(), "{path}");
    }
}

// Three sphere equations are substituted directly here. The archived replay
// instead works on their graph to exercise nonzero matrix cofactors.
#[test]
fn three_circles_and_the_original_diagonal_error() {
    let u = "(x^2+y^2+z^2-1)";
    let v = "((x-17/10)^2+(y-9/10)^2+z^2-1)";
    let w = "((x-17/10)^2+(y+9/10)^2+z^2-1)";
    let s = format!("2*{u}+{v}+{w}");
    let h = [format!("{u}*{v}"), format!("{u}*{w}"), format!("{v}*{w}")];
    let f = format!("({})^2+({})^2+({})^2+{u}*{v}*{w}/10", h[0], h[1], h[2]);
    let mut squares = vec![
        json!([0, "6/100", [1, 0, 0]]),
        json!([0, "6/100", [0, 1, 0]]),
        json!([0, "11/100", [0, 0, 1]]),
        json!([0, "1/10", [1, 1, 0]]),
        json!([0, "1/20", [1, 0, 1]]),
        json!([0, "1/20", [0, 1, 1]]),
    ];
    for p in ["x-17/20", "y", "z"] {
        for i in 0..3 {
            let mut vector = json!([0, 0, 0]);
            vector[i] = json!(p);
            squares.push(json!([0, 4, vector]));
        }
    }
    let mut d = json!({
        "vars":["x","y","z"], "inequalities":[], "equalities":[],
        "f":f,"h":h,"multiplier":s,"identity_cofactors":[],
        "matrix":[[s,"1/10","1/20"],["1/10",s,"1/20"],["1/20","1/20",s]],
        "multiplier_proof":{"margin":"51/100","squares":[[0,4,["x-17/20"]],[0,4,["y"]],[0,4,["z"]]],"cofactors":[]},
        "matrix_proof":{"margin":"3/10","squares":squares,"cofactors":[]}
    });
    let r = check(&d);
    assert_eq!(r["outcome"], "proved", "{r}");
    d["matrix"][0][0] = json!(format!("{s}-1/20"));
    d["matrix"][2][2] = json!(format!("{s}-1/20"));
    d["matrix_proof"]["squares"][0][1] = json!("1/100");
    d["matrix_proof"]["squares"][2][1] = json!("6/100");
    let r = check(&d);
    assert_eq!(r["outcome"], "not_concluded");
    assert_eq!(r["parts"]["identity"]["ok"], false);
    assert_eq!(r["parts"]["matrix"]["ok"], true);
    assert_eq!(r["parts"]["multiplier"]["ok"], true);
    d["matrix"][2][0] = json!(0);
    assert!(call("contact_matrix", &d).is_err());
}
