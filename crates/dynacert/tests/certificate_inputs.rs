//! Public API regressions. Malformed certificates return Err instead of a panic or an empty success.
use dynacert::api::call;
use serde_json::{json, Value};

#[test]
fn invalid_affine_polynomials_are_refused() {
    for name in ["dulac", "staircase"] {
        for p in [json!([[[0], [1]]]), json!([[[0, 0], [1, 1]]]), json!([[[0, 0, 0], [1]]])] {
            let input = json!({"m":0,"box":[],"P":p,"Q":[],"V":[],"kappa":1,"R0":1,"hole_radius":"1/2"});
            assert!(call(name, &input).unwrap_err().contains("polynomial"));
        }
    }
    assert!(call("staircase", &json!({"m":1,"box":[]})).unwrap_err().contains("dimension"));
}

#[test]
fn empty_slices_are_refused() {
    assert!(call("slice", &json!({"n":0,"field":[],"slices":[]})).is_err());
    assert!(call("slice", &json!({"n":2,"field":[[],[]],"slices":[]})).is_err());
}

fn triangle() -> Value {
    json!({"mode":"exact","n":2,"p":2,"den":"1","PI":[[0,0],[1,0],[0,1]],"idx":[[0,0],[1,0],[0,1]],
    "N32":[0,32],"simp":[[0,1,2]],"cell0":[0],"terms":[[[[0,0],"1"]],[[[0,0],"1"]]],
    "faces":[{"Q":0,"j":0,"sign":1,"eps":1,"K":1,"d":1,"nodes":[0],"centers_2p10":[[0,0]],
    "log2S":[0],"monomials":[[0,1]],"coef":[1]}],
    "tasks":{"global":true,"faces":[{"name":"top","zone":[0],"inter":[],"fac":[[[1,2],0]]}]}})
}

#[test]
fn simplex_exact_and_interval_keep_the_same_geometry() {
    let mut d = triangle();
    for mode in ["exact", "interval"] {
        d["mode"] = json!(mode);
        let r = call("verify", &d).unwrap();
        assert_eq!(r["global"]["positives"], 1);
        assert_eq!(r["global"]["defects"], 0);
        if mode == "exact" {
            assert_eq!(r["faces"]["top"]["L"], "1/1");
        }
    }
}

#[test]
fn invalid_simplex_data_are_refused() {
    assert!(call("verify", &json!({"mode":"exact"})).is_err());
    for (path, bad) in [
        ("/den", json!("0")),
        ("/idx/0", json!([])),
        ("/PI/2", json!([1, 0])),
        ("/terms/0/0/1", json!("?")),
        ("/simp/0", json!([0, 2])),
        ("/cell0", json!([])),
        ("/faces/0/K", json!(-1)),
        ("/tasks/faces/0/zone", json!([])),
        ("/tasks/faces/0/zone", json!([3])),
        ("/tasks/faces/0/fac", json!([[[0, 9], 0]])),
        ("/tasks/global", json!("yes")),
    ] {
        let mut d = triangle();
        *d.pointer_mut(path).unwrap() = bad;
        assert!(call("verify", &d).is_err(), "{path}");
    }
}
