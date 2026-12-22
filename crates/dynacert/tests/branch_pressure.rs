use dynacert::api::call;
use serde_json::{json, Value};

fn request(states: Value) -> Value {
    json!({"task":"search","base":"3/2","last":3,"messages":4,"budget":1,"states":states})
}
fn replay(d: &Value, verdict: &str) -> Value {
    let r = call("branch_pressure", d).unwrap();
    assert_eq!(r["verdict"], verdict, "{r}");
    let mut v = d.clone();
    v["task"] = json!("verify");
    v["certificate"] = r["certificate"].clone();
    assert_eq!(call("branch_pressure", &v).unwrap(), r);
    v
}

#[test]
fn action_before_response() {
    // The third action must be safe against every public response.
    let mut d = request(json!([[[[[0, 8, 0]]], [[[0, 2, 4]]], [[[0, 4, 0]], [[0, 4, 0]]]]]));
    let mut v = replay(&d, "relaxed");
    v["certificate"]["upper"][2][0] = json!(0);
    assert!(call("branch_pressure", &v).is_err());
    d["states"][0][2][1][0][1] = json!(8);
    let mut w = replay(&d, "excluded");
    assert_eq!(w["certificate"]["index"], 1);
    w["certificate"]["index"] = json!(0);
    assert!(call("branch_pressure", &w).is_err());
}

#[test]
fn disconnected_and_transient() {
    let mut d = request(json!([[[[[0, 1, 0]]]], [[[[1, 8, 0]]]]]));
    let v = replay(&d, "excluded");
    assert_eq!(v["certificate"]["lower"][0], "0");
    d["states"][1][0][0][0][0] = json!(0);
    replay(&d, "relaxed");
    // A fast transient feeding a slow state cannot certify a strict obstruction.
    let mut bad = v;
    bad["states"] = d["states"].clone();
    assert!(call("branch_pressure", &bad).is_err());
}
#[test]
fn multiplicities_add_and_invalid_inputs_fail() {
    let d = request(json!([[[[[0, 3, 0], [0, 2, 0]]]]]));
    replay(&d, "excluded");
    for (key, value) in [
        ("base", json!(1)),
        ("last", json!(0)),
        ("extra", json!(0)),
        ("states", json!([[]])),
        ("states", json!([[[[[0, "1/2", 1]]]]])),
        ("states", json!([[[[[1, 1, 0]]]]])),
    ] {
        let mut bad = d.clone();
        bad[key] = value;
        assert!(call("branch_pressure", &bad).is_err());
    }
}
#[test]
fn periodic_row_weights() {
    let mut d = request(json!([[[[[1, 16, 0]]]], [[[[0, 1, 0]]]]]));
    replay(&d, "relaxed");
    d["messages"] = json!(2);
    replay(&d, "excluded");
}
