use dynacert::api::call;
use serde_json::{json, Value};

fn run(d: &Value) -> Result<Value, String> {
    call("record_tail", d)
}
fn req(kind: &str, a: Value) -> Value {
    json!({"model":kind,"actions":a,"steps":2,"task":"search"})
}
fn test(d: &Value) -> Value {
    let r = run(d).unwrap();
    let mut v = d.clone();
    v["task"] = json!("verify");
    v["certificate"] = r["certificate"].clone();
    assert_eq!(run(&v).unwrap(), r);
    r
}
fn read() -> Value {
    json!([[[1, 0], [0, 0]], [[0, 0], [0, 1]]])
}
fn idle() -> Value {
    json!([[[0, 1], [1, 0]]])
}
fn weak() -> Value {
    json!([[["3/5", 0], [0, "4/5"]], [["4/5", 0], [0, "3/5"]]])
}

#[test]
fn feedback_order_and_delay() {
    for model in ["classical", "qubit"] {
        let r = test(&req(model, json!([idle(), read()])));
        assert_eq!(r["verdict"], "delay");
        assert_eq!(r["tv_squared_lower"], "1/16");
        let s = test(&req(model, json!([idle()])));
        assert_eq!(s["verdict"], "independent");
        let mut d = req(model, json!([read()]));
        assert_eq!(test(&d)["tv_squared_upper"], "0");
        d["steps"] = json!(0);
        assert_eq!(test(&d)["tv_squared_upper"], "1/4");
    }
}
#[test]
fn same_output_statistics() {
    let classical = json!([[["9/25", 0], [0, "16/25"]], [["16/25", 0], [0, "9/25"]]]);
    for d in [req("classical", json!([classical])), req("qubit", json!([weak()]))] {
        let r = test(&d);
        assert_eq!(r["verdict"], "decay");
        assert_eq!(r["rate_squared"], "576/625");
        assert_eq!(r["tv_squared_upper"], "82944/390625");
    }
}
#[test]
fn complex_basis_and_zero_outcomes() {
    let y = json!([
        [["1/2", [0, "-1/2"]], [[0, "1/2"], "1/2"]],
        [["1/2", [0, "1/2"]], [[0, "-1/2"], "1/2"]],
        [[0, 0], [0, 0]]
    ]);
    let r = test(&req("qubit", json!([read(), y])));
    assert_eq!(r["verdict"], "decay");
    assert_eq!(r["rate_squared"], "0");
    let mut bad = y;
    bad[1] = bad[0].clone();
    assert!(run(&req("qubit", json!([bad]))).is_err());
}
#[test]
fn invalid_inputs_and_witnesses() {
    for d in [
        req("classical", json!([weak()])),
        req("qubit", json!([])),
        req("classical", json!([[[[-1, 0], [2, 1]]]])),
        req("qubit", json!([[[]]])),
    ] {
        assert!(run(&d).is_err());
    }
    let mut d = req("qubit", json!([idle(), weak()]));
    let r = test(&d);
    d["task"] = json!("verify");
    for key in ["rates", "probe", "reversible"] {
        d["certificate"] = r["certificate"].clone();
        d["certificate"][key] = Value::Null;
        assert!(run(&d).is_err());
    }
}
#[test]
fn strict_contact() {
    let a = json!([[["999999/1000000", 0], [0, 1]], [["1/1000000", 0], [0, 0]]]);
    let mut d = req("classical", json!([a]));
    assert_eq!(test(&d)["verdict"], "decay");
    d["steps"] = json!(1000000);
    assert!(run(&d).is_err());
}
