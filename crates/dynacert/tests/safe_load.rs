use dynacert::api::{call, q};
use serde_json::{json, Value};

fn run(d: &Value) -> Result<Value, String> {
    call("safe_load", d)
}
fn input() -> Value {
    json!({"task":"search","lower":1,"upper":3,"noise":"1/10","margin":"1/2","readings":8,"hold":16})
}
#[test]
fn feedback_and_replay() {
    let mut d = input();
    let r = run(&d).unwrap();
    assert_eq!(r["limit"], "224/243");
    assert_eq!(r["initial_load"], "1/4");
    assert!(q(&r["hold_guarantee"]).unwrap() > q(&r["open_loop"][1]).unwrap());
    assert!(q(&r["hold_guarantee"]).unwrap() <= q(&r["supremum"][0]).unwrap());
    assert!(q(&r["supremum"][0]).unwrap() <= q(&r["supremum"][1]).unwrap());
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    assert_eq!(run(&d).unwrap(), r);
    d["certificate"][5][1] = json!("0");
    assert!(run(&d).is_err());
    d["certificate"] = json!([]);
    assert!(run(&d).is_err());
}
#[test]
fn closed_contact_and_zero_noise() {
    let mut d = input();
    d["lower"] = json!(7);
    d["upper"] = json!(12);
    d["noise"] = json!("1/3");
    let r = run(&d).unwrap();
    assert_eq!(r["supremum"], json!(["7/12", "7/12"]));
    d["noise"] = json!(0);
    d["readings"] = json!(1);
    assert_eq!(run(&d).unwrap()["supremum"], json!(["1", "1"]));
    d["readings"] = json!(0);
    assert_eq!(run(&d).unwrap()["supremum"], json!(["7/12", "7/12"]));
}
#[test]
fn enclosing_control() {
    let mut d = input();
    d.as_object_mut().unwrap().remove("readings");
    d["task"] = json!("advance");
    d["report"] = json!("6/5");
    let r = run(&d).unwrap();
    assert_eq!(r["lower"], "1");
    assert!(q(&r["next_load"]).unwrap() > q(&r["hold_load"]).unwrap());
    d["report"] = json!(4);
    assert!(run(&d).is_err());
}
#[test]
fn invalid_contract() {
    for (key, val) in
        [("lower", 0), ("upper", 0), ("hold", 0), ("margin", 1), ("noise", -1), ("readings", 1025), ("extra", 1)]
    {
        let mut d = input();
        d[key] = json!(val);
        assert!(run(&d).is_err());
    }
}
