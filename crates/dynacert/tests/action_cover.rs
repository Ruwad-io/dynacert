use dynacert::api::call;
use serde_json::{json, Value};

fn base() -> Value {
    json!({"task":"search","register":2,"tape":4,"length":60,"budget":24,
    "checks":"1152921504606846976","messages":"4722366482869645213696"})
}
fn replay(d: &Value) -> Value {
    let r = call("action_cover", d).unwrap();
    let mut v = d.clone();
    v["task"] = json!("verify");
    v["certificate"] = r["certificate"].clone();
    assert_eq!(call("action_cover", &v).unwrap(), r);
    for field in ["crossing", "paid", "lower", "upper", "extra"] {
        let mut bad = v.clone();
        bad["certificate"][field] = json!(999999);
        assert!(call("action_cover", &bad).is_err());
    }
    r
}
#[test]
fn exact_tradeoff() {
    let mut d = base();
    let r = replay(&d);
    assert_eq!(r["verdict"], "sufficient");
    assert_eq!(r["certificate"]["lower"], d["messages"]);
    assert_eq!(r["certificate"]["upper"], d["messages"]);
    d["messages"] = json!("4722366482869645213695");
    assert_eq!(replay(&d)["verdict"], "insufficient");
    d["budget"] = json!(60);
    assert_eq!(replay(&d)["certificate"]["lower"], "1099511627776");
}
#[test]
fn rounding_gap() {
    let mut d = json!({"task":"search","register":2,"tape":2,"length":2,"budget":1,"checks":3,"messages":3});
    assert_eq!(replay(&d)["verdict"], "undetermined");
    d["messages"] = json!(4);
    assert_eq!(replay(&d)["verdict"], "sufficient");
}
#[test]
fn crossing_is_checked_locally() {
    for (b, wrong) in [(0, 1), (24, 23), (60, 39), (60, 41)] {
        let mut d = base();
        d["budget"] = json!(b);
        let r = replay(&d);
        d["task"] = json!("verify");
        d["certificate"] = r["certificate"].clone();
        d["certificate"]["crossing"] = json!(wrong);
        assert!(call("action_cover", &d).is_err());
    }
}
#[test]
fn endpoints_and_invalid_inputs() {
    let mut d = base();
    d["register"] = json!(1);
    d["tape"] = json!(1);
    d["messages"] = json!(0);
    assert_eq!(replay(&d)["certificate"]["lower"], "1");
    assert_eq!(replay(&d)["verdict"], "insufficient");
    for (key, val) in [
        ("length", json!(1025)),
        ("checks", json!(0)),
        ("messages", json!("-1")),
        ("budget", json!(61)),
        ("register", json!(0)),
        ("tape", json!(0)),
        ("task", json!("verify")),
        ("checks", json!("1".repeat(20001))),
        ("extra", json!(0)),
    ] {
        let mut d = base();
        d[key] = val;
        assert!(call("action_cover", &d).is_err());
    }
}
