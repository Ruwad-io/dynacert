use dynacert::api::call;
use serde_json::{json, Value};

fn base() -> Value {
    json!({"task":"search","budget":"1/2","checking_rate":"1/2",
    "modes":[{"gains":[1],"entropy":2,"cost":0},{"gains":[-1],"entropy":0,"cost":1}]})
}
fn replay(d: &Value, target: &str) {
    let r = call("switch_rate", d).unwrap();
    assert_eq!(r["verdict"], "exact", "{r}");
    assert_eq!(r["lower"], target);
    assert_eq!(r["upper"], target);
    let mut v = d.clone();
    v["task"] = json!("verify");
    v["certificate"] = r["certificate"].clone();
    assert_eq!(r, call("switch_rate", &v).unwrap());
    for (field, val) in [("weights", json!([])), ("prices", json!([2, 0])), ("lambda", json!(-1)), ("lower", json!(0))]
    {
        let mut bad = v.clone();
        bad["certificate"][field] = val;
        assert!(call("switch_rate", &bad).is_err());
    }
}
#[test]
fn shared_switch() {
    for (b, target) in [("0", "5/2"), ("1/3", "7/6"), ("1/2", "1/2"), ("2/3", "1/6"), ("3/4", "0"), ("2", "0")] {
        let mut d = base();
        d["budget"] = json!(b);
        replay(&d, target)
    }
}
#[test]
fn rational_two_axes() {
    let mut d = base();
    d["modes"] = json!([{"gains":[2,-1],"entropy":0,"cost":0},{"gains":[-1,2],"entropy":0,"cost":0}]);
    replay(&d, "1");
    d["modes"] = json!([{"gains":["1/3",0],"entropy":1,"cost":0}]);
    replay(&d, "5/6");
}
#[test]
fn verification_reprices_without_search() {
    let mut v = base();
    v["task"] = json!("verify");
    v["certificate"] = json!({"weights":[1,0],"prices":[0,0],"lambda":0});
    let r = call("switch_rate", &v).unwrap();
    assert_eq!(r["verdict"], "bounded");
    assert_eq!(r["lower"], "0");
    assert_eq!(r["upper"], "5/2");
    v["certificate"]["weights"] = json!([0, 1]);
    assert!(call("switch_rate", &v).is_err());
    v["certificate"]["weights"] = json!([2, -1]);
    assert!(call("switch_rate", &v).is_err());
}
#[test]
fn invalid_contracts() {
    for (k, v) in [
        ("cost", json!(1)),
        ("entropy", json!(-1)),
        ("gains", json!([])),
        ("gains", json!([1, 1])),
        ("gains", json!(["1".repeat(129)])),
        ("other", json!(1)),
    ] {
        let mut d = base();
        d["modes"][0][k] = v;
        assert!(call("switch_rate", &d).is_err());
    }
}
