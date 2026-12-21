use dynacert::api::call;
use serde_json::{json, Value};

fn base() -> Value {
    json!({"task":"search","state":1,"rate":1,"checks":"1/3","budget":"1/3","sensing":"1/3",
    "modes":[
        {"fresh":1,"next":[2],"public":[],"private":[],"output":[2],"cost":0,"probes":0},
        {"fresh":2,"next":[0],"public":[4],"private":[1],"output":[2],"cost":1,"probes":0},
        {"fresh":1,"next":[0],"public":[],"private":[2],"output":[2],"cost":0,"probes":1}
    ]})
}
fn replay(d: &Value, verdict: &str) -> Value {
    let result = call("memory_rate", d).unwrap();
    assert_eq!(result["verdict"], verdict, "{result}");
    assert_eq!(result["lower"], result["upper"], "{result}");
    let mut v = d.clone();
    v["task"] = json!("verify");
    v["certificate"] = result["certificate"].clone();
    assert_eq!(result, call("memory_rate", &v).unwrap());
    for key in ["flow", "prices", "potential"] {
        let mut bad = v.clone();
        bad["certificate"][key] = json!([]);
        assert!(call("memory_rate", &bad).is_err());
    }
    v
}

#[test]
fn three_modes_and_active_constraints() {
    let mut d = base();
    let mut v = replay(&d, "attainable");
    v["certificate"]["flow"][0] = json!("-1");
    assert!(call("memory_rate", &v).is_err());
    for key in ["rate", "checks", "budget", "sensing"] {
        let mut t = d.clone();
        t[key] = json!("1/4");
        replay(&t, "impossible");
    }
    d["budget"] = json!(0);
    d["sensing"] = json!(0);
    d["checks"] = json!(1);
    d["rate"] = json!(0);
    replay(&d, "attainable");
}
#[test]
fn loss_and_recovery() {
    let mut d = base();
    d["modes"].as_array_mut().unwrap().truncate(1);
    replay(&d, "impossible");
    d["modes"][0]["private"] = json!([1]);
    // The last bit can be pending forever at the block boundary.
    d["checks"] = json!(0);
    replay(&d, "attainable");
    d["modes"][0]["next"] = json!([0]);
    replay(&d, "impossible");
    d["modes"][0]["output"] = json!([1, 1]);
    d["rate"] = json!(0);
    replay(&d, "attainable");
}
#[test]
fn duplicated_records_and_high_bits() {
    let mut d = base();
    d["state"] = json!(32);
    let next: Vec<_> = (0..32).map(|i| 1u64 << (i + 32)).collect();
    let private: Vec<_> = (0..32).map(|i| 1u64 << i).collect();
    d["modes"] = json!([{"fresh":32,"next":next,"public":[],"private":private,
        "output":next,"cost":0,"probes":0}]);
    d["checks"] = json!(0);
    d["rate"] = json!(32);
    replay(&d, "attainable");
    d["rate"] = json!(31);
    replay(&d, "impossible");
}
#[test]
fn reject_malformed() {
    for (key, x) in [("budget", json!("-1")), ("state", json!(33)), ("modes", json!([])), ("extra", json!(1))] {
        let mut d = base();
        d[key] = x;
        assert!(call("memory_rate", &d).is_err());
    }
    let mut d = base();
    d["modes"][0]["next"] = json!([4]);
    assert!(call("memory_rate", &d).is_err());
}
