use dynacert::api::call;
use rug::Rational as Q;
use serde_json::{json, Value};

fn replay(mut d: Value, verdict: &str) -> Value {
    let r = call("metric_rate", &d).unwrap();
    assert_eq!(r["verdict"], verdict);
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    assert_eq!(call("metric_rate", &d).unwrap(), r);
    r
}
fn q(v: &Value, key: &str) -> Q {
    v[key].as_str().unwrap().parse().unwrap()
}
#[test]
fn interval_and_disjoint_union() {
    for (edges, pins, target) in
        [(json!([[0, 1]]), json!([0, 0]), 2), (json!([[0, 1], [2, 3]]), json!([0, 0, 0, 0]), 4)]
    {
        let d = json!({"task":"search","edges":edges,"damping":pins,"level":2,"bits":18});
        let r = replay(d, "positive");
        assert!(q(&r, "lower_nats") <= target && q(&r, "upper_nats") >= target);
    }
}
#[test]
fn cubic_cover_and_gap() {
    let mut d = json!({"task":"search","edges":[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],"damping":[32,32,32,0],"level":2,"bits":12});
    replay(d.clone(), "zero");
    d["damping"][2] = json!(0);
    let r = replay(d.clone(), "positive");
    assert!(q(&r, "lower_nats") > Q::from((2, 5)));
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    d["certificate"]["levels"][0] = json!([4096, 4096]);
    assert!(call("metric_rate", &d).is_err());
}
#[test]
fn coarse_and_invalid() {
    let d = json!({"task":"search","edges":[[0,1]],"damping":[1,1],"level":"7/4","bits":1});
    replay(d.clone(), "enclosed");
    for (key, value) in [
        ("level", json!(3)),
        ("damping", json!([-1, 1])),
        ("bits", json!(49)),
        ("edges", json!([[0, 1], [1, 0]])),
        ("edges", json!([[0, 0]])),
        ("damping", json!([1, 1, 1])),
        ("extra", json!(0)),
    ] {
        let mut bad = d.clone();
        bad[key] = value;
        assert!(call("metric_rate", &bad).is_err());
    }
}

#[test]
fn rounding_all_tetrahedron_subsets() {
    for k in 0..16 {
        let pins = (0..4).map(|i| if k & (1 << i) != 0 { 32 } else { 0 }).collect::<Vec<_>>();
        let mut d =
            json!({"task":"pack","edges":[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],"damping":pins,"level":2,"bits":12});
        let p = call("metric_rate", &d).unwrap();
        assert!(p["cover"].as_array().unwrap().len() >= 3);
        d["task"] = json!("verify_pack");
        d["certificate"] = p["certificate"].clone();
        assert_eq!(call("metric_rate", &d).unwrap(), p);
        d["certificate"]["blocks"] = json!([[0, 1, 1]]);
        assert!(call("metric_rate", &d).is_err());
        d.as_object_mut().unwrap().remove("certificate");
        d["task"] = json!("search");
        let s = call("metric_rate", &d).unwrap();
        assert!(q(&p, "lower_nats") <= q(&s, "upper_nats"));
    }
}
