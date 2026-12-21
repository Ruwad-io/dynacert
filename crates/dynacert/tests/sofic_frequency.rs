use dynacert::api;
use serde_json::{json, Value};

fn check(d: &Value) -> Result<Value, String> {
    api::call("sofic_frequency", d)
}

fn collapse() -> Value {
    json!({"task":"search","vertices":1,"relation_vertices":2,"event":[2],"frequency":[1,2],
        "source":[[0,0,0],[0,0,1],[0,0,2]],
        "relation":[[0,0,0,0],[0,0,1,1],[0,0,2,2],[1,1,0,0],[1,1,0,1],[1,1,1,0],[1,1,1,1]]})
}
#[test]
fn exact_boundary_requires_rebuilding_the_cover() {
    let mut d = collapse();
    let r = check(&d).unwrap();
    assert_eq!(r["entropy_terms"], json!([{"weight":"1/2","log_argument":"4"},{"weight":"1/2","log_argument":"2"}]));
    d["frequency"] = json!([1, 1000000]);
    assert_eq!(check(&d).unwrap()["entropy_terms"][0]["log_argument"], "2000000/999999");
    for i in [0, 1] {
        d["frequency"] = json!([i, 1]);
        let out = check(&d).unwrap();
        assert_eq!(out["entropy_terms"], json!([{"weight":"1","log_argument":"1"}]));
    }
    d["frequency"] = json!([1, 2]);
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    assert_eq!(check(&d).unwrap(), r);
    d["certificate"]["row_multiplicities"] = json!([1, 1]);
    assert!(check(&d).is_err());
}
#[test]
fn reject_hidden_events_and_missing_certificates() {
    let mut d = collapse();
    d["event"] = json!([1]);
    assert!(check(&d).is_err());
    d["event"] = json!([2]);
    d["frequency"] = json!([2, 1]);
    assert!(check(&d).is_err());
    d["frequency"] = json!([1, 2]);
    d["vertices"] = json!(2);
    d["source"] = json!([[0, 0, 0], [1, 1, 2]]);
    assert!(check(&d).is_err());
}

#[test]
fn upper_bound_must_hold_on_other_components() {
    let mut d = json!({"task":"search","vertices":2,"relation_vertices":1,
        "source":[[0,0,0],[0,0,2],[1,1,0],[1,1,1],[1,1,3]],"event":[2],"frequency":[1,2],
        "relation":[[0,0,0,0],[0,0,1,1],[0,0,2,2],[0,0,3,3]]});
    assert!(check(&d).is_err());
    d["frequency"] = json!([3, 4]);
    assert_eq!(check(&d).unwrap()["certificate"]["probability_per_edge"], json!(["1/4", "3/4"]));
}
