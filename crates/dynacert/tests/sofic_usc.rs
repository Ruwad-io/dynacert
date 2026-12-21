use dynacert::api;
use serde_json::{json, Value};

fn check(d: &Value) -> Result<Value, String> {
    api::call("sofic_usc", d)
}
fn collapse() -> Value {
    json!({"task":"search","vertices":1,"relation_vertices":2,
        "source":[[0,0,0],[0,0,1],[0,0,2]],
        "relation":[[0,0,0,0],[0,0,1,1],[0,0,2,2],[1,1,0,0],[1,1,0,1],[1,1,1,0],[1,1,1,1]]})
}

#[test]
fn collapse_binary_inside_ternary() {
    let mut d = collapse();
    let r = check(&d).unwrap();
    assert_eq!(r["upper_semicontinuous"], false);
    assert!(!r["certificate"]["diamond"].as_array().unwrap().is_empty());
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    assert_eq!(check(&d).unwrap(), r);
    d["certificate"]["diamond"] = Value::Null;
    assert!(check(&d).is_err());
}
#[test]
fn selector_and_component_restriction_are_essential() {
    let mut d = collapse();
    d["source"] = json!([[0, 0, 0], [0, 0, 1]]);
    assert_eq!(check(&d).unwrap()["upper_semicontinuous"], true);
    d["vertices"] = json!(2);
    d["source"] = json!([[0, 0, 0], [0, 0, 1], [1, 1, 2], [1, 0, 2]]);
    assert_eq!(check(&d).unwrap()["upper_semicontinuous"], true);
    d["source"] = json!([[0, 0, 2], [0, 0, 2]]);
    assert_eq!(check(&d).unwrap()["upper_semicontinuous"], true);
    d["source"] = json!([[0, 1, 2]]);
    assert!(check(&d).is_err());
}
