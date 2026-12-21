use dynacert::api;
use serde_json::{json, Value};

fn solve(d: &Value) -> Result<Value, String> {
    api::call("graph_lift", d)
}
fn coupled() -> Value {
    json!({"task":"search","map":[[0,[[1,"1/4"]]],[0,[[0,"1/4"]]]],"resolution":"1/4",
        "tolerance":"1/16","noise":"1/16","slope":2,"readings":[1]})
}

#[test]
fn coupled_map_and_tamper() {
    let mut d = coupled();
    d["task"] = json!("sites");
    let sites = solve(&d).unwrap();
    assert_eq!(sites["sites"], json!([["0", "0"]]));
    d["task"] = json!("search");
    let report = solve(&d).unwrap();
    assert_eq!(report["lower"], "1/16");
    assert_eq!(report["explicit_slope"], "11/8");
    assert_eq!(report["gap_above_nominal_defect"], "1");
    assert_eq!(report["cover_sizes"], json!([1, 1, 1]));
    d["task"] = json!("verify");
    d["certificate"] = report["certificate"].clone();
    assert_eq!(report, solve(&d).unwrap());
    d["certificate"]["value"] = json!("2");
    assert!(solve(&d).is_err());
}

#[test]
fn flip_and_inconsistent_data() {
    let mut d = json!({"task":"search","map":[[0,[[0,-1]]]],"resolution":"1/2","tolerance":0,
        "noise":0,"slope":1,"readings":[0,1]});
    let report = solve(&d).unwrap();
    assert_eq!(report["certificate"]["value"], "1/2");
    assert_eq!(report["lower"], "-1");
    assert_eq!(report["slope_bound"], "2");
    d["readings"] = json!([0, "101/100"]);
    assert!(solve(&d).is_err());
    d["noise"] = json!("1/200");
    assert!(solve(&d).is_ok());
}

#[test]
fn jump_bound_and_limits() {
    let mut d = coupled();
    d["map"] = json!([[100, [[0, 20]]]]);
    d["resolution"] = json!("1/2");
    d["tolerance"] = json!("1/2");
    let report = solve(&d).unwrap();
    assert_eq!(report["explicit_slope"], "41");
    assert_eq!(report["slope_bound"], "8");
    for key in ["resolution", "slope", "tolerance", "noise"] {
        let mut bad = d.clone();
        bad[key] = json!(-1);
        assert!(solve(&bad).is_err());
    }
    d["readings"] = json!([]);
    assert!(solve(&d).is_err());
}
