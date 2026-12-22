use dynacert::api;
use serde_json::{json, Value};

fn run(v: &Value) -> Result<Value, String> {
    api::call("query_memory", v)
}
fn fixture() -> Value {
    serde_json::from_str(include_str!("common/query_memory.json")).unwrap()
}

#[test]
fn three_bounds_and_hostile_replay() {
    let mut d = fixture();
    let r = run(&d).unwrap();
    assert_eq!(r["lower"], json!({"measurements":2,"continuous":4,"digital":3}));
    assert_eq!(r["digital_impossible"], false);
    d["task"] = json!("check");
    d["certificate"] = r["certificate"].clone();
    assert_eq!(run(&d).unwrap(), r);
    for ids in [json!([0, 1]), json!([0, 0]), json!([0, 4]), json!([0, 5]), json!([])] {
        d["certificate"]["measurements"] = ids;
        assert!(run(&d).is_err());
    }
}

#[test]
fn strict_collision_thresholds() {
    let mut d = fixture();
    d["symbols"] = json!(48);
    assert_eq!(run(&d).unwrap()["digital_impossible"], false);
    d["symbols"] = json!(47);
    assert_eq!(run(&d).unwrap()["digital_impossible"], true);
    // Exact equality for continuous cells: chord = 6/5, ratio = 3/5.
    let mut d =
        json!({"task":"search","directions":[[1,0],["7/25","24/25"]],"symbols":2,"noise":"1/2","excess":"3/10"});
    assert_eq!(run(&d).unwrap()["lower"]["continuous"], 1);
    d["excess"] = json!("299/1000");
    assert_eq!(run(&d).unwrap()["lower"]["continuous"], 2);
}

#[test]
fn zero_residual_does_not_cancel_noise() {
    let mut d = json!({"task":"estimate","noise":"1/4","excess":"1/64","directions":[[1,0],[1,0]],"weights":[2,-1],"target":[1,0]});
    let r = run(&d).unwrap();
    assert_eq!(r["residual_squared"], "0");
    assert_eq!(r["noise_charge"], "3/4");
    assert_eq!(r["verdict"], "not_concluded");
    d["weights"] = json!(["1/2", "1/2"]);
    assert_eq!(run(&d).unwrap()["verdict"], "proved");
    d["target"] = json!([0, 1]);
    assert_eq!(run(&d).unwrap()["verdict"], "not_concluded");
}

#[test]
fn rejects_malformed_and_nonunit_data() {
    for (field, value) in [
        ("directions", json!([[1, 0], [1]])),
        ("directions", json!([[1, 1]])),
        ("noise", json!(0)),
        ("excess", json!("3/4")),
        ("symbols", json!(true)),
        ("bogus", json!(1)),
    ] {
        let mut d = fixture();
        d[field] = value;
        assert!(run(&d).is_err());
    }
}
