use dynacert::api::call;
use serde_json::{json, Value};

fn plant() -> Value {
    json!({"task":"search","gain":"1/2","readout":[1,0],"initial":[1,3],
        "modes":[[["3/4","1/4"],["1/4","3/4"]]],
        "source":[1,1],"drift":["1/3","1/3"],"noise":["1/3","1/3"],
        "enabled":[true,true],"rating":["1/3","1/3"],"limit":2,"steps":4})
}
fn replay(d: &Value) -> Value {
    let r = call("mixing_radius", d).unwrap();
    let mut verify = d.clone();
    verify["task"] = json!("verify");
    verify["certificate"] = r["certificate"].clone();
    assert_eq!(r, call("mixing_radius", &verify).unwrap());
    r
}
#[test]
fn exact_contact_may_be_unresolved() {
    let mut d = plant();
    let r = replay(&d);
    assert_eq!(r["verdict"], "inconclusive");
    assert_eq!(r["lower"], "2");
    assert_eq!(r["upper"], "33/16");
    d["limit"] = json!("33/16");
    assert_eq!(replay(&d)["verdict"], "safe");
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    d["certificate"]["bounds"][1] = json!("2");
    assert!(call("mixing_radius", &d).is_err());
}
#[test]
fn strict_word_and_forgery() {
    let mut d = plant();
    d["modes"].as_array_mut().unwrap().push(json!([["1/4", "3/4"], ["3/4", "1/4"]]));
    let r = replay(&d);
    assert_eq!(r["certificate"]["violation"], json!([1]));
    assert_eq!(r["lower"], "9/4");
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    d["limit"] = json!("9/4");
    assert!(call("mixing_radius", &d).is_err());
    d["limit"] = json!(2);
    d["certificate"]["violation"] = json!([0]);
    assert!(call("mixing_radius", &d).is_err());
}
#[test]
fn rank_one_and_contact() {
    let mut d = plant();
    d["initial"] = json!([0, 0]);
    d["modes"] = json!([[["3/4", "1/4"], ["3/4", "1/4"]], [["1/4", "3/4"], ["1/4", "3/4"]]]);
    assert_eq!(replay(&d)["lower"], "2");
    d["enabled"][1] = json!(false);
    d["rating"][1] = json!(0);
    let r = replay(&d);
    assert_eq!(r["lower"], "9/4");
    assert_eq!(r["upper"], "9/4");
    assert_eq!(r["channels"], 1);
    assert_eq!(r["rated_power"], "1/9");
    d["task"] = json!("verify");
    d["certificate"] = json!({"reset":"2"});
    assert!(call("mixing_radius", &d).is_err());
}
#[test]
fn off_domain_and_zero_horizon() {
    let mut d = plant();
    d["steps"] = json!(0);
    assert_eq!(replay(&d)["upper"], "3");
    for (name, value) in [
        ("gain", json!(1)),
        ("noise", json!(["1/2", 0])),
        ("initial", json!([-1, 1])),
        ("modes", json!([[[1, 1], [0, 1]]])),
        ("readout", json!([1, 1])),
    ] {
        let mut bad = d.clone();
        bad[name] = value;
        assert!(call("mixing_radius", &bad).is_err());
    }
}

#[test]
fn cubic_relay_reuses_cover() {
    let mut d = json!({"task":"search","boost":1,"costs":[1,1,1,1,1,1],
        "edges":[[0,3],[0,4],[0,5],[1,3],[1,4],[1,5],[2,3],[2,4],[2,5]]});
    let r = call("local_ports", &d).unwrap();
    assert_eq!(r["frame"]["bits_per_port"], 4);
    assert_eq!(r["frame"]["weighted_frame_upper"], 12);
    assert_eq!(r["frame"]["positive_levels_over_radius"][0], "1/25");
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    assert_eq!(call("local_ports", &d).unwrap(), r);
    d["boost"] = json!(3);
    let s = call("local_ports", &d).unwrap();
    assert_eq!(s["frame"]["bits_per_port"], 1);
    assert_eq!(s["frame"]["weighted_frame_lower"], 3);
    assert_eq!(s["frame"]["weighted_frame_upper"], 3);
    assert_eq!(s["frame"]["max_step"], "1/900000000");
    d["boost"] = json!("1/2");
    assert!(call("local_ports", &d).is_err());
}
