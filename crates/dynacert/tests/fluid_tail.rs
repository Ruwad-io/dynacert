use dynacert::api::{call, q};
use serde_json::{json, Value};

fn req(eq: &str) -> Value {
    json!({"task":"search","equation":eq,"viscosity":if eq=="ks"{"303/2500"}else{"1"},
        "radius":1,"tube":2,"step_scale":"1/24","forcing":1,"offset":"1/8","retain":"1/4",
        "noise":1,"cutoff":if eq=="ks"{1200}else{128},"prefix":8,"tolerance":"1/100"})
}
fn replay(mut d: Value) -> Value {
    let r = call("fluid_tail", &d).unwrap();
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    assert_eq!(call("fluid_tail", &d).unwrap(), r);
    d["certificate"]["squeezing"] = json!(false);
    assert!(call("fluid_tail", &d).is_err());
    r
}
#[test]
fn active_and_passive() {
    for eq in ["ks", "ns2"] {
        let mut v = req(eq);
        let r = replay(v.clone());
        assert_eq!(r["verdict"], "sufficient");
        assert!(q(&r["certificate"]["tv_squared_upper"]).unwrap() > 0);
        v["retain"] = json!(1);
        let r = replay(v);
        assert_eq!(r["certificate"]["stop"], "return_tube");
        assert_eq!(r["verdict"], "undetermined");
    }
}
#[test]
fn guards_and_noise() {
    let mut d = req("ks");
    for (field, val, stage) in [
        ("cutoff", json!(1), "return_tube"),
        ("step_scale", json!(1), "local_tube"),
        ("step_scale", json!(3), "linear_growth"),
    ] {
        let mut v = d.clone();
        v[field] = val;
        let r = call("fluid_tail", &v).unwrap();
        assert_eq!(r["certificate"]["stop"], stage);
        assert_eq!(r["verdict"], "undetermined");
    }
    d["noise"] = json!("1/1000000");
    assert_eq!(replay(d)["verdict"], "undetermined");
}
#[test]
fn reject_bad_data() {
    for (key, val) in [
        ("cutoff", json!(0)),
        ("prefix", json!(513)),
        ("offset", json!(-1)),
        ("noise", json!(0)),
        ("retain", json!(2)),
        ("viscosity", json!(0)),
        ("noise", json!("1".repeat(97))),
        ("equation", json!("ns3")),
        ("extra", json!(1)),
        ("certificate", json!({})),
        ("task", json!("verify")),
    ] {
        let mut d = req("ns2");
        d[key] = val;
        assert!(call("fluid_tail", &d).is_err());
    }
}
#[test]
fn sharper_heat() {
    let mut v = json!({"task":"search","contract":"attained","twice_power":3,"scale_squared":1,"prefix":633300,"tolerance":"1/100"});
    assert_eq!(call("gram_tail", &v).unwrap()["verdict"], "undetermined");
    v["hilbert_schmidt"] = json!(true);
    let r = call("gram_tail", &v).unwrap();
    assert_eq!(r["verdict"], "sufficient");
    v["task"] = json!("verify");
    v["certificate"] = r["certificate"].clone();
    assert_eq!(call("gram_tail", &v).unwrap(), r);
    v["hilbert_schmidt"] = json!(false);
    assert!(call("gram_tail", &v).is_err());
}
