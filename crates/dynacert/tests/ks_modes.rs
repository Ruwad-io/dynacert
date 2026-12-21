use dynacert::api;
use rug::Rational as Q;
use serde_json::{json, Value};

fn run(d: &Value) -> Result<Value, String> {
    api::call("ks_modes", d)
}

#[test]
fn odd_ks_cone_and_background() {
    let d = json!({"nu":"303/2500","task":"search"});
    let out = run(&d).unwrap();
    assert_eq!(out["modes"], 14);
    let c = &out["certificate"]["cone"];
    assert_eq!(c["sum_through"], 56);
    assert!(api::q(&c["gap"]).unwrap() > 725);
    assert!(api::q(&c["gamma"]).unwrap() > 5185);
    assert!(api::q(&c["weighted_sum_upper"]).unwrap() < Q::from((17, 10)));
    assert!(api::q(&c["coercivity"]).unwrap() > 21);
    let mut verify = json!({"nu":"303/2500","task":"verify","certificate":out["certificate"]});
    assert_eq!(run(&verify).unwrap(), out);
    verify["certificate"]["cone"]["modes"] = json!(13);
    assert!(run(&verify).is_err());
    verify["certificate"] = out["certificate"].clone();
    verify["certificate"]["background"]["cap"] = json!("23");
    assert!(run(&verify).is_err());
}
#[test]
fn no_verdict_for_unverified_regimes() {
    for nu in [json!("1/1000"), json!(0), json!(-1), json!(0.1212), Value::Null] {
        assert!(run(&json!({"nu":nu,"task":"search"})).is_err());
    }
    assert!(run(&json!({"nu":"303/2500","task":"verify"})).is_err());
}

#[test]
fn interval_not_just_separate_samples() {
    let mut d = json!({"task":"search","nu":"303/2500","nu_max":"7/50"});
    let out = run(&d).unwrap();
    assert_eq!(out["modes"], 14);
    d["certificate"] = out["certificate"].clone();
    d["task"] = json!("verify");
    assert_eq!(run(&d).unwrap(), out);
    d["nu_max"] = json!("127/1000");
    assert!(run(&d).is_err());
    d["task"] = json!("search");
    d["nu_max"] = json!("3/25");
    assert!(run(&d).is_err());
    d["nu_max"] = json!(10);
    assert!(run(&d).is_err());
}

#[test]
fn matching_keeps_noise_and_force_separate() {
    let mut d = json!({"task":"search","nu":"303/2500","nu_max":"7/50",
       "fit":{"time":"1/100","noise":0,"residual":0,"force_error":0}});
    let c = run(&d).unwrap();
    let fit = &c["certificate"]["fit"];
    let tiny = Q::from((4u32, 10000000000000000000000u128));
    assert!(api::q(&fit["error_squared_upper"]).unwrap() < tiny.square());
    d["fit"]["noise"] = json!("1/100");
    d["fit"]["residual"] = json!("1/200");
    d["fit"]["force_error"] = json!("1/50");
    let r = run(&d).unwrap();
    let f = &r["certificate"]["fit"];
    assert_eq!(f["data_squared"], "9/20000");
    assert!(api::q(&f["forcing_squared"]).unwrap() > 0);
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    assert_eq!(run(&d).unwrap(), r);
    d["fit"]["noise"] = json!(0);
    assert!(run(&d).is_err());
    d["task"] = json!("search");
    d["fit"]["time"] = json!(-1);
    assert!(run(&d).is_err());
}
