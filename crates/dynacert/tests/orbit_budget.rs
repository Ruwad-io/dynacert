use dynacert::api;
use serde_json::{json, Value};

fn check(d: &Value) -> Result<Value, String> {
    api::call("orbit_budget", d)
}
fn example() -> Value {
    json!({"dimension":3,"cells_per_axis":10,"period":4,"noise":"1/100","slope":"3/2",
           "modes":[{"radius":1,"rate":"1/2"}]})
}
#[test]
fn sharp_budget_and_replay() {
    let mut d = example();
    let report = check(&d).unwrap();
    let cert = &report["certificate"];
    assert_eq!(cert["minimax_absolute_error"], "7/200");
    assert_eq!(cert["worst_certified_loss"], "8/25");
    assert_eq!(cert["subtract_from_min_reading_mean"], "31/100");
    d["certificate"] = cert.clone();
    assert_eq!(check(&d).unwrap(), report);
    d["certificate"]["proof_penalty"] = json!("0");
    assert!(check(&d).is_err());
}
#[test]
fn threshold_and_odd_phase_count() {
    let mut d = example();
    d["slope"] = json!(2);
    assert_eq!(check(&d).unwrap()["certificate"]["worst_certified_loss"], "7/100");
    d["period"] = json!(5);
    d["slope"] = json!(0);
    d["modes"] = json!([{"radius":2,"rate":0},{"radius":"1/2","rate":"2/3"}]);
    let cert = &check(&d).unwrap()["certificate"];
    assert_eq!(cert["mean_phase_distance"], "6/5");
    assert_eq!(cert["proof_penalty"], "37/10");
    for p in 2u64..=100 {
        d["period"] = json!(p);
        let direct = (0..p).map(|k| k.min(p - k)).sum::<u64>();
        assert_eq!(
            check(&d).unwrap()["certificate"]["mean_phase_distance"],
            rug::Rational::from((direct, p)).to_string()
        );
    }
}
#[test]
fn reject_invalid_parameters() {
    for k in ["period", "dimension", "cells_per_axis", "noise", "slope", "modes"] {
        let mut d = example();
        d[k] = json!(-1);
        assert!(check(&d).is_err());
    }
    let mut d = example();
    d["modes"][0]["rate"] = json!(1);
    assert!(check(&d).is_err());
}

#[test]
fn sharpness_requires_the_phase_minimum_at_zero() {
    use rug::Rational as Q;
    let gap = |v: &[i32]| {
        let mean = Q::from((v.iter().sum::<i32>(), v.len() as i32));
        mean - *v.iter().min().unwrap()
    };
    assert_eq!(gap(&[0, -1, -1]), Q::from((1, 3)));
    assert_eq!(gap(&[0, 1, 1]), Q::from((2, 3)));
    for p in 2_i32..=31 {
        let v: Vec<i32> = (0..p).map(|k| k.min(p - k)).collect();
        let data = json!({"dimension":1,"cells_per_axis":1,"period":p,"noise":0,"slope":0,"modes":[]});
        assert_eq!(check(&data).unwrap()["certificate"]["proof_penalty"], gap(&v).to_string());
        assert_eq!(v[0], *v.iter().min().unwrap());
    }
}
