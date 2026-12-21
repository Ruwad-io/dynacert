use dynacert::api;
use serde_json::{json, Value};

fn call(d: &Value) -> Result<Value, String> {
    api::call("mode_probe", d)
}
fn design() -> Value {
    json!({"task":"search","modes":64,"queries":8,"probe_radius":1,"noise":"1/4"})
}

#[test]
fn sharp_boundary_and_tampering() {
    let mut d = design();
    let out = call(&d).unwrap();
    assert_eq!(out["remaining"], 8);
    assert_eq!(out["normalized_squared_level"], "1/8");
    assert_eq!(out["certificate"][0]["repeat"], 8);
    d["task"] = json!("verify");
    d["certificate"] = out["certificate"].clone();
    assert_eq!(out, call(&d).unwrap());
    d["certificate"][0]["gap"] = json!("1/2");
    assert!(call(&d).is_err());
    d["certificate"][0]["gap"] = json!(1);
    assert!(call(&d).is_err());
    d["certificate"][0]["after_one"] = json!(64);
    assert!(call(&d).is_err());
}

#[test]
fn closed_intervals_and_huge_counts() {
    let mut d = design();
    d["probe_radius"] = json!(1);
    d["noise"] = json!("1/2");
    d["modes"] = json!(u64::MAX);
    d["queries"] = json!(u64::MAX);
    assert_eq!(call(&d).unwrap()["remaining"], 1);
    d["probe_radius"] = json!("1/2");
    assert_eq!(call(&d).unwrap()["remaining"], u64::MAX);
    d["noise"] = json!(0);
    assert_eq!(call(&d).unwrap()["remaining"], 1);
    d["queries"] = json!(0);
    assert_eq!(call(&d).unwrap()["remaining"], u64::MAX);
    d["noise"] = json!(-1);
    assert!(call(&d).is_err());
}

#[test]
fn explicit_probes_agree_with_the_minimax_count() {
    use rug::Rational as Q;
    for n in 1u64..=24 {
        for eps in ["0", "1/9", "1/3", "2/3", "1"] {
            let mut d = json!({"task":"search","queries":1,"noise":eps,"modes":n,"probe_radius":1});
            let k = call(&d).unwrap()["remaining"].as_u64().unwrap() as usize;
            if n == 1 {
                assert_eq!(k, 1);
                continue;
            }
            d["task"] = json!("run");
            d["replies"] = json!([]);
            let design = call(&d).unwrap();
            let coeff: Vec<_> = design["coefficients"].as_array().unwrap().iter().map(|x| api::q(x).unwrap()).collect();
            let noise = api::q(&d["noise"]).unwrap();
            let e = coeff.iter().map(|x| Q::from(x * x)).sum::<Q>();
            assert!(e <= 1);
            let overlap = coeff
                .iter()
                .map(|x| {
                    let left = Q::from(x - &noise);
                    coeff.iter().filter(|v| Q::from(*v - &left).abs() <= noise).count()
                })
                .max()
                .unwrap();
            assert_eq!(overlap, k);
        }
    }
}

#[test]
fn adaptive_execution_and_refusal() {
    let mut d = json!({"task":"run","queries":2,"noise":0,"modes":3,"probe_radius":1,"replies":[]});
    let r = call(&d).unwrap();
    d["replies"] = json!([r["coefficients"][2]]);
    assert_eq!(call(&d).unwrap()["candidates"], json!([2]));
    d["replies"] = json!([100]);
    assert!(call(&d).is_err());
}
