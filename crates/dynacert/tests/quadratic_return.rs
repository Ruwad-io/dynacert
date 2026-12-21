use dynacert::api;
use serde_json::{json, Value};

fn data() -> Value {
    json!({"task":"search","model":"neumann","offset":[16,20],"min_diffusion":12,
        "forcing_bound":"1/2","frequency_interval":[[0,1],[1,4]]})
}
fn call(d: &Value) -> Result<Value, String> {
    api::call("quadratic_return", d)
}

#[test]
fn heat_and_physical_clock() {
    let mut d = data();
    let r = call(&d).unwrap();
    let b = &r["certificate"]["bounds"];
    assert_eq!(b["mean_bound"], "6");
    assert_eq!(b["tail_bound"], "1");
    assert_eq!(b["sign_gap"], "3/2");
    assert!(api::q(&b["heat_bound"]).unwrap() < rug::Rational::from((1, 256)));
    assert!(api::q(&b["contraction"]).unwrap() < rug::Rational::from((7, 10)));
    assert_eq!(r["attaining_positive_frequency"], "1/4");
    assert_eq!(
        r["entropy_terms_per_time"],
        json!([{"weight":"3/8","log_argument":"4/3"},{"weight":"1/8","log_argument":"4"}])
    );
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    assert_eq!(call(&d).unwrap(), r);
    d["certificate"]["period"] = json!(1);
    assert!(call(&d).is_err());
    d["certificate"] = r["certificate"].clone();
    d["certificate"]["bounds"]["mean_bound"] = json!("7");
    assert!(call(&d).is_err());
}

#[test]
fn scalar_and_heat_share_the_same_sharp_value() {
    let mut s = json!({"model":"scalar","task":"search","offset":[16,20]});
    let mut h = data();
    for (interval, expected) in [
        (json!([[0, 1], [0, 1]]), "0"),
        (json!([[1, 1], [1, 1]]), "1"),
        (json!([[1, 7], [6, 7]]), "1/2"),
        (json!([[2, 3], [7, 8]]), "2/3"),
    ] {
        s["frequency_interval"] = interval.clone();
        h["frequency_interval"] = interval;
        let r = call(&s).unwrap();
        assert_eq!(r["attaining_positive_frequency"], expected);
        assert_eq!(call(&h).unwrap()["entropy_terms_per_time"], r["entropy_terms_per_time"]);
    }
}
#[test]
fn incomplete_or_invalid_proofs_refused() {
    for (key, bad) in [
        ("min_diffusion", json!(1)),
        ("forcing_bound", json!(-1)),
        ("forcing_bound", json!(10000)),
        ("offset", json!([10, 20])),
        ("offset", json!([20, 16])),
        ("frequency_interval", json!([[1, 2], [1, 3]])),
        ("frequency_interval", json!([[0, 0], [1, 1]])),
        ("model", json!("scalar")),
    ] {
        let mut d = data();
        d[key] = bad;
        assert!(call(&d).is_err(), "{d}");
    }
}

#[test]
fn product_bound_uses_no_grid() {
    let mut d = data();
    let reference = call(&d).unwrap();
    for (dimension, diffusion) in [(1u64, 12), (3, 16), (1024, 32), (u64::MAX, 140)] {
        d["dimension"] = json!(dimension);
        d["min_diffusion"] = json!(diffusion);
        let r = call(&d).unwrap();
        assert_eq!(r["certificate"]["bounds"], reference["certificate"]["bounds"]);
        assert_eq!(r["entropy_terms_per_time"], reference["entropy_terms_per_time"]);
    }
    d["dimension"] = json!(0);
    assert!(call(&d).is_err());
    d["dimension"] = json!(1024);
    d["min_diffusion"] = json!(12);
    assert!(call(&d).is_err());
}
