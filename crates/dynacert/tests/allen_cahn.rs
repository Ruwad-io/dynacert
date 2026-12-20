use dynacert::api::call;
use serde_json::{json, Value};
fn data() -> Value {
    json!({"task":"search","constant":"19/16","cosine":"1/400","force_constant":"1995/4096",
        "force_cosine":"955/102400","threshold":"1/1000","step":"1/320","noise":"3/100000000"})
}
#[test]
fn all_modes_and_noise() {
    let mut x = data();
    let y = call("allen_cahn", &x).unwrap();
    assert_eq!(y["outcome"], "proved");
    assert_eq!(y["residual_bound"], "713/32000000");
    x["task"] = json!("verify");
    x["certificate"] = y["certificate"].clone();
    assert_eq!(call("allen_cahn", &x).unwrap(), y);
    x["certificate"]["lower"] = json!(1);
    assert!(call("allen_cahn", &x).is_err());
}
#[test]
fn negative_controls() {
    for (field, val) in [("noise", -1), ("step", 0), ("constant", 1), ("cosine", 4)] {
        let mut x = data();
        x[field] = json!(val);
        assert!(call("allen_cahn", &x).is_err());
    }
    for field in ["threshold", "noise", "force_cosine", "force_constant"] {
        let mut x = data();
        x[field] = json!(1);
        assert_eq!(call("allen_cahn", &x).unwrap()["outcome"], "not_concluded");
    }
}
#[test]
fn constant_profile_and_exact_stationarity() {
    let mut x = data();
    x["constant"] = json!(2);
    x["force_constant"] = json!(6);
    x["noise"] = json!(0);
    x["cosine"] = json!(0);
    x["force_cosine"] = json!(0);
    x["threshold"] = json!(-1);
    let y = call("allen_cahn", &x).unwrap();
    assert_eq!(y["residual_bound"], "0");
    assert_eq!(y["outcome"], "proved");
    x["threshold"] = json!("-1/1000");
    let y = call("allen_cahn", &x).unwrap();
    assert_eq!(y["certificate"]["lower"], "1/2000");
    x["threshold"] = json!(0);
    assert_eq!(call("allen_cahn", &x).unwrap()["outcome"], "not_concluded");
}
#[test]
fn secondary_weight_is_needed() {
    let mut x = json!({"constant":2,"cosine":0,"threshold":"-13/10","force_constant":6,
                     "force_cosine":0,"step":1,"noise":1,"task":"search"});
    let y = call("allen_cahn", &x).unwrap();
    assert_eq!(y["certificate"]["weight"], "37/100");
    assert_eq!(y["outcome"], "proved");
    x["task"] = json!("verify");
    x["certificate"] = y["certificate"].clone();
    assert_eq!(call("allen_cahn", &x).unwrap(), y);
}
