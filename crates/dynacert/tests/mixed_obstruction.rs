use dynacert::api;
use serde_json::{json, Value};

fn check(d: &Value) -> Result<Value, String> {
    api::call("mixed_obstruction", d)
}
fn case() -> Value {
    json!({"task":"verify","samples":[[[0],[1],0,[1,0]],[[1],[2],0,[1,0]],[[2],[2],-1,[0,1]]],
            "slope":1,"radius":2,"target":"3/2","certificate":[{"indices":[0,1],"mass":"1/2"},{"indices":[2],"mass":"1/2"}]})
}
#[test]
fn checks_sign_before_squaring_and_rejects_bad_lists() {
    let mut d = case();
    let out = check(&d).unwrap();
    assert_eq!(out["base"], "0");
    assert_eq!(out["radius_term_squared"], "2");
    assert_eq!(out["verdict"], "refuted");
    d["target"] = json!(-3);
    assert_eq!(check(&d).unwrap()["verdict"], "inconclusive");
    d["radius"] = json!(0);
    d["target"] = json!(0);
    assert_eq!(check(&d).unwrap()["verdict"], "inconclusive");
    for idx in [json!([]), json!([3]), json!([-1])] {
        d["certificate"][0]["indices"] = idx;
        assert!(check(&d).is_err());
    }
    for bad in [json!(-1), json!(1), json!(0)] {
        let mut v = case();
        v["certificate"][0]["mass"] = bad;
        assert!(check(&v).is_err());
    }
    let mut v = case();
    v["samples"][1][3] = json!([1]);
    assert!(check(&v).is_err());
}

#[test]
fn sharp_cube_at_eight_terms() {
    let mut rows = vec![];
    let mut words = vec![];
    for j in 0..4 {
        let mut g = [0; 4];
        g[j] = 1;
        rows.push(json!([[0], [1], 0, g]));
        rows.push(json!([[1], [1], 0, g]));
        words.push(json!({"indices":[2*j,2*j+1],"mass":"1/4"}));
    }
    let mut d = json!({"task":"verify","samples":rows,"slope":1,"radius":2,"target":"3/2","certificate":words});
    let out = check(&d).unwrap();
    assert_eq!(out["base"], "1/2");
    assert_eq!(out["radius_term_squared"], "1");
    assert_eq!(out["verdict"], "inconclusive");
    d["target"] = json!("1501/1000");
    assert_eq!(check(&d).unwrap()["verdict"], "refuted");
}
