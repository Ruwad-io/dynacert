use dynacert::api::call;
use rug::Rational;
use serde_json::{json, Value};
fn solve(d: &Value) -> Value {
    call("modal_floor", d).unwrap()
}
fn test_bounds(d: Value, sign: &str) {
    let r = solve(&d);
    assert_eq!(r["verdict"], sign, "{r}");
    let mut v = d;
    v["task"] = json!("verify");
    v["certificate"] = r["certificate"].clone();
    assert_eq!(solve(&v), r);
}
#[test]
fn conic_and_diagonal() {
    for (x, sign) in [("101/100", "positive"), ("99/100", "negative")] {
        test_bounds(json!({"task":"search","diagonal":[x,x],"channels":[[[1,0],[0,1]]]}), sign);
    }
    test_bounds(json!({"task":"search","diagonal":[3,0],"channels":[]}), "zero");
    test_bounds(
        json!({"task":"search","diagonal":[3,4,5],"channels":[[[1,1,0],[0,0,1]],[[0,1,0],[1,0,1]]]}),
        "positive",
    );
}
#[test]
fn contact_and_rejections() {
    let d = json!({"task":"verify","diagonal":[1,1],"channels":[[[1,0],[0,1]]],"certificate":{"multipliers":[1],"mass":[1,1]}});
    assert_eq!(solve(&d)["verdict"], "zero");
    let mut weak = d.clone();
    weak["certificate"] = json!({"multipliers":[2],"mass":[1,0]});
    assert_eq!(solve(&weak)["verdict"], "inconclusive");
    for (path, x) in [
        ("/certificate/multipliers/0", json!(0)),
        ("/channels/0/0/0", json!(-1)),
        ("/certificate/mass", json!([0, 0])),
        ("/certificate/mass", json!([-1, 2])),
        ("/diagonal", json!([1])),
        ("/certificate", json!({"multipliers":[1],"mass":[1,1],"verdict":"zero"})),
    ] {
        let mut bad = d.clone();
        *bad.pointer_mut(path).unwrap() = x;
        assert!(call("modal_floor", &bad).is_err());
    }
}
#[test]
fn single_block_irrational() {
    let d = json!({"task":"search","diagonal":[3],"channels":[[[1],[2]]]});
    let r = solve(&d);
    let q = |x: &str| r[x].as_str().unwrap().parse::<Rational>().unwrap();
    let l = q("lower");
    let u = q("upper");
    assert!(l > 0 && u < 1 && l <= u);
    assert!((Rational::from(3) - l).square() >= 8);
    assert!((Rational::from(3) - u).square() <= 8);
}

#[test]
fn continuous_allocation() {
    for (c, sign) in [("201/100", "positive"), ("199/100", "negative")] {
        test_bounds(json!({"task":"search","diagonal":[-1,-1],"channels":[],"controls":[[c,0],[0,c]]}), sign);
    }
    let mut d = json!({"task":"verify","diagonal":[0,0,-1],"channels":[[[1,0,0],[0,1,0]]],"controls":[[2,2,0],[0,0,2]],"certificate":{"mass":[1,1,2],"multipliers":[1],"shares":[1,1]}});
    assert_eq!(solve(&d)["verdict"], "zero");
    d["certificate"]["shares"] = json!([0, 0]);
    assert!(call("modal_floor", &d).is_err());
}
