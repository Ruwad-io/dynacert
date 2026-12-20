use dynacert::api::call;
use serde_json::{json, Value};

fn example() -> Value {
    // At lambda=0 the nonlinear term is (a+x)*u^3 on the first axis.
    // The first focal value vanishes transversely at x=-a.
    json!({"m":1,"P":[[[0,1],[-1,0]],[[1,0],[0,1]],[[3,0],["1/80",0]]],
        "Q":[[[1,0],[1,0]],[[0,1],[0,1]]],
        "coefficient_radius":"1/20","slice":[["P",3,0,0,"1/40"]]})
}
#[test]
fn transverse_zero_and_failed_inclusion() {
    let mut d = example();
    let r = call("focal_submersion", &d).unwrap();
    assert_eq!(r["proved"], true);
    assert_eq!(r["rank"], 1);
    let z = &r["krawczyk"][0];
    assert!(z[0].as_f64().unwrap() <= -0.0125 && z[1].as_f64().unwrap() >= -0.0125);
    for width in ["1/80", "1/100"] {
        d["slice"][0][4] = json!(width);
        let r = call("focal_submersion", &d).unwrap();
        assert_eq!(r["proved"], false);
        assert!(r["rank"].is_null());
    }
}
#[test]
fn require_admissible_cartesian_slice() {
    let mut d = example();
    for row in [json!(["Q", 1, 0, 0, "1/40"]), json!(["P", 3, 0, "1/20", "1/40"]), json!(["P", 3, 0, 0, 0])] {
        d["slice"] = json!([row]);
        assert!(call("focal_submersion", &d).is_err());
    }
    let mut d = example();
    d["slice"] = json!([d["slice"][0], d["slice"][0]]);
    assert!(call("focal_submersion", &d).is_err());
    let mut d = example();
    d["Q"][0][1][0] = json!(2);
    assert!(call("focal_submersion", &d).is_err());
}
