mod common;
use dynacert::api::call;
use serde_json::{json, Value};

fn example() -> Value {
    let b = ["1/2", "3/2", "3/2", "3/2", "1/2", "1/2"].map(|v| [v, v]);
    json!({"box":b, "width":"1/16","coefficient_radius":"1/1000000","inward":["1/1000","11/10000"]})
}

#[test]
fn global_with_twenty_independent_errors() {
    let mut d = example();
    let run = |x: &Value| call("polycycle_split", x).unwrap();
    let r = run(&d);
    assert_eq!(r["base_cyclicity"], 1);
    assert_eq!(r["global_count"], 1);
    assert_eq!(r["if_present"], "attracting");
    d["inward"] = json!(["-11/10000", "-1/1000"]);
    assert_eq!(run(&d)["global_count"], 0);
    d["inward"] = json!(["-11/10000", "11/10000"]);
    let r = run(&d);
    assert_eq!(r["global_upper"], 1);
    assert!(r.get("global_count").is_none());
    d["box"].as_array_mut().unwrap().rotate_left(3);
    d["inward"] = json!(["-11/10000", "-1/1000"]);
    let r = run(&d);
    assert_eq!(r["global_count"], 1);
    assert_eq!(r["if_present"], "repelling");
}

#[test]
fn strict_margins_and_local_scope() {
    let mut d = example();
    d["inward"] = json!([0, 0]);
    d["coefficient_radius"] = json!(0);
    assert_eq!(call("polycycle_split", &d).unwrap()["global_count"], 0);
    d["coefficient_radius"] = json!("1/100");
    let r = call("polycycle_split", &d).unwrap();
    assert_eq!(r["base_cyclicity"], 1);
    assert_eq!(r["proved"], false);
    assert!(r.get("global_upper").is_none());
    d["box"] = json!([[1, 1], [2, 2], [2, 2], [1, 1], [2, 2], [2, 2]]);
    let r = call("polycycle_split", &d).unwrap();
    assert_eq!(r["base_proved"], false);
    assert!(r.get("base_cyclicity").is_none());
    d["width"] = json!(0);
    assert!(call("polycycle_split", &d).is_err());
    d = example();
    d["inward"] = json!([1, 0]);
    assert!(call("polycycle_split", &d).is_err());
    d = example();
    d["noise"] = json!(1);
    assert!(call("polycycle_split", &d).is_err());
}

#[test]
fn external_split() {
    let Some(dir) = common::data_root("h3-ruptures-g") else { return };
    for (name, proved) in
        [("ouvertes", true), ("rupture", true), ("inverse", true), ("dehors", true), ("refus", false), ("local", false)]
    {
        let file = format!("{name}.json");
        let read = |path| serde_json::from_slice::<Value>(&std::fs::read(path).unwrap()).unwrap();
        let r = call("polycycle_split", &read(dir.join(&file))).unwrap();
        assert_eq!(r["proved"], proved);
        assert_eq!(r, read(dir.join("rust").join(file)));
    }
}
#[test]
fn the_two_sided_cone_includes_the_zero_limit_without_dividing_by_it() {
    let mut d = json!({"box":[["1/2","1/2"],["3/2","3/2"],["3/2","3/2"],["3/2","3/2"],["1/2","1/2"],["1/2","1/2"]],
        "width":"41/500","relative_radius":"31/5000","amplitude":"7/1000"});
    let r = call("polycycle_cone", &d).unwrap();
    assert_eq!(r["proved"], true);
    assert_eq!(r["one_simple_when_lambda_sign"], 1);
    assert_eq!(r["global_count_otherwise"], 0);
    assert_eq!(r["peak_radius"], "217/5000000");
    assert_eq!(r["hausdorff_squared_over_abs_lambda_upper"], "1681/875");
    d["relative_radius"] = json!("1/160");
    assert_eq!(call("polycycle_cone", &d).unwrap()["proved"], false);
    d["amplitude"] = json!(0);
    assert!(call("polycycle_cone", &d).is_err());
}
