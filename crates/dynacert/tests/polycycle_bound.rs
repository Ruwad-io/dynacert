mod common;
use dynacert::api::call;
use serde_json::{json, Value};

fn example() -> Value {
    json!({"box":[[1,1],[2,2],[2,2],[2,2],[4,4],[4,4]], "width":"1/100000000000000000000"})
}

#[test]
fn saddle_product_crosses_one() {
    let mut d = example();
    let r = call("polycycle_bound", &d).unwrap();
    assert_eq!(r["ratio_product"], json!(["1", "1"]));
    assert_eq!(r["collar_count"], 0);
    let above = "4000000000001/1000000000000";
    let below = "3999999999999/1000000000000";
    d["box"][4] = json!([below, above]);
    let r = call("polycycle_bound", &d).unwrap();
    assert_eq!(r["proved"], true);
    assert_eq!(r["collar_upper"], 1);
    assert_eq!(r["exact_on_necessary_side"], true);
    assert_eq!(r["necessary_product_sign"], 1);
    assert_eq!(r["if_present"], "repelling");
    assert!(r.get("collar_count").is_none());
    d["box"][4] = json!([above, above]);
    assert_eq!(call("polycycle_bound", &d).unwrap()["collar_count"], 1);
    d["box"][4] = json!([below, below]);
    assert_eq!(call("polycycle_bound", &d).unwrap()["collar_count"], 0);
    // Interchange x with y and reverse time, so the cycle attracts.
    d["box"] = json!([[2, 2], [4, 4], [above, above], [1, 1], [2, 2], [2, 2]]);
    let r = call("polycycle_bound", &d).unwrap();
    assert_eq!(r["collar_count"], 1);
    assert_eq!(r["if_present"], "attracting");
}

#[test]
fn center_and_inconclusive_cases() {
    let mut d = example();
    d["width"] = json!("1/100");
    assert_eq!(call("polycycle_bound", &d).unwrap()["proved"], false);
    d["box"] = json!([[1, 1], [2, 2], [2, 2], [1, 1], [2, 2], [2, 2]]);
    let r = call("polycycle_bound", &d).unwrap();
    assert_eq!(r["return_identity_near_boundary"], true);
    assert_eq!(r["interior_isolated_cycles"], 0);
    assert!(r.get("collar_count").is_none());
    d["box"][4] = json!([1, 3]);
    assert_eq!(call("polycycle_bound", &d).unwrap()["proved"], false);
    d["box"][4] = json!([3, 1]);
    assert!(call("polycycle_bound", &d).is_err());
    d["width"] = json!(0);
    assert!(call("polycycle_bound", &d).is_err());
    let mut bad = example();
    bad["constant"] = json!(0);
    assert!(call("polycycle_bound", &bad).is_err());
}

#[test]
fn external_polycycles() {
    let Some(dir) = common::data_root("h3-polycycles-g") else { return };
    for (name, proved) in [
        ("resonance", true),
        ("traversee", true),
        ("centre", true),
        ("indecis", false),
        ("mixte", true),
        ("inverse", true),
    ] {
        let file = format!("{name}.json");
        let read = |path| serde_json::from_slice::<Value>(&std::fs::read(path).unwrap()).unwrap();
        let r = call("polycycle_bound", &read(dir.join(&file))).unwrap();
        assert_eq!(r["proved"], proved);
        assert_eq!(r, read(dir.join("rust").join(file)));
    }
}
#[test]
fn local_cyclicity_is_distinct_from_a_prescribed_collar() {
    let get = |v: Value| call("polycycle_cyclicity", &json!({"box":[[1,1],[2,2],[2,2],[1,1],v,[2,2]]})).unwrap();
    let centre = get(json!([2, 2]));
    assert_eq!(centre["minimum_cyclicity"], 1);
    let varying = get(json!([2, 3]));
    assert_eq!(varying["ratio_product"], json!(["1", "4/3"]));
    assert_eq!(varying["maximum_cyclicity"], 1);
    assert_eq!(varying["minimum_cyclicity"], 0);
    assert_eq!(get(json!([3, 5]))["maximum_cyclicity"], 0);
    assert_eq!(get(json!([1, 2]))["proved"], false);
    assert!(call("polycycle_cyclicity", &example()).is_err());
}
