use dynacert::api::call;
use serde_json::{json, Value};

fn crossing() -> Value {
    json!({"nodes":vec![json!(["3/2","5/2"]);4], "leading_lower":60, "eta":"1/10",
        "sigma":"2/3", "euler_bounds":[1,4,16,64]})
}

#[test]
fn crossing_nodes_allow_collisions_and_rational_powers() {
    let mut d = crossing();
    let r = call("dulac_chain", &d).unwrap();
    assert_eq!(r["proved"], true);
    assert_eq!(r["scope"], "conditional_displacement_zeros");
    assert_eq!(r["zeros_upper_with_multiplicity"], 3);
    assert_eq!(r["coefficient_bounds"], json!(["125/8", "75/4", "15/2", "1"]));
    assert_eq!(r["remainder_cost"], "2197/8");
    assert_eq!(r["powered_gap"], "454700627/51200");
    // The final exponent cancels. Its interval must still be well formed.
    d["nodes"][3] = json!([-9, 81]);
    assert_eq!(call("dulac_chain", &d).unwrap(), r);
    d["nodes"][3] = json!([81, -9]);
    assert!(call("dulac_chain", &d).is_err());
}

#[test]
fn equality_can_have_an_extra_boundary_zero_and_is_never_subdivided() {
    let mut d = json!({"nodes":[[0,0],[1,1]],"leading_lower":1,"eta":"1/4",
        "sigma":"1/2","euler_bounds":["4/3",2]});
    let r = call("dulac_chain", &d).unwrap();
    assert_eq!(r["powered_gap"], "0");
    assert_eq!(r["subdivisions"], 0);
    assert_eq!(r["proved"], false);
    assert!(r.get("zeros_upper_with_multiplicity").is_none());
    for (a, ok) in
        [("99999999999999999999/100000000000000000000", false), ("100000000000000000001/100000000000000000000", true)]
    {
        d["leading_lower"] = json!(a);
        assert_eq!(call("dulac_chain", &d).unwrap()["proved"], ok);
    }
}

#[test]
fn arbitrary_signs_and_absolute_interval_maxima() {
    let r = call(
        "dulac_chain",
        &json!({"nodes":[[-3,1],[-1,2],[-1,-1]],
        "leading_lower":30,"eta":1,"sigma":1,"euler_bounds":[1,2,3]}),
    )
    .unwrap();
    assert_eq!(r["coefficient_bounds"], json!(["6", "5", "1"]));
    assert_eq!(r["remainder_cost"], "19");
    assert_eq!(r["zeros_upper_with_multiplicity"], 2);
}

#[test]
fn order_zero_tests_nonvanishing() {
    let r = call(
        "dulac_chain",
        &json!({"nodes":[[-3,1]],
        "leading_lower":2,"eta":1,"sigma":1,"euler_bounds":[1]}),
    )
    .unwrap();
    assert_eq!(r["zeros_upper_with_multiplicity"], 0);
    assert_eq!(r["coefficient_bounds"], json!(["1"]));
}

#[test]
fn malformed_inputs_and_excess_power_cost_are_errors() {
    for (field, bad) in [
        ("sigma", json!(0)),
        ("sigma", json!("1/4097")),
        ("sigma", json!(4097)),
        ("eta", json!(0)),
        ("eta", json!(2)),
        ("leading_lower", json!(0)),
        ("euler_bounds", json!([1, 1, 1])),
        ("euler_bounds", json!([1, 0, 0, -1])),
        ("nodes", json!([])),
        ("nodes", json!(vec![json!([0, 1]); 66])),
        ("map", json!([])),
        ("eta", json!(0.5)),
    ] {
        let mut d = crossing();
        d[field] = bad;
        assert!(call("dulac_chain", &d).is_err(), "{d}");
    }
    let mut d = crossing();
    d["leading_lower"] = json!("10000000000000000000000");
    d["sigma"] = json!("1/4096");
    assert!(call("dulac_chain", &d).unwrap_err().contains("bit budget"));
}
