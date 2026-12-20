//! Quadratic centre locus. Keep immutable public examples small and test malformed proofs too.
use dynacert::api::call;
use serde_json::{json, Value};

fn normalized() -> Value {
    serde_json::from_str(include_str!("data/centre_normalized.json")).unwrap()
}

#[test]
fn three_strata_with_smooth_non_graph_component() {
    let v = call("bautin_closed", &normalized()).unwrap();
    assert_eq!(v["outcome"], "proved", "{v}");
    for (i, q) in ["-2", "-2/3", "5/4"].iter().enumerate() {
        assert_eq!(v["parts"][i + 3]["multiplier"], *q);
    }
    assert_eq!(v["parts"][6]["radical"]["ok"], true);
}

#[test]
fn generic_cubic_integral_with_nonconstant_speed() {
    let mut d: Value = serde_json::from_str(include_str!("data/centre_generic.json")).unwrap();
    assert_eq!(call("centre_darboux", &d).unwrap()["outcome"], "proved");
    d["curves"][0]["K"] = json!("p*x");
    assert_eq!(call("centre_darboux", &d).unwrap()["outcome"], "not_concluded");
}

#[test]
fn generic_zero_mixed_term() {
    let mut d: Value = serde_json::from_str(include_str!("data/centre_zero_mixed.json")).unwrap();
    assert_eq!(call("centre_darboux", &d).unwrap()["outcome"], "proved");
    d["curves"][0]["f"] = json!("1+4*(a*y+c*x)");
    assert_eq!(call("centre_darboux", &d).unwrap()["outcome"], "not_concluded");
}

#[test]
fn reject_false_triangular_equivalence_or_corrupt_component_proof() {
    for (pointer, bad) in [
        ("/cover/intersection_basis/2", json!("e*(2*a+1)*(d^2+e^2-2)")),
        ("/radical/components/2/unit/generators/2", json!(1)),
        ("/components/2/curves/0/a", json!(2)),
        ("/radical/elimination/cofactors/9/2", json!(0)),
    ] {
        let mut d = normalized();
        *d.pointer_mut(pointer).unwrap() = bad;
        assert_eq!(call("bautin_closed", &d).unwrap()["outcome"], "not_concluded", "{pointer}");
    }
}

#[test]
fn unrelated_radicals_and_missing_components_are_not_proofs() {
    for (pointer, bad) in [
        ("/radical/components/2/generators/1", json!("a-3")),
        ("/components", json!([])),
        ("/cover/intersection_basis/1", json!("x")),
        ("/radical", Value::Null),
        ("/vars/2", json!("x")),
    ] {
        let mut d = normalized();
        *d.pointer_mut(pointer).unwrap() = bad;
        assert!(call("bautin_closed", &d).is_err(), "{pointer}");
    }
}
