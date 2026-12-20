mod common;
use dynacert::api::call;
use serde_json::{json, Value};

fn bounds(v: Value) -> Value {
    call("polycycle_partial", &json!({"speeds":v})).unwrap()
}

#[test]
fn reciprocal_pair_adjacent_or_not() {
    for (speeds, mask) in [
        (json!([1, 1, 3, 5, 2, 1]), 3),
        (json!([1, 1, 2, 5, 2, 1]), 5),
        (json!([1, "13/20", "1/10", "1/5", "13/40", "3/10"]), 3),
    ] {
        let v = bounds(speeds);
        assert_eq!(v["resonant_masks"], json!([mask]));
        assert_eq!(v["candidate_masks"].as_array().unwrap().len(), 3);
        assert_eq!(v["cyclicity"], 3);
    }
    let one = bounds(json!([1, "4/3", 3, 5, "4/3", 1]));
    assert_eq!(one["candidate_masks"], json!([1]));
    assert_eq!(one["cyclicity"], 2);
    let common = bounds(json!(["1/2", "3/2", "3/2", "3/2", "1/2", "1/2"]));
    assert_eq!(common["candidate_masks"], json!([]));
    assert_eq!(common["cyclicity"], 1);
}

#[test]
fn triple_and_failures() {
    let v = bounds(json!([1, "7/5", 2, 5, "14/5", 3]));
    assert_eq!(v["resonant_masks"], json!([7]));
    assert_eq!(v["lower"], 4);
    assert_eq!(v["upper"], 6);
    let mixed = bounds(json!([1, "49/48", 1, "1/4", "49/24", "1/3"]));
    assert_eq!(mixed["unresolved_masks"], json!([3]));
    assert_eq!(mixed["lower_proved"], true);
    for v in [mixed, bounds(json!([1, 1, 1, 1, 1, 1])), bounds(json!([1, 4, 2, 2, 4, 4]))] {
        assert_eq!(v["proved"], false);
        assert!(v.get("upper").is_none());
    }
    assert!(call("polycycle_partial", &json!({"speeds":[1,1,3,5,2,1],"width":1})).is_err());
}

#[test]
fn recheck_partial() {
    for n in "faible paire opposee inverse multiple triple melange total generique invalide".split_whitespace() {
        let Some(f) = common::data_root(&format!("h3-resonances-partielles/{n}.json")) else { return };
        let read = |path| serde_json::from_slice::<Value>(&std::fs::read(path).unwrap()).unwrap();
        let saved = read(common::data_root(&format!("h3-resonances-partielles/rust/{n}.json")).unwrap());
        assert_eq!(call("polycycle_partial", &read(f)).unwrap(), saved);
    }
}
