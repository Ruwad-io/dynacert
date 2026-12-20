mod common;
use dynacert::api::call;
use serde_json::{json, Value};

fn bounds(v: Value) -> Value {
    call("polycycle_upper", &json!({"speeds":v})).unwrap()
}

#[test]
fn the_drift_orients_the_six_cycle_construction() {
    let a = bounds(json!([1, "277/141", 2, "10/27", "2770/1269", 1]));
    let b = bounds(json!([1, "115/141", "1/2", "10/27", "1150/1269", "1/4"]));
    assert_eq!(a["ratios"], b["ratios"]);
    assert_eq!(a["lower"], 6);
    assert_eq!(a["upper"], 12);
    assert_eq!(b["lower"], 5);
    assert_eq!(b["five_witness"]["reversed"], true);
    assert!(b.get("six_witness").is_none());
}
#[test]
fn identity_and_resonant_masks_do_not_get_an_unrestricted_upper() {
    let id = bounds(json!([1, 2, 2, "3/5", "12/5", "3/2"]));
    let sym = bounds(json!([1, 1, 1, 1, 1, 1]));
    assert_eq!(id["ten_parameter_upper"], 12);
    assert_eq!(sym["resonant_masks"].as_array().unwrap().len(), 14);
    for v in [id, sym] {
        assert_eq!(v["proved"], false);
        assert_eq!(v["lower"], 6);
        assert!(v.get("upper").is_none());
    }
    let same = bounds(json!(["1/2", "3/2", "3/2", "3/2", "1/2", "1/2"]));
    assert_eq!(same["cyclicity"], 1);
    assert!(call("polycycle_upper", &json!({"speeds":[1,1,1,1,1,1],"width":1})).is_err());
}
#[test]
fn recheck_scale_chains_and_refusals() {
    for n in ["six", "miroir", "signe", "cinq", "identite", "symetrique", "deux", "generique", "propre", "invalide"] {
        let Some(f) = common::data_root(&format!("h3-quatre-libres/{n}.json")) else { return };
        let read = |path| serde_json::from_slice::<Value>(&std::fs::read(path).unwrap()).unwrap();
        let saved = read(common::data_root(&format!("h3-quatre-libres/rust/{n}.json")).unwrap());
        let a = call("polycycle_upper", &read(f)).unwrap();
        assert_eq!(a, saved);
        if n == "deux" {
            assert_eq!(a["cyclicity"], 2);
        }
        if n == "miroir" {
            assert_eq!(a["six_witness"]["reversed"], true);
        }
    }
}
