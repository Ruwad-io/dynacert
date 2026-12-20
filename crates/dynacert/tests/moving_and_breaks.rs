mod common;
use dynacert::api::{call, q};
use serde_json::{json, Value};

#[test]
fn independent_splits_are_different_from_a_single_free_connection() {
    let f = |v: Value| call("polycycle_breaks", &json!({"speeds":v})).unwrap();
    let r = f(json!([1, 2, 2, "8/5", 4, "224/65"]));
    assert_eq!(r["witness"]["prefix_products"], json!(["1/2", "14/13", "5/8", "1"]));
    assert_eq!(r["witness"]["signs_outer_to_inner"], json!([1, -1, 1, -1, 1, -1]));
    assert_eq!(r["seven_parameter_one_break_cyclicity"], 2);
    assert_eq!(r["full_cubic_four_breaks_lower"], 5);
    assert!(r.get("global_upper").is_none());
    let r = f(json!([1, 2, 2, 2, 4, 4]));
    assert_eq!(r["witness"]["resonant_v_direction"], 1);
    assert_eq!(r["full_cubic_four_breaks_lower"], 5);
    let r = f(json!([1, 1, "1/2", 2, 2, 2]));
    assert_eq!(r["resonant_drift_sign"], 0);
    assert_eq!(r["full_cubic_four_breaks_lower"], 5);
    for a in [1, 2] {
        let r = f(json!([a, 1, 1, a, 1, 1]));
        assert_eq!(r["witness"]["quarter_turn"], a > 1);
        assert_eq!(r["full_cubic_four_breaks_lower"], 5);
    }
    let r = f(json!(["1/2", "3/2", "3/2", "3/2", "1/2", "1/2"]));
    assert_eq!(r["seven_parameter_one_break_cyclicity"], 1);
    assert_eq!(r["full_cubic_four_breaks_lower"], 1);
    assert_eq!(f(json!([1, 4, 2, 2, 4, 4]))["proved"], false);
    assert!(call("polycycle_breaks", &json!({"speeds":[1,1,1,1,1,1],"width":"1/10"})).is_err());
}

#[test]
fn singular_and_uncontrolled_changes_are_rejected() {
    let mut d = json!({"target":{"m":1,"box":[[-1,1]],"coefficient_radius":1,
        "P":[[[0,1],[-1,0]]],"Q":[[[1,0],[1,0]]]},
        "matrix":[[1,0],[0,1]],"origin":[0,0],"time":1,
        "root_radius":"1/10","source_radius":"1/100","source":"pushforward",
        "frame":[0,0,0,0,0,0,0,0,0,0]});
    let r = call("cubic_frame", &d).unwrap();
    assert_eq!(r["proved"], true);
    assert_eq!(r["frame_worst"], r["worst"]);
    for i in [0, 4] {
        d["frame"][i] = json!(100);
        assert_eq!(call("cubic_frame", &d).unwrap()["proved"], false);
        d["frame"][i] = json!(0);
    }
    d["frame"] = json!([0, 1]);
    assert!(call("cubic_frame", &d).is_err());
    assert!(call("cubic_chart", &d).is_err());
}

#[test]
fn replay_enlarged_families_and_recheck_the_frame_without_an_lp() {
    let Some(path) = common::data_root("q03-central/compte.json") else { return };
    let read = |s: &str| -> Value {
        let path = common::data_root(s).unwrap();
        serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
    };
    let base: Value = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
    for n in ["q03-oblique", "q03-mobile", "q03-limite", "q03-mixte", "anisotrope", "uniforme", "fixe", "refus"] {
        let mut d = read(&format!("h3-repere-mobile/{n}.json"));
        let saved = read(&format!("h3-repere-mobile/rust/{n}.json"));
        let ok = !matches!(n, "refus" | "q03-limite");
        if n.starts_with("q03") {
            for k in ["P", "Q", "m", "coefficient_radius"] {
                assert_eq!(d["target"][k], base[k]);
            }
            assert_eq!(d["target"]["box"], json!([["-1/1000000", "1/1000000"]]));
            let a = call("cubic_frame", &d).unwrap();
            assert_eq!(a["proved"], ok);
            assert!(q(&a["worst"]).unwrap() > q(&base["coefficient_radius"]).unwrap());
            d["frame"] = saved["frame"].clone();
            let b = call("cubic_frame", &d).unwrap();
            assert!(b.get("lp").is_none());
            assert_eq!(b["proved"], ok);
            assert_eq!(b["frame_worst"], saved["frame_worst"]);
            d["frame"] = json!([0, 0, 0, 0, 0, 0, 0, 0, 0, 0]);
            assert_eq!(call("cubic_frame", &d).unwrap()["proved"], false);
        } else {
            assert_eq!(call("cubic_two", &d).unwrap(), saved);
            assert_eq!(saved["proved"], ok);
        }
    }
}
