mod common;
use dynacert::api::{call, q};
use serde_json::{json, Value};

fn chart() -> Value {
    json!({"target":{"m":1,"P":[[[0,1],[-1,0]],[[1,0],[0,1]]],
            "Q":[[[1,0],[1,0]],[[0,1],[0,1]]],"box":[["-1/4","1/4"]],"coefficient_radius":"1/50"},
           "matrix":[[1,0],[0,1]],"origin":[0,0],"time":1,"source":"pushforward",
           "source_radius":"1/100","root_radius":"1/50"})
}
#[test]
fn constants_are_removed_only_after_contraction() {
    let mut d = chart();
    let r = call("cubic_chart", &d).unwrap();
    assert_eq!(r["proved"], true);
    assert_eq!(r["shift_bounds"].as_array().unwrap().len(), 18);
    // Without a strict inclusion of the root box no transfer is allowed.
    d["root_radius"] = json!("1/100");
    assert_eq!(call("cubic_chart", &d).unwrap()["root"], false);
    d = chart();
    d["source"] = r["source"].clone();
    assert_eq!(call("cubic_chart", &d).unwrap(), r);
    d["source"]["P"].as_array_mut().unwrap().push(json!([[0, 0], [1, 0]]));
    assert_eq!(call("cubic_chart", &d).unwrap()["proved"], false);
}
#[test]
fn exact_frame_round_trip() {
    let mut d = chart();
    d["target"]["P"].as_array_mut().unwrap().push(json!([[2, 1], ["7/13", "11/17"]]));
    d["matrix"] = json!([[2, 1], [3, -1]]);
    d["origin"] = json!([1, 2]);
    d["time"] = json!("5/2");
    d["source_radius"] = json!(0);
    let r = call("cubic_chart", &d).unwrap();
    assert_eq!(r["proved"], true);
    d["source"] = r["source"].clone();
    assert_eq!(call("cubic_chart", &d).unwrap(), r);
    d["matrix"] = json!([[2, 1], [4, 2]]);
    assert!(call("cubic_chart", &d).is_err());
}
#[test]
fn a_global_ring_and_failed_identities() {
    let mut d = json!({"vars":["x","y"],"P":"-y+x*(1-x^2-y^2)","Q":"x+y*(1-x^2-y^2)",
    "linear":"x","weight":2,"sign":-1,"circles":[{"center":[0,0],"radius_squared":1,"extent":2,"angular":1}]});
    assert_eq!(call("darboux_rings", &d).unwrap()["reason"], "Darboux identity");
    d["P"] = json!("-y+x*(1-x^2-y^2)");
    d["Q"] = json!("x");
    // Pure x damping vanishes at x=0, yet no orbit is confined to this line.
    let r = call("darboux_rings", &d).unwrap();
    assert_eq!(r["global_count"], 1);
    assert_eq!(r["stability"], "attracting");
    d["circles"][0]["angular"] = json!(-1);
    assert_eq!(call("darboux_rings", &d).unwrap()["reason"], "angular identity");
    d["linear"] = json!("0");
    assert!(call("darboux_rings", &d).is_err());
}
#[test]
fn fourier_cancellation_and_variance() {
    let mut d = json!({"P":["9/8000","-3/2","-7/8000","-1/2"],"Q":["3/2","9/8000","1/2","-7/8000"],
      "delta":"1/1000","coefficient_radius":"1/2000000"});
    let r = call("homogeneous_fold", &d).unwrap();
    assert_eq!(r["global_maximum"], 2);
    assert_eq!(r["b_nominal_variance"], "1/8");
    assert_eq!(r["two_simple_at"], "-1/1000000");
    d["P"] = json!(["1/8000", -1, "1/8000", -1]);
    d["Q"] = json!([1, "1/8000", 1, "1/8000"]);
    let r = call("homogeneous_fold", &d).unwrap();
    assert_eq!(r["b_nominal_variance"], "0");
    assert_eq!(r["proved"], false);
    d["delta"] = json!("1/999");
    assert!(call("homogeneous_fold", &d).is_err());
}
#[test]
fn match_all_external_cubic_witnesses() {
    if common::data_root("h3-transfert").is_none() {
        return;
    }
    let read = |name: &str| -> Value {
        let file = common::data_root(&format!("{name}.json")).unwrap();
        serde_json::from_slice(&std::fs::read(file).unwrap()).unwrap()
    };
    let original = read("q03-central/compte");
    for (name, cmd, ok) in [
        ("vingt", "cubic_chart", true),
        ("oblique", "cubic_chart", true),
        ("debordement", "cubic_chart", false),
        ("deux", "darboux_rings", true),
        ("poids-nul", "darboux_rings", false),
        ("emboites", "homogeneous_fold", true),
        ("moments-refus", "homogeneous_fold", false),
    ] {
        let d = read(&format!("h3-transfert/{name}"));
        let r = call(cmd, &d).unwrap();
        assert_eq!(r["proved"], ok);
        assert_eq!(r, read(&format!("h3-transfert/rust/{name}")));
        if cmd == "cubic_chart" {
            for key in ["m", "P", "Q", "coefficient_radius"] {
                assert_eq!(d["target"][key], original[key]);
            }
            assert_eq!(r["box"], json!([["-1/1000000", "1/1000000"]]));
            assert_eq!(r["root"], true);
            assert_eq!(q(&r["worst"]).unwrap() <= q(&original["coefficient_radius"]).unwrap(), ok);
        }
    }
}

#[test]
fn moving_center_and_linear_normalization_do_not_preserve_a_fixed_fold_curve() {
    let tiny = |n| format!("1/1{}", "0".repeat(n));
    let mut d = json!({"P":["9/8000","-3/2","-7/8000","-1/2"],"Q":["3/2","9/8000","1/2","-7/8000"],
      "delta":"1/1000","coefficient_radius":"3/10000000",
      "lower_radii":[tiny(75),"1/1000000000",tiny(73)]});
    let r = call("cubic_two", &d).unwrap();
    assert_eq!(r["proved"], true);
    assert_eq!(r["global_maximum"], 2);
    assert_eq!(r["two_simple_at"], "-1/2000000");
    assert!(r.get("unique_fold_open").is_none());
    assert!(call("homogeneous_fold", &d).is_err());
    d["lower_radii"] = json!([0, 0, tiny(72)]);
    let r = call("cubic_two", &d).unwrap();
    assert_eq!(r["unique_fold_open"], json!(["-1/500", "-1/1000000"]));
    d["lower_radii"] = json!([0, 0, tiny(70)]);
    assert_eq!(call("cubic_two", &d).unwrap()["proved"], true);
    d["lower_radii"] = json!([0, 0, "44/1000000000"]);
    assert_eq!(call("cubic_two", &d).unwrap()["proved"], true);
    for num in [45, 178] {
        d["lower_radii"] = json!([0, 0, format!("{num}/1000000000")]);
        assert_eq!(call("cubic_two", &d).unwrap()["proved"], true);
    }
    d["lower_radii"] = json!([0, 0, "179/1000000000"]);
    assert_eq!(call("cubic_two", &d).unwrap()["proved"], false);
    d["lower_radii"] = json!([tiny(8), tiny(8), tiny(8)]);
    d["coefficient_radius"] = json!(tiny(8));
    let r = call("cubic_two", &d).unwrap();
    assert_eq!(r["global_maximum"], 2);
    assert_eq!(r["two_simple_at"], "-1/2000000");
    assert!(r.get("unique_fold_open").is_none());
    d["lower_radii"] = json!([0, "1/10", 0]);
    assert_eq!(call("cubic_two", &d).unwrap()["proved"], false);
    d["lower_radii"] = json!([0, -1, 0]);
    assert!(call("cubic_two", &d).is_err());
}
#[test]
fn separate_degree_budgets_are_applied_before_translation() {
    let mut d = json!({"target":{"m":1,"P":[[[0,1],[-1,0]]],"Q":[[[1,0],[1,0]]],
        "box":[[-1,1]],"coefficient_radius":"1/10"},
        "matrix":[[1,0],[0,1]],"origin":[1,0],"time":1,"source":"pushforward",
        "source_radius":[0,0,0,"1/100"],"root_radius":"1/50"});
    let r = call("cubic_chart", &d).unwrap();
    assert_eq!(r["root"], true);
    assert!(q(&r["mapping_bound"]).unwrap() >= q(&json!("1/100")).unwrap());
    assert_eq!(r["source_radius"], json!(["0", "0", "0", "1/100"]));
    for v in [json!([0, 0, 0]), json!([0, -1, 0, 0])] {
        d["source_radius"] = v;
        assert!(call("cubic_chart", &d).is_err());
    }
}

#[test]
fn enlarged_physical_boxes_use_the_original_q03_target() {
    let Some(path) = common::data_root("q03-central/compte.json") else { return };
    let base: Value = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
    for (name, ok) in [("q03-vingt", true), ("q03-oblique", true), ("q03-limite", false)] {
        let read = |prefix: &str| -> Value {
            let path = common::data_root(&format!("h3-rayons-g/{prefix}{name}.json")).unwrap();
            serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
        };
        let d = read("");
        for key in ["P", "Q", "coefficient_radius", "m"] {
            assert_eq!(d["target"][key], base[key]);
        }
        assert_eq!(d["target"]["box"], json!([["-1/1000000", "1/1000000"]]));
        let r = call("cubic_chart", &d).unwrap();
        assert_eq!(r, read("rust/"));
        assert_eq!(r["proved"], ok);
    }
}
