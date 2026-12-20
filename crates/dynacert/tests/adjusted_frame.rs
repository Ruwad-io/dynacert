mod common;
use dynacert::api::{call, q};
use serde_json::{json, Value};

#[test]
fn parameter_budget_is_independent_of_the_residual() {
    let mut d = json!({"target":{"m":1,"box":[[-1,1]],"coefficient_radius":1,
        "P":[[[0,1],[-1,0]]],"Q":[[[1,0],[1,0]]]},
        "matrix":[[1,0],[0,1]],"origin":[0,0],"time":1,
        "root_radius":"1/10","source_radius":"1/100","source":"pushforward",
        "source_box":[["-49383/50000","49383/50000"]],"frame":[0,0,0,0,0,0,0,0,0,0,1,0]});
    let result = call("cubic_frame", &d).unwrap();
    assert_eq!(result["proved"], true);
    assert_eq!(result["parameter_error"], "617/50000");
    d["frame"][11] = json!("-1/1000");
    assert_eq!(call("cubic_frame", &d).unwrap()["proved"], false);
    d["source_box"] = json!([[-2, 1]]);
    assert!(call("cubic_frame", &d).is_err());
    d.as_object_mut().unwrap().remove("source_box");
    assert!(call("cubic_frame", &d).is_err());
}

#[test]
fn exact_replay_of_the_adjusted_q03_boxes() {
    let Some(file) = common::data_root("q03-central/compte.json") else { return };
    let read = |path| serde_json::from_slice::<Value>(&std::fs::read(path).unwrap()).unwrap();
    let base = read(file);
    for n in ["central", "oblique", "complet", "mixte", "bord", "echec", "etendu-central", "etendu-oblique"] {
        let mut d = read(common::data_root(&format!("h3-rayons-adaptes/{n}.json")).unwrap());
        let mut saved = read(common::data_root(&format!("h3-rayons-adaptes/rust/{n}.json")).unwrap());
        for k in ["P", "Q", "m", "coefficient_radius"] {
            assert_eq!(d["target"][k], base[k]);
        }
        if n.starts_with("etendu-") {
            assert_eq!(d["target"]["box"], json!([["-12/10000000", "12/10000000"]]));
            assert_eq!(d["source_box"], json!([["-11987/10000000000", "11987/10000000000"]]));
        } else {
            assert_eq!(d["target"]["box"], json!([["-1/1000000", "1/1000000"]]));
        }
        assert_eq!(saved["proved"], !matches!(n, "bord" | "echec"));
        let search = call("cubic_frame", &d).unwrap();
        assert_eq!(search["proved"], saved["proved"]);
        d["frame"] = saved["frame"].clone();
        saved.as_object_mut().unwrap().remove("lp");
        let r = call("cubic_frame", &d).unwrap();
        assert_eq!(r, saved);
        if n == "bord" {
            assert_eq!(r["reason"], "parameter image leaves target box");
        } else {
            assert_eq!(q(&r["frame_worst"]).unwrap() <= q(&base["coefficient_radius"]).unwrap(), n != "echec");
        }
    }
}
#[test]
fn extension_joins_the_certified_interval() {
    let Some(_) = common::data_root("q03-suite-k4/half202.json") else { return };
    let read = |name: &str| {
        serde_json::from_slice::<Value>(&std::fs::read(common::data_root(&format!("{name}.json")).unwrap()).unwrap())
            .unwrap()
    };
    let new = |name: &str| read(&format!("h3-rayons-adaptes/{name}"));
    let mut half = read("q03-suite-k4/half202");
    half["box"] = json!([["-12/10000000", "12/10000000"]]);
    assert_eq!(new("demi"), half);
    let r = call("polar_barrier", &half).unwrap();
    assert_eq!(r["proved"], true);
    assert!(r["half_turn"]["variation_upper"].as_f64().unwrap() < 3.952);
    for (side, a, b, orig) in [("moins", -12, -10, "s-10"), ("plus", 10, 12, "s8")] {
        let interval = json!([[format!("{a}/10000000"), format!("{b}/10000000")]]);
        for (part, base, num) in
            [("avant", "avant", 410), ("chaine", "chaine", 132), ("fin", "fin0", 4), ("sep", orig, 0)]
        {
            let mut d = read(&format!("q03-suite-k4/robuste/{base}"));
            let key = if num == 0 { "box" } else { "q" };
            d[key] = interval.clone();
            assert_eq!(d, new(&format!("{part}-{side}")));
            let saved = new(&format!("rust/{part}-{side}"));
            assert_eq!(saved["outcome"], "proved");
            if num == 0 {
                let replay = call("separatrix_loop", &d).unwrap();
                assert_eq!(replay["outcome"], "proved");
                assert!(replay["x_stable"][1].as_f64().unwrap() < 465.635);
            } else {
                let arcs = saved["arcs"].as_array().unwrap();
                assert_eq!(arcs.len(), num);
                assert!(arcs.iter().all(|v| v["proved"] == true && v["clearance"].as_f64().unwrap() > 1.86e-6));
            }
        }
    }
}
