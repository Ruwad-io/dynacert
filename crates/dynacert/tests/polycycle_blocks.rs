mod common;
use dynacert::api::call;
use serde_json::{json, Value};

#[test]
fn blocks_and_orientations() {
    let run = |speeds: Value, free: Value| call("polycycle_blocks", &json!({"speeds":speeds,"free":free})).unwrap();
    let data = json!([1, 2, 2, "8/5", 4, "224/65"]);
    let r = run(data.clone(), json!(["top", "right", "bottom"]));
    assert_eq!(r["cyclicity"], 5);
    assert_eq!(r["reverse_time"], true);
    assert_eq!(r["block_products"], json!(["1/2", "28/13", "13/14"]));
    assert_eq!(r["oriented_drift_sign"], -1);
    assert_eq!(run(data.clone(), json!(["left", "bottom", "top"]))["cyclicity"], 4);
    assert_eq!(run(data, json!(["top", "bottom"]))["cyclicity"], 3);
    let h = json!([1, 1, "1/2", 2, 2, 2]);
    let center = run(h.clone(), json!(["bottom", "right", "top"]));
    assert_eq!(center["oriented_drift_sign"], 0);
    assert_eq!(center["cyclicity"], 5);
    assert_eq!(run(h, json!(["bottom", "right"]))["cyclicity"], 3);
    let all = json!([1, 1, 1, 1, 1, 1]);
    assert_eq!(run(all.clone(), json!(["bottom", "left"]))["proved"], false);
    assert_eq!(run(all, json!(["bottom", "left", "right"]))["proved"], false);
}

#[test]
fn proper_domain_and_bad_input() {
    let d = json!({"speeds":[1,1,1,1,1,1],"free":["left","left"]});
    for edges in
        [json!(["left", "left"]), json!(["left"]), json!(["top", "north"]), json!(["top", "right", "bottom", "left"])]
    {
        let mut bad = d.clone();
        bad["free"] = edges;
        assert!(call("polycycle_blocks", &bad).is_err());
    }
    let mut bad = json!({"speeds":[1,3,1,1,1,1],"free":["bottom","left"]});
    assert_eq!(call("polycycle_blocks", &bad).unwrap()["proved"], false);
    bad["width"] = json!(0);
    assert!(call("polycycle_blocks", &bad).is_err());
}

#[test]
fn external_blocks() {
    let Some(dir) = common::data_root("h3-ruptures-blocs") else { return };
    for (name, count) in [
        ("un", 1),
        ("deux", 2),
        ("trois", 3),
        ("trois-hors-resonance", 3),
        ("quatre", 4),
        ("cinq", 5),
        ("identite", 5),
        ("refus", 0),
    ] {
        let file = format!("{name}.json");
        let read = |path| serde_json::from_slice::<Value>(&std::fs::read(path).unwrap()).unwrap();
        let r = call("polycycle_blocks", &read(dir.join(&file))).unwrap();
        assert_eq!(r["proved"], count > 0);
        if count > 0 {
            assert_eq!(r["cyclicity"], count);
        }
        assert_eq!(r, read(dir.join("rust").join(file)));
    }
}
#[test]
fn one_unit_block_with_a_strict_one_sided_complement() {
    let run = |speeds: Value, free: Value| call("polycycle_blocks", &json!({"speeds":speeds,"free":free})).unwrap();
    for v in [json!([1, 1, 3, 5, 2, 1]), json!([1, "13/20", "1/10", "1/5", "13/40", "3/10"])] {
        let r = run(v, json!(["bottom", "top", "left"]));
        assert_eq!(r["cyclicity"], 2);
        assert_eq!(r["method"], "single_unit_block");
    }
    let mixed = run(json!([1, "49/48", 1, "1/4", "49/24", "1/3"]), json!(["bottom", "top", "left"]));
    assert_eq!(mixed["proved"], false);
}
