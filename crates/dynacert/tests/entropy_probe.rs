use dynacert::api;
use serde_json::{json, Value};

fn run(d: &Value) -> Result<Value, String> {
    api::call("entropy_probe", d)
}
fn flip() -> Value {
    json!({"task":"search","mode":"bilateral","radius":0,"variation":0,
        "image_error":0,"site_error":0,"shadow_step":0,"shadow_radius":0,
        "expansivity":"1/2","site_distance":[[0,1],[1,0]],"image_distance":[[1,0],[0,1]]})
}

#[test]
fn periodic_and_duplicate_sites() {
    let mut d = flip();
    let report = run(&d).unwrap();
    assert_eq!(report["certificate"]["case"], "zero_entropy");
    assert_eq!(report["certificate"]["recurrent_points_upper"], 2);
    d["task"] = json!("verify");
    d["certificate"] = report["certificate"].clone();
    assert_eq!(run(&d).unwrap(), report);
    d["certificate"]["recurrent_points_upper"] = json!(1);
    assert!(run(&d).is_err());
    d["task"] = json!("search");
    d["image_distance"] = json!([[0, 0], [0, 0]]);
    d["site_distance"] = d["image_distance"].clone();
    assert_eq!(run(&d).unwrap()["certificate"]["recurrent_points_upper"], 1);
}

#[test]
fn shift_with_noisy_readings() {
    // All four-bit rays with a zero tail in the binary shift, metric 2^(-first discrepancy).
    let table = |shift: bool| -> Vec<Vec<String>> {
        (0u32..16)
            .map(|i| {
                (0u32..16)
                    .map(|j| {
                        let x = (if shift { 2 * i % 16 } else { i }) ^ j;
                        if x == 0 {
                            "0".to_string()
                        } else {
                            format!("1/{}", 8u32 >> x.ilog2())
                        }
                    })
                    .collect()
            })
            .collect()
    };
    let mut d = json!({"task":"search","mode":"forward","radius":"1/16","variation":"1/8",
        "image_error":"1/64","site_error":0,"shadow_step":"7/32","shadow_radius":"1/8",
        "expansivity":"3/4","site_distance":table(false),"image_distance":table(true)});
    let report = run(&d).unwrap();
    assert_eq!(report["certificate"]["case"], "positive_entropy");
    assert_eq!(report["certificate"]["period"], 1);
    d["task"] = json!("verify");
    d["certificate"] = report["certificate"].clone();
    assert_eq!(run(&d).unwrap(), report);
    d["certificate"]["pair"] = json!([0, 0]);
    assert!(run(&d).is_err());
}

#[test]
fn insufficient_scale_and_malformed_input() {
    let mut d = flip();
    d["shadow_radius"] = json!("1/8");
    assert_eq!(run(&d).unwrap()["verdict"], "not_concluded");
    d["shadow_radius"] = json!(0);
    d["image_error"] = json!("1/10");
    assert_eq!(run(&d).unwrap()["verdict"], "not_concluded");
    d["image_error"] = json!(0);
    d["site_distance"][0][1] = json!(2);
    assert!(run(&d).is_err());
    d["site_distance"] = json!([[], []]);
    assert!(run(&d).is_err());
    d["site_distance"] = json!([]);
    assert!(run(&d).is_err());
}
