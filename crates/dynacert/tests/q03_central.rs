//! External data for the signed wall, the outer monotone graph and the
//! transverse weak focus. The exclusion of larger cuts is a separate lemma.
mod common;
use dynacert::api::call;
use serde_json::{json, Value};

fn read(name: &str) -> Value {
    let p = common::data_root(name).expect("set DYNACERT_DATA");
    serde_json::from_slice(&std::fs::read(p).unwrap()).unwrap()
}
fn inputs() -> Value {
    let d = read("q03-central/compte.json");
    let g = read("q03-suite-k4/robuste/pente.json");
    let f = read("q03-central/foyer.json");
    let w = read("q03-central/mur.json");
    for key in ["m", "P", "Q", "coefficient_radius"] {
        assert_eq!(d[key], g[key]);
        assert_eq!(d[key], f[key]);
    }
    for (key, v) in w.as_object().unwrap() {
        assert_eq!(d[key], *v);
    }
    for key in ["box", "lambda0", "alpha", "segments", "ray"] {
        assert_eq!(d["outer"][key], g[key]);
    }
    assert_eq!(d["slice"], f["slice"]);
    assert_eq!(d["box"], json!([["-1/200000000", "1/200000000"]]));
    assert_eq!(d["coefficient_radius"], "1/1000000000");
    d
}
#[test]
fn match_the_outer_graph_and_test_the_five_focal_values() {
    if common::data_root("q03-central").is_none() {
        return;
    }
    let mut d = inputs();
    let r = call("focal_submersion", &d).unwrap();
    assert_eq!(r["proved"], true);
    assert_eq!(r["rank"], 5);
    for a in r["krawczyk"].as_array().unwrap() {
        assert!(a[0].as_f64().unwrap() > -8.01e-13 && a[1].as_f64().unwrap() < 8.01e-13);
    }
    d["outer"]["segments"][0][0] = json!("261/1000");
    assert!(call("return_count", &d).is_err());
}
#[test]
#[ignore = "full signed and outer return calculations require DYNACERT_DATA"]
fn verify_signed_and_monotone_counts() {
    let d = inputs();
    let r = call("return_count", &d).unwrap();
    assert_eq!(r["proved"], true);
    assert_eq!(r["sharp"], true);
    assert_eq!(r["cycle_bound"], 6);
    assert_eq!(r["joint"], "13/50");
    assert_eq!(r["positive_cutoff"], "9/20");
    assert_eq!(r["outer"]["stability"], "repelling");
    let w = &r["wall"];
    assert_eq!(w["segments"][0]["segment"][0], "-13/50");
    assert!(w["paired_margin"].as_f64().unwrap() > 0.00842);
    assert!(w["segments"].as_array().unwrap().iter().all(|s| s["jet"][13][0].as_f64().unwrap() > 0.04887));
}
