use dynacert::api::call;
use serde_json::{json, Value};

#[test]
fn branching_closed_walk_is_not_an_autonomous_orbit() {
    let d = json!({"task":"verify","resolution":"1/4","noise":0,"map":[[0,[[0,1]]]],"cost":[0,[]],
        "certificate":{"value":0,"potential":[0,0,0,0],"cycle":[1,0,1,2]}});
    assert!(call("squeeze_bound", &d).unwrap_err().contains("simple"));
}

fn coupled(n: usize) -> Value {
    let mut map = vec![json!([0, [[0, -1], [n - 1, "1/16"]]])];
    for j in 1..n {
        map.push(json!([0, [[j - 1, "1/4"]]]));
    }
    json!({"task":"search","resolution":"1/8","noise":"1/256","cost":["1/2",[[0,1]]],"map":map})
}
fn replay(d: &Value) -> Value {
    let out = call("squeeze_bound", d).unwrap();
    let mut v = d.clone();
    v["certificate"] = out["certificate"].clone();
    v["task"] = json!("verify");
    assert_eq!(out, call("squeeze_bound", &v).unwrap());
    out
}
#[test]
fn feedback_does_not_require_a_grid_on_all_coordinates() {
    for n in [2, 16, 128, 1024] {
        let out = replay(&coupled(n));
        assert_eq!(out["outcome"], "proved");
        assert_eq!(out["periodic_radius"], "67/256");
        assert_eq!(out["max_split_coordinates"], 1);
        assert!(out["cover_sizes"][3].as_u64().unwrap() <= 18);
    }
}
#[test]
fn saturation_and_signed_diagnostics() {
    // Saturation occurs BEFORE adding noise. Reversing them misses states below one.
    let mut d = json!({"task":"search","map":[[100,[]]],"cost":[0,[[0,1]]],"noise":"1/4","resolution":"1/8"});
    let out = replay(&d);
    assert_eq!(out["lower"], "3/4");
    assert_eq!(out["periodic_upper"], "7/8");
    d["cost"] = json!([-1, [[0, 1]]]);
    assert_eq!(replay(&d)["outcome"], "not_concluded");
    d["cost"] = json!([0, []]);
    assert_eq!(replay(&d)["lower"], "0");
}
#[test]
fn rejects_bad_witnesses_and_rebuilds_cells() {
    let mut d = coupled(4);
    d["certificate"] = replay(&d)["certificate"].clone();
    d["task"] = json!("verify");
    for key in ["value", "cycle", "potential"] {
        let mut bad = d.clone();
        bad["certificate"][key] = json!(999);
        assert!(call("squeeze_bound", &bad).is_err());
    }
    d["cost"][0] = json!(-1);
    assert!(call("squeeze_bound", &d).is_err());
}
#[test]
fn malformed_and_oversized_inputs() {
    for (key, value) in [
        ("resolution", json!(0)),
        ("noise", json!(-1)),
        ("cost", json!([0, [[2, 1]]])),
        ("task", json!("guess")),
        ("map", json!([])),
    ] {
        let mut d = coupled(2);
        d[key] = value;
        assert!(call("squeeze_bound", &d).is_err());
    }
    let mut d = coupled(20);
    d["noise"] = json!(2);
    assert!(call("squeeze_bound", &d).is_err());
}
#[test]
fn sparse_graph_rejects_non_edge_cycle() {
    let mut d = json!({"task":"search","resolution":"1/8","noise":0,"map":[[0,[[0,-1]]]],"cost":[0,[]]});
    let out = replay(&d);
    d["task"] = json!("verify");
    d["certificate"] = out["certificate"].clone();
    d["certificate"]["cycle"] = json!([0]);
    assert!(call("squeeze_bound", &d).unwrap_err().contains("missing cycle edge"));
}
