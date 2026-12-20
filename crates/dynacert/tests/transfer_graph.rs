//! Discovery from a whole rectangle. Replay must work without the LP.
use dynacert::api::{call, q};
use serde_json::{json, Value};

fn branches() -> Value {
    json!({"active":1, "weights":[1,"1/20"],
        "map":[[[-4,[]],[4,[0,0]],["1/4",[1]]],[["1/5",[0]],["1/3",[1]]]],
        "domain":[["-5/4","5/4"],["-1/2","1/2"]], "shape":[5]})
}

fn checked(mut request: Value) -> Value {
    let out = call("transfer_graph", &request).unwrap();
    assert_eq!(out["outcome"], "proved", "{out}");
    assert_eq!(out["scope"], "two_sided_orbits_in_domain");
    assert_eq!(out["subdivisions"], 0);
    assert_eq!(out["empty"], false);
    assert!(q(&out["outer_ratio"]).unwrap() < 1);
    request["witness"] = out["witness"].clone();
    assert_eq!(call("transfer_graph", &request).unwrap(), out);
    assert_eq!(call("transfer_bound", &request["witness"]).unwrap(), out["report"]);
    out
}

#[test]
fn infer_the_full_shift_and_trim_unreachable_cells() {
    let out = checked(branches());
    assert_eq!(out["grid_cells"], 5);
    assert_eq!(out["retained"], json!([0, 4]));
    assert_eq!(out["edges"], json!([[0, 0], [0, 1], [1, 0], [1, 1]]));
    assert_eq!(out["exclusion_gap"], "1/8");
    assert_eq!(out["witness"]["boxes"][0]["center"], json!(["-1", "0"]));
    assert_eq!(out["witness"]["boxes"][1]["backward"], json!(["1/8"]));
}

#[test]
fn previous_symbol_is_recovered_without_a_transition_list() {
    let out = checked(json!({"active":2, "weights":[1,"1/2","1/20"],
        "map":[[[-4,[]],[4,[0,0]],["1/4",[2]]],[[1,[0]]],[["1/5",[0]],["1/3",[2]]]],
        "domain":[["-5/4","5/4"],["-3/2","3/2"],["-1/2","1/2"]], "shape":[5,3]}));
    assert_eq!(out["retained"], json!([0, 2, 12, 14]));
    assert_eq!(out["edges"], json!([[0, 0], [0, 2], [1, 0], [1, 2], [2, 1], [2, 3], [3, 1], [3, 3]]));
}

#[test]
fn a_directed_acyclic_envelope_proves_escape_without_a_solver() {
    let data = json!({"active":1,"weights":[1],"map":[[[1,[]],[1,[0]]]],
        "domain":[[0,3]],"shape":[6]});
    let out = call("transfer_graph", &data).unwrap();
    assert_eq!(out["outcome"], "proved");
    assert_eq!(out["empty"], true);
    assert_eq!(out["exit_steps_upper"], 6);
    // Closed cells retain adjacent contact edges, giving three pruning rounds.
    assert_eq!(out["pruning_rounds"], 3);
    assert!(out.get("witness").is_none());
}

#[test]
fn a_small_true_certificate_cannot_hide_a_second_fixed_point() {
    let map = json!([[[1, [0, 0]]]]);
    let w = json!({"active":1,"weights":[1],"map":map,"edges":[[0,0]],
        "boxes":[{"center":[0],"radius":["1/4"],"backward":[],"error":[0]}],
        "certificate":{"value":0,"cycle":[0],"potential":[0]}});
    assert_eq!(call("transfer_bound", &w).unwrap()["outcome"], "proved");
    let mut d = json!({"active":1,"weights":[1],"map":map,"domain":[[-1,1]],"shape":[1],"witness":w});
    let out = call("transfer_graph", &d).unwrap();
    assert_eq!(out["outcome"], "not_concluded");
    assert_eq!(out["outer_ratio"], "2");
    assert!(out.get("report").is_none());
    d["domain"] = json!([["-1/2", "1/2"]]);
    let out = call("transfer_graph", &d).unwrap();
    assert_eq!(out["outer_ratio"], "1");
    assert_eq!(out["outcome"], "not_concluded");
    assert_eq!(out["subdivisions"], 0);
    d["domain"] = json!([["-1/3", "1/3"]]);
    assert_eq!(call("transfer_graph", &d).unwrap()["outcome"], "proved");
    d["domain"] = json!([["-1/5", "1/5"]]);
    assert!(call("transfer_graph", &d).is_err());
}

#[test]
fn equality_in_the_edge_test_is_not_an_exclusion() {
    let d = json!({"active":1,"weights":[1],"map":[[[1,[0]]]],"domain":[[-1,1]],"shape":[2]});
    let out = call("transfer_graph", &d).unwrap();
    assert_eq!(out["outcome"], "not_concluded");
    assert_eq!(out["edges"], json!([[0, 0], [0, 1], [1, 0], [1, 1]]));
    assert_eq!(out["discovery"]["reason"], "unit diagonal product");
    assert_eq!(out["subdivisions"], 0);
}

#[test]
fn witnesses_cannot_replace_the_map_weights_graph_or_centers() {
    let mut d = branches();
    d["witness"] = checked(d.clone())["witness"].clone();
    for (field, wrong) in [
        ("map", json!([[], []])),
        ("active", json!(2)),
        ("weights", json!([1, 0])),
        ("edges", json!([[0, 1], [1, 0]])),
        ("certificate", Value::Null),
    ] {
        let mut bad = d.clone();
        bad["witness"][field] = wrong;
        assert!(call("transfer_graph", &bad).is_err());
    }
    // A translated domain has a different grid, even if its graph is identical.
    d["domain"][0] = json!(["-1249/1000", "1251/1000"]);
    assert!(call("transfer_graph", &d).is_err());
}

#[test]
fn reject_invalid_domains_or_unsupported_options() {
    for (field, wrong) in [
        ("domain", json!([[0, 1], [0, 1]])),
        ("domain", json!([[1, 1], [-1, 1]])),
        ("domain", json!([[0, 1]])),
        ("shape", json!([0])),
        ("shape", json!([1025])),
        ("shape", json!([5, 1])),
        ("shape", json!([1.5])),
        ("edges", json!([])),
        ("weights", json!([-1, 1])),
        ("map", json!([[[1, [0, 0, 0]]], []])),
    ] {
        let mut d = branches();
        d[field] = wrong;
        assert!(call("transfer_graph", &d).is_err(), "{d}");
    }
}
