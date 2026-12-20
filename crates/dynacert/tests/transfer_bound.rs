//! The certificate compares full and projected orbits in the same symbolic boxes.
use dynacert::api::call;
use serde_json::{json, Value};

fn coupled() -> Value {
    json!({
        "active":1, "weights":[1,"1/20"],
        "map":[[[-4,[]],[4,[0,0]],["1/4",[1]]],[["1/5",[0]],["1/3",[1]]]],
        "boxes":[
            {"center":[-1,0],"radius":["1/4","1/2"],"backward":["-1/8"],"error":["1/40"]},
            {"center":[ 1,0],"radius":["1/4","1/2"],"backward":["1/8"],"error":["1/40"]}
        ],
        "edges":[[0,0],[0,1],[1,0],[1,1]]
    })
}

fn alternating() -> Value {
    json!({
        "active":1, "weights":[1,0],
        "map":[[[1,[]],[-1,[0,0]],["1/100",[1]]],[["1/10",[0]]]],
        "boxes":[
            {"center":[0,0],"radius":["1/10","1/4"],"backward":[],"error":["1/50"]},
            {"center":[1,0],"radius":["1/40","1/4"],"backward":[],"error":["7/1000"]}
        ],
        "edges":[[0,1],[1,0]]
    })
}

fn check(mut data: Value) -> Value {
    let report = call("transfer_bound", &data).unwrap();
    assert_eq!(report["outcome"], "proved", "{report}");
    assert_eq!(report["scope"], "two_sided_orbits_in_boxes");
    data["certificate"] = report["certificate"].clone();
    assert_eq!(call("transfer_bound", &data).unwrap(), report);
    report
}

fn inconclusive(data: Value, reason: &str) {
    let report = call("transfer_bound", &data).unwrap();
    assert_eq!(report["outcome"], "not_concluded");
    assert_eq!(report["reason"], reason);
    assert!(report.get("mean_error").is_none());
}

#[test]
fn expanding_coordinate_and_feedback_are_both_checked() {
    let report = check(coupled());
    assert_eq!(report["contraction"], "7/16");
    assert_eq!(report["mean_error"], "1/20");
    assert_eq!(report["point_error"], "1/20");

    let mut tiny = coupled();
    tiny["boxes"][0]["error"][0] = json!("24999/1000000");
    inconclusive(tiny, "projection error too small");

    let mut reversed = coupled();
    reversed["boxes"][0]["backward"][0] = json!("1/8");
    inconclusive(reversed, "no strict contraction");
}

#[test]
fn sharp_graph_cost_on_the_two_cycle_and_invalid_duals() {
    let report = check(alternating());
    assert_eq!(report["contraction"], "9/10");
    assert_eq!(report["point_error"], "1/50");
    assert_eq!(report["mean_error"], "27/2000");
    assert_eq!(report["potential_span"], "13/2000");
    assert_eq!(report["certificate"]["value"], "-27/2000");
    for (field, wrong) in [("value", json!("0")), ("potential", json!([0, 0])), ("cycle", json!([0]))] {
        let mut data = alternating();
        data["certificate"] = report["certificate"].clone();
        data["certificate"][field] = wrong;
        assert!(call("transfer_bound", &data).is_err());
    }
}

#[test]
fn overlapping_boxes_and_unaccounted_transitions_prevent_the_converse() {
    let mut data = coupled();
    data["boxes"][1]["center"][0] = json!("-1/2");
    // Closed projections touch at -3/4, which destroys strict separation.
    inconclusive(data, "overlapping projections");

    let mut data = coupled();
    data["edges"] = json!([[0, 0], [0, 1], [1, 0]]);
    inconclusive(data, "missing edge not excluded");
}

#[test]
fn one_real_transition_and_contraction_do_not_imply_a_bounded_orbit() {
    let data = json!({
        "active":1,"weights":[1,0],
        "map":[[["3/8",[]],["1/2",[0]],["1/4",[1]]],[["3/4",[]]]],
        "boxes":[{"center":[0,0],"radius":[1,1],"backward":[],"error":["1/2"]}],
        "edges":[[0,0]]
    });
    inconclusive(data, "outside box");
}

#[test]
fn unit_lipschitz_is_not_strict_and_zero_feedback_can_be_exact() {
    let mut data = json!({
        "active":1,"weights":[1,0],
        "map":[[[1,[0]]],[[1,[0]]]],
        "boxes":[{"center":[0,0],"radius":[1,2],"backward":[],"error":[0]}],
        "edges":[[0,0]]
    });
    inconclusive(data.clone(), "no strict contraction");
    data["map"][0] = json!([["1/2", [0]]]);
    let out = check(data);
    assert_eq!(out["mean_error"], "0");
    assert_eq!(out["contraction"], "1/2");
}

#[test]
fn malformed_inputs_are_not_numerical_refusals() {
    let d = coupled();
    for (key, bad) in [
        ("active", json!(0)),
        ("active", json!(3)),
        ("weights", json!([1, -1])),
        ("weights", json!([1])),
        ("edges", json!([[0, 1], [1, 0], [1, 0]])),
        ("edges", json!([[0, 1], [1, 2]])),
        ("edges", json!([[0, 1]])),
        ("map", json!([[[1, [0, 0, 0]]], []])),
        ("map", json!([[[1, [2]]], []])),
        ("map", json!([[[0.125, [0]]], []])),
    ] {
        let mut test = d.clone();
        test[key] = bad;
        assert!(call("transfer_bound", &test).is_err(), "{key}");
    }
    for (key, bad) in [
        ("center", json!([1, 1])),
        ("radius", json!([1, 0])),
        ("backward", json!([0])),
        ("backward", json!([])),
        ("error", json!([-1])),
    ] {
        let mut test = d.clone();
        test["boxes"][1][key] = bad;
        assert!(call("transfer_bound", &test).is_err(), "{key}");
    }
}

#[test]
fn finite_paths_include_the_boundary_and_require_valid_transitions() {
    let mut d = json!({"active":1,"weights":[1],"map":[[["1/2",[0]]]],
       "boxes":[{"center":[0],"radius":[1],"backward":[],"error":[0]}],
       "edges":[[0,0]],"path":[["1/10"],["1/10"]]});
    let r = call("transfer_bound", &d).unwrap();
    assert_eq!(r["finite_constants"]["boundary"], "8");
    assert_eq!(r["path"]["mean_defect"], "1/20");
    assert_eq!(r["path"]["mean_distance_upper"], "1/10");
    d["path"] = json!([[1], ["1/2"]]);
    let r = call("transfer_bound", &d).unwrap();
    assert_eq!(r["path"]["periodic_extension"], false);
    assert_eq!(r["path"]["mean_distance_upper"], "2");
    let mut bad = alternating();
    bad["path"] = json!([[0, 0], [0, 0]]);
    assert!(call("transfer_bound", &bad).is_err());
    bad["path"] = json!([[0, 0], [4, 0]]);
    assert!(call("transfer_bound", &bad).is_err());
}
