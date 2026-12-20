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

fn square(c: &str) -> Value {
    json!({"active":2,"map":[[[1,[1,1]]],[[c,[0]]]],"weights":[1,1],
        "domain":[[-1,1],[-1,1]],"shape":[1,1],"inner_caps":["1/4","1/4"],"outer_metric":"search"})
}

fn feedback() -> Value {
    json!({"active":2,"weights":[1,1,0],"shape":[5,3],
        "domain":[["-5/4","5/4"],["-3/2","3/2"],[-1,1]],
        "map":[[[-4,[]],[4,[0,0]],["1/1000",[2]]],[[1,[0]]],
               [["1/100",[]],["7/20",[2]],["9/25",[0,2]],["-9/25",[1,2]]]],
        "inner_caps":["1/5","21/100",1],"outer_metric":"search"})
}

fn metric_replay(d: &mut Value) -> Value {
    let out = call("transfer_graph", d).unwrap();
    assert!(out.get("witness").is_some() && out.get("outer_metric").is_some(), "{out}");
    for k in ["witness", "outer_metric"] {
        d[k] = out[k].clone();
    }
    assert_eq!(call("transfer_graph", d).unwrap(), out);
    assert_eq!(out["subdivisions"], 0);
    out
}

#[test]
fn norm_weights_are_not_local_radii_or_cost_weights() {
    let mut d = square("1/10");
    let out = metric_replay(&mut d);
    assert_eq!(out["outcome"], "proved");
    assert_eq!(out["metric"], "independent");
    assert_eq!(out["grid_ratio"], "2");
    assert!(q(&out["witness_ratio"]).unwrap() > 1);
    d["outer_metric"] = json!([[4, 1]]);
    assert_eq!(call("transfer_graph", &d).unwrap()["outer_ratio"], "1/2");
    d["outer_metric"] = json!([[2, 1]]);
    let out = call("transfer_graph", &d).unwrap();
    assert_eq!(out["outer_ratio"], "1");
    assert_eq!(out["outcome"], "not_concluded");
    assert!(out.get("report").is_none());
    d.as_object_mut().unwrap().remove("outer_metric");
    assert_eq!(call("transfer_graph", &d).unwrap()["outcome"], "not_concluded");
}

#[test]
fn memory_requires_different_weights_at_different_vertices() {
    let mut d = feedback();
    let out = metric_replay(&mut d);
    assert_eq!(out["outcome"], "proved", "{out}");
    assert_eq!(out["retained"], json!([0, 2, 12, 14]));
    assert!(q(&out["grid_ratio"]).unwrap() > 1 && q(&out["witness_ratio"]).unwrap() > 1);
    let r = &out["outer_metric"];
    // Edge (1,-1) -> (-1,1) forces a strictly larger third weight.
    assert!(q(&r[1][2]).unwrap() > q(&r[2][2]).unwrap());
    d["outer_metric"] =
        json!([["1/100", "1/50", "17/25"], ["1/100", "1/50", 1], ["1/100", "1/50", "17/25"], ["1/100", "1/50", 1]]);
    let exact = call("transfer_graph", &d).unwrap();
    assert_eq!(exact["outcome"], "proved");
    assert_eq!(exact["outer_ratio"], "1627/1700");
    d["outer_metric"] = json!(vec![json!(["1/100", "1/50", 1]); 4]);
    assert_eq!(call("transfer_graph", &d).unwrap()["outcome"], "not_concluded");
}

#[test]
fn rational_obstruction_is_distinct_from_nonexistence_of_the_dynamics() {
    let mut d = square("1/2");
    let out = metric_replay(&mut d);
    assert_eq!(out["outcome"], "not_concluded");
    assert_eq!(out["reason"], "no strict diagonal metric for these rows");
    assert_eq!(call("transfer_bound", &d["witness"]).unwrap()["outcome"], "proved");
    assert!(out["outer_metric"]["dual"].is_array());
    d["outer_metric"] = json!({"dual":[0,0,1,1]});
    assert_eq!(call("transfer_graph", &d).unwrap()["reason"], out["reason"]);
    for y in [json!([0, 0, 0, 0]), json!([0, 0, 1, 2]), json!([0, 0, -1, -1]), json!([0, 0, 1])] {
        d["outer_metric"] = json!({"dual":y});
        assert!(call("transfer_graph", &d).is_err());
    }
}

#[test]
fn check_metric_and_caps_including_on_replay() {
    let mut d = square("1/10");
    metric_replay(&mut d);
    for (field, v) in [
        ("inner_caps", json!([2, 1])),
        ("inner_caps", json!([1, 0])),
        ("inner_caps", json!(["1/10000", "1/10000"])),
        ("outer_metric", json!([[1, 0]])),
        ("outer_metric", json!([[1]])),
        ("outer_metric", json!([[1, 1], [1, 1]])),
        ("outer_metric", json!("invalid")),
        ("outer_metric", json!({"dual":[0,0,1,1]})),
    ] {
        let mut bad = d.clone();
        bad[field] = v;
        assert!(call("transfer_graph", &bad).is_err(), "{bad}");
    }
}

fn one_cell_secant(c: &str, bias: &str, steps: usize) -> Value {
    let map = json!([[[c, [0, 0]], [bias, []]]]);
    let witness = json!({"active":1,"weights":[1],"map":map,"edges":[[0,0]],
        "boxes":[{"center":[0],"radius":["1/4"],"backward":[],"error":[0]}],
        "certificate":{"value":0,"cycle":[0],"potential":[0]}});
    json!({"active":1,"weights":[1],"map":map,"domain":[[-1,1]],"shape":[1],
        "witness":witness,"outer_steps":steps,"outer_metric":[[1]]})
}

#[test]
fn midpoint_uses_two_different_radii_and_scales_the_finite_constants() {
    let mut d = one_cell_secant("3/4", "0", 0);
    let out = metric_replay(&mut d);
    assert_eq!(out["outcome"], "proved");
    assert_eq!(out["grid_ratio"], "3/2");
    assert_eq!(out["secant"]["midpoint"], json!([["5/8"]]));
    assert_eq!(out["outer_ratio"], "15/16");
    assert_eq!(out["outer_finite_constants"]["boundary"], "40");
    assert_eq!(out["outer_finite_constants"]["defect_cost"], "512");
    d["outer_steps"] = json!(1);
    d["outer_noise"] = json!("1/100");
    let out = metric_replay(&mut d);
    assert_eq!(out["secant"]["outer"], json!([["19/25"]]));
    assert_eq!(out["secant"]["inner"], json!([["3/64"]]));
    assert_eq!(out["secant"]["trim"], 1);
    assert_eq!(out["outer_ratio"], "3873/6400");
}

#[test]
fn a_grid_dual_does_not_obstruct_a_midpoint_certificate() {
    let mut d = square("1/2");
    let grid = metric_replay(&mut d);
    assert!(grid["outer_metric"]["dual"].is_array());
    d["outer_steps"] = json!(0);
    // The former dual must be checked against the new rows, not trusted.
    assert!(call("transfer_graph", &d).is_err());
    d.as_object_mut().unwrap().remove("outer_metric");
    let out = metric_replay(&mut d);
    assert_eq!(out["outcome"], "proved");
    assert!(q(&out["outer_ratio"]).unwrap() < 1);
    let mut neutral = one_cell_secant("4/5", "0", 0);
    let out = metric_replay(&mut neutral);
    assert_eq!(out["outer_ratio"], "1");
    assert_eq!(out["outcome"], "not_concluded");
    assert!(out.get("outer_finite_constants").is_none());
    neutral["outer_steps"] = json!(1);
    assert_eq!(metric_replay(&mut neutral)["outcome"], "proved");
}

#[test]
fn repeated_orbit_envelopes_use_the_given_noise_and_keep_the_boundary() {
    let mut d = one_cell_secant("99/100", "0", 1);
    d["outer_noise"] = json!("1/1000");
    assert_eq!(metric_replay(&mut d)["outcome"], "not_concluded");
    d["outer_steps"] = json!(2);
    let out = metric_replay(&mut d);
    assert_eq!(out["outcome"], "proved");
    assert_eq!(out["secant"]["outer"], json!([["97326019/100000000"]]));
    let mut same = Vec::new();
    for b in ["1/20", "-1/20"] {
        let mut d = one_cell_secant("19/20", b, 64);
        d["outer_metric"] = json!({"dual":[1,1]});
        let out = metric_replay(&mut d);
        assert_eq!(out["outcome"], "not_concluded");
        assert_eq!(out["secant"]["outer"], json!([["1"]]));
        assert!(q(&out["secant"]["inner"][0][0]).unwrap() > q(&json!("1/19")).unwrap());
        same.push(out["secant"].clone());
    }
    assert_eq!(same[0], same[1]);
}

#[test]
fn both_directions_and_every_incoming_edge_are_used() {
    let mut d = feedback();
    d["map"][2] = json!([["49/50", [2, 2]], ["1/200", [0]], ["-1/200", [1]]]);
    d["inner_caps"][2] = json!("1/5");
    d["outer_noise"] = json!("1/1000");
    d["outer_steps"] = json!(4);
    let out = metric_replay(&mut d);
    assert_eq!(out["outcome"], "proved");
    assert_eq!(out["secant"]["trim"].as_u64().unwrap(), out["pruning_rounds"].as_u64().unwrap() + 4);
    assert_eq!(out["witness"]["boxes"][0]["backward"], json!(["-1/8"]));
    d["outer_steps"] = json!(1);
    let out = metric_replay(&mut d);
    // x backward with tau=1/8, y forward, z has its largest input
    // offset on an incoming edge from the other memory state.
    assert_eq!(out["secant"]["outer"][0], json!(["751/4000", "251/1000", "3979/4000"]));
}

#[test]
fn reject_invalid_refinements_and_forged_envelopes() {
    for (field, value) in [
        ("outer_steps", json!(-1)),
        ("outer_steps", json!(1.5)),
        ("outer_steps", json!(65)),
        ("outer_noise", json!("-1/4")),
        ("secant", json!({"outer":[["0"]]})),
    ] {
        let mut d = one_cell_secant("3/4", "0", 2);
        d[field] = value;
        assert!(call("transfer_graph", &d).is_err());
    }
    let mut d = one_cell_secant("3/4", "0", 2);
    d.as_object_mut().unwrap().remove("outer_steps");
    d["outer_noise"] = json!(0);
    assert!(call("transfer_graph", &d).is_err());
}
