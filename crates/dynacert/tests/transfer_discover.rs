//! Every successful proposal must replay without any numerical programme.
use dynacert::api::{call, q};
use serde_json::{json, Value};

fn coupled() -> Value {
    json!({
        "active":1, "weights":[1,"1/20"],
        "map":[[[-4,[]],[4,[0,0]],["1/4",[1]]],[["1/5",[0]],["1/3",[1]]]],
        "centers":[[-1,0],[1,0]],
        "caps":[["1/4","1/2"],["1/4","1/2"]],
        "edges":[[0,0],[0,1],[1,0],[1,1]]
    })
}

fn alternating() -> Value {
    json!({
        "active":1, "weights":[1,0],
        "map":[[[1,[]],[-1,[0,0]],["1/100",[1]]],[["1/10",[0]]]],
        "centers":[[0,0],[1,0]],
        "caps":[["1/10","1/4"],["1/10","1/4"]],
        "edges":[[0,1],[1,0]]
    })
}

fn checked(data: Value) -> Value {
    let out = call("transfer_discover", &data).unwrap();
    assert_eq!(out["outcome"], "proved", "{out}");
    assert_eq!(out["subdivisions"], 0);
    assert_eq!(out["lp"]["status"], "Optimal");
    let w = &out["witness"];
    for field in ["map", "active", "weights", "edges"] {
        assert_eq!(w[field], data[field]);
    }
    let boxes = w["boxes"].as_array().unwrap();
    assert_eq!(boxes.len(), data["centers"].as_array().unwrap().len());
    for (i, b) in boxes.iter().enumerate() {
        for (a, v) in b["radius"].as_array().unwrap().iter().enumerate() {
            assert_eq!(q(&b["center"][a]).unwrap(), q(&data["centers"][i][a]).unwrap());
            assert!(q(v).unwrap() > 0 && q(v).unwrap() <= q(&data["caps"][i][a]).unwrap());
        }
    }
    assert!(w.get("certificate").is_some());
    let report = call("transfer_bound", w).unwrap();
    assert_eq!(report["outcome"], "proved");
    assert_eq!(out["report"], report);
    out
}

fn refused(data: Value) -> Value {
    let out = call("transfer_discover", &data).unwrap();
    assert_eq!(out["outcome"], "not_concluded", "{out}");
    assert_eq!(out["subdivisions"], 0);
    assert!(out.get("witness").is_none() && out.get("report").is_none());
    out
}

#[test]
fn signed_inverses_and_projection_error_are_discovered_and_checked() {
    let out = checked(coupled());
    assert_eq!(out["diagonal_products"], json!(["8", "1/3"]));
    assert_eq!(out["backward_count"], 1);
    let mut w = out["witness"].clone();
    assert_eq!(w["boxes"][0]["backward"], json!(["-1/8"]));
    assert_eq!(w["boxes"][1]["backward"], json!(["1/8"]));
    for b in w["boxes"].as_array().unwrap() {
        let err = q(&b["error"][0]).unwrap();
        assert!(err > 0 && err < q(&b["radius"][0]).unwrap());
    }
    w["boxes"][0]["error"][0] = json!(0);
    assert_eq!(call("transfer_bound", &w).unwrap()["reason"], "projection error too small");
    w = out["witness"].clone();
    w["boxes"][0]["backward"][0] = json!("1/8");
    assert_eq!(call("transfer_bound", &w).unwrap()["reason"], "no strict contraction");
}

#[test]
fn equal_caps_need_unequal_radii_and_no_uniform_scaling_could_work() {
    let out = checked(alternating());
    assert_eq!(out["cycle"], json!([0, 1]));
    assert_eq!(out["backward_count"], 0);
    let b = &out["witness"]["boxes"];
    let left = q(&b[0]["radius"][0]).unwrap();
    let right = q(&b[1]["radius"][0]).unwrap();
    assert!(left > right * 2u32);
}

#[test]
fn unit_product_on_a_genuine_orbit_stops_before_the_lp() {
    let out = refused(json!({
        "active":2,"weights":[1,1],
        "map":[[["1/2",[0]],["3/2",[0,1]]],[[1,[]],[-1,[1,1]]]],
        "centers":[[0,0],[0,1]],"caps":[["1/10","1/10"],["1/10","1/10"]],
        "edges":[[0,1],[1,0]]
    }));
    assert_eq!(out["reason"], "unit diagonal product");
    assert_eq!(out["diagonal_products"], json!(["1", "0"]));
    assert!(out.get("lp").is_none());
}

#[test]
fn the_cycle_can_force_an_impossible_order_or_a_zero_backward_diagonal_elsewhere() {
    let out = refused(json!({
        "active":2,"weights":[1,1],"map":[[["1/2",[0]]],[[2,[1]]]],
        "centers":[[0,0]],"caps":[[1,1]],"edges":[[0,0]]
    }));
    assert_eq!(out["reason"], "incompatible backward prefix");
    let mut data = coupled();
    data["centers"][1][0] = json!(0);
    assert_eq!(refused(data)["reason"], "zero backward diagonal");
}

#[test]
fn no_floating_margin_can_override_an_impossible_inclusion() {
    // At x=0, F(x)>1/2. For every r<=1 one has F(0)+r/2 > r.
    // The impossible excess is below double precision.
    let out = refused(json!({
        "active":1, "weights":[1],
        "map":[[["50000000000000000001/100000000000000000000",[]],["1/2",[0]]]],
        "centers":[[0]], "caps":[[1]], "edges":[[0,0]]
    }));
    assert_eq!(out["lp"]["status"], "Optimal");
}

#[test]
fn structurally_unaffected_coordinates_have_zero_error_even_with_expansion() {
    let out = checked(json!({
        "active":2, "weights":[1,1,0],
        "map":[[[2,[0]]],[["1/3",[0]],["1/4",[1]]],[["1/3",[0]]]],
        "centers":[[0,0,0]], "caps":[[1,1,1]], "edges":[[0,0]]
    }));
    assert_eq!(out["witness"]["boxes"][0]["error"], json!(["0", "0"]));
    assert_eq!(out["report"]["mean_error"], "0");
}

#[test]
fn a_missing_edge_hitting_a_center_is_not_excluded() {
    let mut d = alternating();
    d["edges"] = json!([[0, 0], [1, 1]]);
    assert_eq!(refused(d)["reason"], "no separating coordinate at centers");
}

#[test]
fn invalid_inputs_or_silent_extra_requests_are_rejected() {
    for (key, bad) in [
        ("active", json!(0)),
        ("weights", json!([1, -1])),
        ("centers", json!([[-1, 0], [1, 1]])),
        ("caps", json!([[1, 1]])),
        ("caps", json!([[1, 1], [0, 1]])),
        ("caps", json!([[1, 1], [1, 0.5]])),
        ("edges", json!([[0, 1]])),
        ("map", json!([[[1, [0, 0, 0]]], []])),
        ("path", json!([[0, 0], [0, 0]])),
    ] {
        let mut d = coupled();
        d[key] = bad;
        assert!(call("transfer_discover", &d).is_err(), "{d}");
    }
}

#[test]
fn tiny_relative_radii_survive_rounding_and_replay_in_both_directions() {
    // At the original unit caps every grid point has 10^10 r_y >= 10.
    // Forward: 10^10 r_y < r_x. Backward: r_x + 10^10 r_y < 2 r_x.
    for backward in [false, true] {
        let mut d = json!({
            "active":1, "weights":[1,1],
            "map":[[[10000000000_u64,[1]]],[]],
            "centers":[[0,0]], "caps":[[1,1]], "edges":[[0,0]]
        });
        if backward {
            d["map"][0].as_array_mut().unwrap().push(json!([2, [0]]));
        }
        let out = checked(d);
        assert!(out["reconstruction"].is_object());
        assert_eq!(out["backward_count"], usize::from(backward));
        let r = &out["witness"]["boxes"][0]["radius"];
        assert!(q(&r[1]).unwrap() * 10000000000_u64 < q(&r[0]).unwrap());
        let mut altered = out["witness"].clone();
        altered["boxes"][0]["radius"][1] = json!("1/1000000000");
        assert_eq!(call("transfer_bound", &altered).unwrap()["outcome"], "not_concluded");
    }
}

#[test]
fn rescaling_propagates_through_multiple_omitted_coordinates() {
    let out = checked(json!({
        "active":1, "weights":[1,1,1],
        "map":[[[10000000000_u64,[1]]],[[10000000000_u64,[2]]],[]],
        "centers":[[0,0,0]], "caps":[[1,1,1]], "edges":[[0,0]]
    }));
    let r = &out["witness"]["boxes"][0]["radius"];
    for i in 0..2 {
        assert!(q(&r[i + 1]).unwrap() * 10000000000_u64 < q(&r[i]).unwrap());
    }
}

#[test]
fn tighter_caps_cannot_fix_an_impossible_offset() {
    refused(json!({
        "active":1, "weights":[1,1],
        "map":[[[10000000000_u64,[1]]],[[1,[]]]],
        "centers":[[0,0]], "caps":[[1,1]], "edges":[[0,0]]
    }));
}
