use dynacert::api;
use serde_json::json;

#[test]
fn asymmetric_chain_and_exact_json() {
    // Relative masses 1:2:4. Crossings from the left take 2 and 3 steps in expectation.
    let d = json!({"forward":["1/2","1/2"],"backward":["1/4","1/4"]});
    assert_eq!(
        api::call("birth_death", &d).unwrap(),
        json!({
            "mean_from_left":"5","mean_from_right":"16","mass_left":"1/7","mass_right":"4/7","monotone":true
        })
    );
    assert!(api::COMMANDS.contains(&"birth_death"));
}

#[test]
fn periodic_is_valid_but_not_monotone() {
    let d = json!({"forward":[1],"backward":[1]});
    let m = api::call("birth_death", &d).unwrap();
    assert_eq!(m["monotone"], false);
    assert_eq!(m["mean_from_right"], "1");
    assert_eq!(m["mass_left"], "1/2");
}

#[test]
fn reject_invalid_or_disconnected_rows() {
    for d in [
        json!({}),
        json!({"forward":[],"backward":[]}),
        json!({"forward":[1,1],"backward":[1]}),
        json!({"forward":[1,"3/4"],"backward":["1/2","1/8"]}),
        json!({"forward":[0],"backward":[1]}),
        json!({"forward":[1],"backward":[-1]}),
        json!({"forward":["2/1"],"backward":[1]}),
        json!({"forward":[1],"backward":["1/0"]}),
        json!({"forward":[0.5],"backward":[1]}),
    ] {
        assert!(api::call("birth_death", &d).is_err(), "{d}");
    }
}

#[test]
fn ordered_witness_and_reversal() {
    let mut d = json!({"edges":[
        {"signal":1,"rise_min":"1/4","fall_max":"1/2"},
        {"signal":0,"rise_min":"1/2","fall_max":0},
        {"signal":1,"rise_min":"1/2","fall_max":0}
    ],"signals":[1,0,1]});
    let call = |d: &serde_json::Value| api::call("ordered_passage", d).unwrap()["tail_lower_bounds"].clone();
    assert_eq!(call(&d), json!(["5/16", "1/8", "1/16"]));
    d["signals"] = json!([0, 1, 1]);
    assert_eq!(call(&d), json!(["5/16", "0", "0"]));
    d["signals"] = json!([1, 1, 9, 0, 1]);
    assert_eq!(call(&d), json!(["21/64", "5/32", "5/64"]));
    d["signals"] = json!([]);
    assert_eq!(call(&d), json!(["0", "0", "0"]));
}

#[test]
fn invalid_offer_words_are_rejected() {
    let edge = json!({"signal":1,"rise_min":"1/4","fall_max":"1/2"});
    for d in [
        json!({"edges":[edge,edge],"signals":[1]}),
        json!({"edges":[edge],"signals":[-1]}),
        json!({"edges":[],"signals":[]}),
        json!({"edges":[{"signal":1,"rise_min":"3/4","fall_max":"1/2"}],"signals":[]}),
        json!({"edges":[{"signal":1,"rise_min":1,"fall_max":-1}],"signals":[]}),
        json!({"edges":[{"signal":1,"rise_min":"1/0","fall_max":0}],"signals":[]}),
        json!({"edges":[edge]}),
    ] {
        assert!(api::call("ordered_passage", &d).is_err(), "{d}");
    }
}

#[test]
fn delayed_line_single_level() {
    let mut d = json!({"width":3,"blocks":2,"wait":"1/4","isolated":"1/8","next_nonempty":"1/2","accept":[1]});
    let result = api::call("delayed_passage", &d).unwrap();
    // In two blocks this is w/8 + (1/4)*(1/2)*(1/8).
    assert_eq!(result["offers"], json!([0, 1, 2, 3]));
    assert_eq!(result["lower_bounds"], json!([["1", "1", "1", "1"], ["1/64", "9/64", "17/64", "25/64"]]));
    d["width"] = json!(1);
    let r = api::call("delayed_passage", &d).unwrap();
    assert_eq!(r["lower_bounds"][1], json!(["1/64", "9/64", "1/64", "9/64"]));
    d["blocks"] = json!(0);
    assert_eq!(api::call("delayed_passage", &d).unwrap()["lower_bounds"][1], json!(["0", "0", "0", "0"]));
}

#[test]
fn delayed_line_refuses_incoherent_rates() {
    for (field, bad) in [
        ("width", json!(0)),
        ("width", json!(4294967296u64)),
        ("blocks", json!(-1)),
        ("accept", json!([])),
        ("accept", json!(["3/2"])),
        ("wait", json!(1)),
        ("isolated", json!("1/3")),
        ("next_nonempty", json!(-1)),
        ("next_nonempty", json!(true)),
    ] {
        let mut d = json!({"width":3,"blocks":2,"wait":"1/4","isolated":"1/8","next_nonempty":"1/2","accept":[1]});
        d[field] = bad;
        assert!(api::call("delayed_passage", &d).is_err(), "{d}");
    }
}
