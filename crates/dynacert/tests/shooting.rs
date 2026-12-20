use dynacert::api::{call, q};
use serde_json::{json, Value};

fn run(v: &Value) -> Value {
    call("shooting", v).unwrap()
}
fn shifted(a: &str, b: &str, mu: &str) -> Value {
    json!({"family":"shifted","a":a,"b":b,"mu":mu})
}

#[test]
fn explicit_windows_and_endpoints() {
    for (a, b, mu, n) in [
        ("0", "0", "1/4", 0),
        ("0", "0", "1/3", 1),
        ("0", "0", "1", 0),
        ("1/3", "0", "1/4", 0),
        ("1/3", "0", "8/9", 0),
        ("1/3", "0", "1/3", 1),
        ("3/4", "0", "3/16", 0),
        ("3/4", "0", "1/5", 1),
        // Second discriminant zero has roots beyond the physical domain.
        ("0", "-15/16", "16/9", 1),
        ("0", "-15/16", "4", 1),
        ("1/2", "3", "1/9", 1),
        ("1/4", "3", "1/9", 0),
        ("3/5", "5/4", "4/25", 1),
        ("2/5", "5/4", "4/25", 0),
    ] {
        assert_eq!(run(&shifted(a, b, mu))["cycles"], n, "{a} {b} {mu}");
    }
    for (a2, g, mu, n) in [
        ("3/4", "1/4", "3/16", 0),
        ("3/4", "1/4", "1/5", 1),
        ("3/4", "1/4", "1/4", 0),
        ("1/5", "1/8", "1/2", 0),
        ("1/4", "1/8", "1/2", 0),
        ("1/3", "1/8", "1/2", 1),
        ("1/5", "1/8", "3/5", 1),
    ] {
        assert_eq!(run(&json!({"family":"constant","a_squared":a2,"gamma":g,"mu":mu}))["cycles"], n, "{a2} {g} {mu}");
    }
}

#[test]
fn rejects_bad_domains() {
    for d in [
        shifted("0", "-1", "1"),
        shifted("1/2", "-1/4", "1/2"),
        shifted("1", "0", "1"),
        shifted("1/2", "1", "0"),
        json!({"family":"constant","gamma":1,"a_squared":"1/2","mu":1}),
        json!({"family":"shifted","a":0,"b":0,"mu":1,"task":"threshold"}),
        json!({"family":"shifted","a":0,"b":0,"mu":0.1}),
    ] {
        assert!(call("shooting", &d).is_err());
    }
}

#[test]
fn generic_residual_and_zero_margin() {
    let mut d = json!({"family":"scalar","weight":[0,1,-1],"f0":[2],"f1":[0],"f2":[0],
        "proof":{"side":"lower","controls":[1,2]}});
    let r = run(&d);
    assert_eq!(r["status"], "proved");
    assert_eq!(r["proof"]["margin"], "4/3");
    d["proof"]["side"] = json!("upper");
    assert_eq!(run(&d)["status"], "not_concluded");
    d["proof"] = json!({"side":"lower","controls":[1]});
    d["f0"] = json!([0, 1]);
    assert_eq!(run(&d)["status"], "not_concluded");
    for w in [json!([0]), json!([-1]), json!([])] {
        d["weight"] = w;
        assert!(call("shooting", &d).is_err());
    }
}

#[test]
fn wrong_component_at_infinity_is_rejected() {
    let mut d = shifted("3/5", "5/4", "3/20");
    // Huge constant: negative residual everywhere but p(1) > C.
    d["proof"] = json!({"side":"upper","controls":[10]});
    assert_eq!(run(&d)["status"], "not_concluded");
    d["proof"]["controls"] = json!([]);
    assert!(call("shooting", &d).is_err());
}

#[test]
fn search_replay_and_tampering() {
    for (mu, n) in [("15241877/100000000", 0), ("15241878/100000000", 1)] {
        let mut d = shifted("3/5", "5/4", mu);
        let result = run(&d);
        assert_eq!(result["cycles"], n);
        d["proof"] = result["proof"].clone();
        d["proof"]["margin"] = json!("999");
        let replay = run(&d);
        assert_eq!(replay["proof"], result["proof"]);
        assert!(replay.get("search").is_none());
        d["proof"]["controls"][0] = json!(0);
        let fail = run(&d);
        assert_eq!(fail["status"], "not_concluded");
        assert!(fail.get("cycles").is_none());
    }
}

#[test]
fn enclosure_replays_both_sides() {
    let r = run(&json!({"family":"shifted","a":"3/5","b":"5/4","task":"threshold"}));
    assert_eq!(r["hopf"], "64/225");
    let lo = q(&r["lo"]).unwrap();
    let hi = q(&r["hi"]).unwrap();
    assert!(lo < hi && hi - lo < rug::Rational::from((1, 100000000)));
    for (x, side, n) in [("lo", "lower", 0), ("hi", "upper", 1)] {
        let mut d = shifted("3/5", "5/4", r[x].as_str().unwrap());
        d["proof"] = r[side]["proof"].clone();
        assert_eq!(run(&d)["cycles"], n);
    }
}

#[test]
fn replay_external_pair() {
    let Ok(root) = std::env::var("DYNACERT_DATA") else { return };
    for (name, n) in [("lower", 0), ("upper", 1)] {
        let f = format!("{root}/banaji-cycle/sorties/seuils/{name}.json");
        let d: Value = serde_json::from_str(&std::fs::read_to_string(f).unwrap()).unwrap();
        let r = run(&d);
        assert_eq!(r["cycles"], n);
        assert_eq!(r["proof"], d["proof"]);
    }
}

#[test]
fn comparisons_are_about_the_lower_threshold() {
    for (a, b, mu, position) in [
        ("0", "0", "1/4", "equal"),
        ("1/3", "0", "1/4", "equal"),
        ("3/4", "0", "3/16", "equal"),
        ("1/3", "3", "1/9", "equal"),
        ("1/2", "3", "1/9", "above"),
        ("0", "-15/16", "16/9", "above"),
        ("3/5", "5/4", "64/225", "above"),
        ("3/5", "5/4", "15241877/100000000", "below"),
        ("3/5", "5/4", "15241878/100000000", "above"),
        // H=0 at alpha=1/5, C=9/20, a=3/5: a simple root, strictly below.
        ("3/5", "35/9", "9/100", "below"),
    ] {
        assert_eq!(run(&shifted(a, b, mu))["position"], position, "{a},{b},{mu}");
    }
}

#[test]
fn double_root_witness_and_tampering() {
    for (a, position, n) in [("19/40", "equal", 0), ("119/250", "above", 1)] {
        let mut d = shifted(a, "3", "1/9");
        let r = run(&d);
        assert_eq!(r["cycles"], n);
        assert_eq!(r["position"], position);
        assert_eq!(r["proof"]["right_order"], 1);
        assert_eq!(r["proof"]["controls"].as_array().unwrap().last().unwrap(), "1/3");
        assert_eq!(r["position_extends_to_a"][if n == 0 { "max_inclusive" } else { "min_inclusive" }], a);
        d["proof"] = r["proof"].clone();
        assert_eq!(run(&d)["position"], position);
        for k in [0, 2] {
            d["proof"]["right_order"] = json!(k);
            assert_eq!(run(&d)["status"], "not_concluded");
        }
        d["proof"]["right_order"] = json!(-1);
        assert!(call("shooting", &d).is_err());
    }
}

#[test]
fn deflated_scalar_zero_is_checked_exactly() {
    let mut d = json!({"family":"scalar","weight":[1],"f0":[1,-2,1],"f1":[0],"f2":[0],
        "proof":{"side":"lower","controls":[1],"right_order":2}});
    assert_eq!(run(&d)["proof"]["margin"], "1");
    for bad in [json!([0]), json!([0, 1, -2, 1]), json!([-1, 2, -1]), json!([1, -1])] {
        d["f0"] = bad;
        assert_eq!(run(&d)["status"], "not_concluded");
    }
}

#[test]
fn threshold_can_collapse_only_with_equality() {
    for (input, x) in [
        (json!({"family":"shifted","a":"19/40","b":3,"task":"threshold"}), "1/9"),
        (json!({"family":"shifted","a":"3/4","b":0,"task":"threshold"}), "3/16"),
        (json!({"family":"constant","a_squared":"3/4","gamma":"1/4","task":"threshold"}), "3/16"),
        (json!({"family":"constant","a_squared":"1/5","gamma":"1/8","task":"threshold"}), "1/2"),
    ] {
        let r = run(&input);
        assert_eq!(r["exact"], true);
        assert_eq!(r["lo"], x);
        assert_eq!(r["hi"], x);
        assert_eq!(r["lower"]["position"], "equal");
        assert_eq!(r["probes"], 1);
    }
    let r = run(&json!({"family":"shifted","a":"3/5","b":"5/4","task":"threshold"}));
    assert_eq!(r["exact"], false);
}

#[test]
fn replay_deflated_external() {
    let Ok(root) = std::env::var("DYNACERT_DATA") else { return };
    for suffix in ["", "-fine"] {
        for position in ["equal", "above"] {
            let path = format!("{root}/banaji-cycle/sorties/egalite/{position}{suffix}.json");
            let d: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
            let r = run(&d);
            assert_eq!(r["position"], position);
            assert_eq!(r["proof"], d["proof"]);
        }
    }
}

#[test]
fn plateau_search_uses_position_and_replays() {
    let r = run(&json!({"family":"shifted","task":"plateau","b":3}));
    assert_eq!(r["axis"], "a");
    assert_eq!(r["mu"], "1/9");
    let lo = q(&r["lo"]).unwrap();
    let hi = q(&r["hi"]).unwrap();
    assert!(lo > rug::Rational::from((19, 40)) && hi < rug::Rational::from((119, 250)) && lo < hi);
    for (x, k, position) in [("lo", "lower", "equal"), ("hi", "upper", "above")] {
        let mut d = shifted(r[x].as_str().unwrap(), "3", "1/9");
        d["proof"] = r[k]["proof"].clone();
        assert_eq!(run(&d)["position"], position);
    }
    for b in [-2, 0, 1] {
        assert!(call("shooting", &json!({"family":"shifted","task":"plateau","b":b})).is_err());
    }
}
