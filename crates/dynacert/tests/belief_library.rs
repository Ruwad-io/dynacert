//! Finite costs, controlled observations and adversarial certificate checks.
use dynacert::api;
use serde_json::{json, Value};

fn run(v: &Value) -> Result<Value, String> {
    api::call("belief_library", v)
}
fn check(mut v: Value, gain: &str) -> Value {
    let r = run(&v).unwrap();
    assert_eq!(r["verdict"], "exact", "{r}");
    assert_eq!(r["lower"], gain, "{r}");
    assert_eq!(r["upper"], gain);
    v["certificate"] = r["certificate"].clone();
    assert_eq!(run(&v).unwrap(), r);
    r
}
fn triangle() -> Value {
    json!({"states":3,"actions":[],
        "before":{"budget":0,"supports":[[0,1],[0,2],[1,2]]},
        "after":{"budget":0,"supports":[[0,1,2]]}})
}
fn sensor() -> Value {
    json!({"states":2,"actions":[{"cost":1,
        "signals":[[["3/4",0],[0,"1/4"]],[["1/4",0],[0,"3/4"]]]}],
        "before":{"budget":0,"supports":[[0],[1]]},
        "after":{"budget":1,"supports":[[0],[1]]}})
}

#[test]
fn pure_priors_would_miss_the_gain() {
    let r = check(triangle(), "1/3");
    assert_eq!(r["certificate"]["prior"], json!(["1/3", "1/3", "1/3"]));
    assert_eq!(r["before"]["score"], "2/3");
    assert_eq!(r["after"]["score"], "1");
    assert_eq!(r["certificate"]["cover"][0].as_array().unwrap().len(), 3);
}

#[test]
fn response_may_depend_on_signal_but_not_the_hidden_state() {
    let mut v = sensor();
    let r = check(v.clone(), "1/4");
    assert_eq!(r["after"]["plan"][0], json!({"action":0,"then":[1,2]}));
    assert_eq!(r["after"]["plan"][1]["stop"], json!([0]));
    assert_eq!(r["after"]["plan"][2]["stop"], json!([1]));
    v["actions"][0]["signals"] = json!([[[1, 0], [0, 1]]]);
    check(v, "0");
}

#[test]
fn a_second_observation_helps_an_asymmetric_prior() {
    let mut v = sensor();
    v["after"]["budget"] = json!(2);
    v["before"]["budget"] = json!(1);
    let r = check(v, "3/32");
    assert_eq!(r["after"]["score"], "27/32");
    assert_eq!(r["before"]["score"], "3/4");
}

#[test]
fn installation_can_be_pointless_after_paying_for_sensing() {
    let mut v = sensor();
    v["actions"][0] = json!({"cost":2,"signals":[[[1,0],[0,0]],[[0,0],[0,1]]]});
    v["before"]["budget"] = json!(1);
    v["after"] = json!({"budget":0,"supports":[[0,1]]});
    check(v.clone(), "1/2");
    v["before"]["budget"] = json!(2);
    check(v, "0");
}

#[test]
fn replay_measures_the_actual_error_of_nonoptimal_claims() {
    let mut v = triangle();
    v["certificate"] = json!({"prior":[1,0,0],"cover":[[[0,1]]]});
    let bounded = run(&v).unwrap();
    assert_eq!(bounded["verdict"], "bounded");
    assert_eq!(bounded["lower"], "0");
    assert_eq!(bounded["upper"], "1");
    for cover in
        [json!([[[3, 1]]]), json!([[[1, 1], [1, 1]]]), json!([[[0, "1/2"]]]), json!([[[0, -1], [1, 2]]]), json!([])]
    {
        v["certificate"]["cover"] = cover;
        assert!(run(&v).is_err());
    }
}

#[test]
fn malformed_observations_and_unpayable_steps() {
    let mut v = sensor();
    v["actions"][0]["cost"] = json!(0);
    assert!(run(&v).is_err());
    v = sensor();
    v["actions"][0]["signals"][1][1][1] = json!("0");
    assert!(run(&v).is_err());
    v = sensor();
    v["actions"][0]["signals"][0][0][1] = json!("-1/4");
    assert!(run(&v).is_err());
    v = sensor();
    v["before"]["supports"] = json!([[0, 0]]);
    assert!(run(&v).is_err());
    v = sensor();
    v["states"] = json!(0);
    assert!(run(&v).is_err());
}

#[test]
fn state_transitions_and_late_stopping_matter() {
    // Reach state 1 at times one or two, then leave it forever.
    let mut v = json!({"states":4,"actions":[{"cost":1,"signals":[
        [[0,"1/2",0,0],[0,0,0,1],[0,1,0,0],[0,0,0,1]],
        [[0,0,"1/2",0],[0,0,0,0],[0,0,0,0],[0,0,0,0]]
    ]}],"before":{"budget":1,"supports":[[1]]},"after":{"budget":2,"supports":[[1]]}});
    let x = check(v.clone(), "1/2");
    assert_eq!(x["after"]["score"], "1");
    assert_eq!(x["before"]["score"], "1/2");
    v["before"]["budget"] = json!(2);
    v["after"]["budget"] = json!(3);
    check(v, "0");
}

#[test]
fn only_the_empty_claim_and_strictly_worse_libraries() {
    let mut v = triangle();
    v["after"]["supports"] = json!([]);
    check(v.clone(), "0");
    v["before"]["supports"] = json!([]);
    check(v.clone(), "0");
    v["after"]["supports"] = json!([[1]]);
    check(v, "1");
}

#[test]
fn guard_exhaustion_remains_open() {
    let all: Vec<Vec<usize>> = (0..1usize << 10)
        .filter(|x| x.count_ones() == 5)
        .map(|x| (0..10).filter(|i| x & (1usize << i) != 0).collect())
        .take(128)
        .collect();
    let m: Vec<Vec<u8>> = (0..10).map(|i| (0..10).map(|j| u8::from((i + 1) % 10 == j)).collect()).collect();
    let v = json!({"states":10,"actions":[{"cost":1,"signals":[m]}],
        "before":{"budget":1,"supports":all},"after":{"budget":0,"supports":[]}});
    let r = run(&v).unwrap();
    assert_eq!(r["verdict"], "not_concluded");
    assert_eq!(r["reason"], "frontier width limit");
}

fn gate(reveal: bool) -> Value {
    let mut v = json!({"task":"discover","states":4,"safe":[0,1,2],"actions":[]});
    for i in 0..2 {
        let mut a = json!([[0, 0, 0, 1], [0, 0, 0, 1], ["1/2", 0, 0, 0], [0, 0, 0, 1]]);
        a[i][3] = json!(0);
        a[i][i] = json!(1);
        let mut b = json!([[0, 0, 0, 0], [0, 0, 0, 0], [0, "1/2", 0, 0], [0, 0, 0, 0]]);
        if reveal && i == 1 {
            b[1] = a[1].clone();
            a[1] = json!([0, 0, 0, 0]);
        }
        if !reveal {
            a[2][1] = json!("1/2")
        }
        let signals = if reveal { json!([a, b]) } else { json!([a]) };
        v["actions"].as_array_mut().unwrap().push(json!({"cost":1,"signals":signals}));
    }
    v
}

fn replay_bound(mut d: Value, lower: &str, upper: &str) -> Value {
    let r = run(&d).unwrap();
    assert_eq!(r["lower"], lower, "{r}");
    assert_eq!(r["upper"], upper, "{r}");
    assert_eq!(r["verdict"], if lower == upper { "exact" } else { "bounded" });
    d["library"] = r["library"].clone();
    d["certificate"] = r["comparison"]["certificate"].clone();
    assert_eq!(run(&d).unwrap(), r);
    r
}

#[test]
fn discovery_needs_no_start_and_replay_needs_no_optimizer() {
    let mut d = gate(true);
    let r = run(&d).unwrap();
    assert_eq!(r["verdict"], "complete");
    assert_eq!(
        r["library"],
        json!([
            {"support":[0,2],"action":0,"then":[0,1]},
            {"support":[1,2],"action":1,"then":[0,1]}
        ])
    );
    assert_eq!(r["support_work"]["stabilization"], 1);
    d["library"] = r["library"].clone();
    d["task"] = json!("verify");
    assert_eq!(run(&d).unwrap()["verdict"], "valid_rules");
    d["library"][0]["then"][1] = json!(0);
    assert!(run(&d).is_err());
    d["library"] = json!([{"support":[0],"action":0,"then":[0,0]}]);
    assert_eq!(run(&d).unwrap()["verdict"], "valid_rules");
    d["task"] = json!("discover");
    assert!(run(&d).is_err()); // valid, but incomplete
    d["task"] = json!("verify");
    d["library"][0]["support"] = json!([3]);
    assert!(run(&d).is_err());
}

#[test]
fn exact_infinite_safety_uses_only_visible_branches() {
    let mut d = gate(true);
    d["task"] = json!("safety");
    d["prior"] = json!(["1/4", "1/4", "1/2", 0]);
    d["horizon"] = json!(0);
    let r = replay_bound(d.clone(), "3/4", "1");
    assert_eq!(r["comparison"]["upper"], "1/2");
    assert_eq!(r["all_priors_exact"], false);
    d["horizon"] = json!(1);
    let r = replay_bound(d, "3/4", "3/4");
    assert_eq!(r["all_priors_exact"], true);
    let mut d = gate(false);
    d["task"] = json!("safety");
    d["prior"] = json!([0, 0, 1, 0]);
    d["horizon"] = json!(1);
    let r = replay_bound(d.clone(), "1/2", "1");
    assert_eq!(r["block"], 2);
    assert_eq!(r["library"][0]["support"], json!([0]));
    assert_eq!(r["library"][1]["support"], json!([1]));
    d["horizon"] = json!(2);
    assert_eq!(replay_bound(d, "1/2", "1/2")["all_priors_exact"], true);
}

#[test]
fn transfer_uses_edges_while_quantitative_claims_use_actual_weights() {
    let mut d = gate(false);
    d["library"] = run(&d).unwrap()["library"].clone();
    for a in d["actions"].as_array_mut().unwrap() {
        a["signals"][0][2] = json!(["1/8", "7/8", 0, 0]);
    }
    d["task"] = json!("safety");
    d["horizon"] = json!(2);
    d["prior"] = json!([0, 0, 1, 0]);
    let r = replay_bound(d.clone(), "7/8", "7/8");
    assert_eq!(r["min_positive"], "1/8");
    d["actions"][0]["signals"][0][0] = json!(["1/2", 0, 0, "1/2"]);
    assert!(run(&d).is_err());
}

#[test]
fn leaving_and_returning_distinguishes_safety_from_eventual_safety() {
    let mut d = json!({"task":"safety","states":3,"safe":[0,2],"actions":[
        {"cost":1,"signals":[[[0,1,0],[0,0,1],[0,0,1]]]}],"prior":[1,0,0],"horizon":1});
    let r = replay_bound(d.clone(), "0", "0");
    assert_eq!(r["all_priors_exact"], true);
    d["task"] = json!("eventual");
    d["horizon"] = json!(0);
    let r = replay_bound(d.clone(), "0", "1");
    assert_eq!(r["at_prior"]["first"], "0");
    assert_eq!(r["at_prior"]["second"], "0");
    assert_eq!(r["comparison"]["lower"], "1");
    assert_eq!(r["comparison_kind"], "one_step_gain");
    d["horizon"] = json!(1);
    assert_eq!(replay_bound(d.clone(), "1", "1")["all_priors_exact"], false);
    d["horizon"] = json!(2);
    assert_eq!(replay_bound(d, "1", "1")["all_priors_exact"], true);
}

#[test]
fn a_finite_increase_is_not_a_tail_error_bound() {
    let mut d = json!({"task":"eventual","states":2,"safe":[1],
        "actions":[{"cost":1,"signals":[[["3/4","1/4"],[0,1]]]}],"prior":[1,0],"horizon":1});
    let r = replay_bound(d.clone(), "7/16", "1");
    assert_eq!(r["comparison"]["upper"], "3/16");
    assert_eq!(r["all_priors_exact"], false);
    d["task"] = json!("safety");
    replay_bound(d.clone(), "0", "0");
    d["safe"] = json!([]);
    assert_eq!(replay_bound(d.clone(), "0", "0")["library"][0]["support"], json!([]));
    d["safe"] = json!([0, 1]);
    let r = replay_bound(d, "1", "1");
    assert_eq!(r["support_work"]["stabilization"], 0);
    assert_eq!(r["block"], 1);
}

#[test]
fn partial_certificates_and_invalid_contracts_fail_closed() {
    let mut d = gate(false);
    d["task"] = json!("safety");
    d["horizon"] = json!(1);
    d["prior"] = json!([0, 0, 0, 0]);
    assert!(run(&d).is_err());
    d["prior"] = json!([0, 0, 1, 0]);
    d["actions"][0]["cost"] = json!(2);
    assert!(run(&d).is_err());
    d["actions"] = json!([]);
    assert!(run(&d).is_err());
    d["actions"] = gate(false)["actions"].clone();
    d["certificate"] = json!({"prior":[1,0,0,0],"cover":[]});
    assert!(run(&d).is_err());
    d["task"] = Value::Null;
    assert!(run(&d).is_err());
}

#[test]
fn same_signal_from_different_sources_cannot_be_disambiguated() {
    // One source appears to reveal its next state. But on action one,
    // a different source can produce the same signal at a different state.
    let mut d = gate(true);
    d["actions"][1]["signals"][0][1] = json!([0, 1, 0, 0]);
    d["actions"][1]["signals"][1][1] = json!([0, 0, 0, 0]);
    d["task"] = json!("safety");
    d["prior"] = json!([0, "1/2", "1/2", 0]);
    d["horizon"] = json!(1);
    let r = replay_bound(d.clone(), "3/4", "1");
    assert_eq!(r["library"][0]["support"], json!([1]));
    d["horizon"] = json!(2);
    replay_bound(d, "3/4", "3/4");
}
