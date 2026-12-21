use dynacert::api::call;
use serde_json::{json, Value};

fn run(data: &Value) -> Value {
    let a = call("transition_bound", data).unwrap();
    let mut verify = data.clone();
    verify["task"] = json!("verify");
    verify["certificate"] = a["certificate"].clone();
    assert_eq!(call("transition_bound", &verify).unwrap(), a);
    a
}

#[test]
fn contact_and_both_signs() {
    // The true two-cycle has mean zero. Below slope one its first row wins.
    let mut d = json!({"task":"search","slope":1,"samples":[[[0],[1],-1],[[1],[0],1]]});
    let a = run(&d);
    assert_eq!(a["sign"], "contact");
    assert_eq!(a["certificate"]["value"], "0");
    d["slope"] = json!("1/3");
    assert_eq!(run(&d)["certificate"]["value"], "-2/3");
    d["slope"] = json!(2);
    d["samples"][1][2] = json!(2);
    let b = run(&d);
    assert_eq!(b["certificate"]["value"], "1/2");
    assert_eq!(b["sign"], "strict");
    assert_eq!(b["certificate"]["cycle"].as_array().unwrap().len(), 2);
}

#[test]
fn wrong_witnesses_are_refused() {
    let mut d = json!({"task":"search","slope":3,"samples":[[[0],[1],-1],[[1],[0],1]]});
    d["certificate"] = run(&d)["certificate"].clone();
    d["task"] = json!("verify");
    for (field, val) in [
        ("cycle", json!([0])),
        ("cycle", json!([2])),
        ("cycle", json!([])),
        ("potential", json!([0, 0])),
        ("value", json!("1/10")),
    ] {
        let mut bad = d.clone();
        bad["certificate"][field] = val;
        assert!(call("transition_bound", &bad).is_err());
    }
}

#[test]
fn finite_scope_and_shapes() {
    let mut d = json!({"task":"search","slope":1,"samples":[[[],[],"3/7"]]});
    let a = run(&d);
    assert_eq!(a["scope"], "finite_transitions");
    assert_eq!(a["certificate"]["value"], "3/7");
    for rows in [
        json!([]),
        json!([[[1], [], 0]]),
        json!([[[], [], 0], [[0], [0], 0]]),
        json!([[[], []]]),
        json!([[[], [], 0.1]]),
    ] {
        let mut bad = d.clone();
        bad["samples"] = rows;
        assert!(call("transition_bound", &bad).is_err());
    }
    d["slope"] = json!(-1);
    assert!(call("transition_bound", &d).is_err());
}

#[test]
fn three_nodes_and_exact_fractional_potentials() {
    let d = json!({"task":"search","slope":10,"samples":[[[0],[1],-2],[[1],[2],"2/7"],[[2],[0],2]]});
    assert_eq!(run(&d)["certificate"]["value"], "2/21");
    // All complete graphs induced by maps of {0,1,2} with costs {-1,0,1}.
    for a in 0..27 {
        for b in 0..27 {
            let input: Vec<_> =
                (0..3).map(|k| json!([[k], [(a / 3i32.pow(k)) % 3], (b / 3i32.pow(k)) % 3 - 1])).collect();
            run(&json!({"task":"search","slope":"2/3","samples":input}));
        }
    }
}

#[test]
fn timed_rate_and_transient_budget() {
    // Mean physical rate 1. The first step needs one unit of storage.
    let mut d = json!({"task":"search","slope":3,"oscillation":1,"rate":1,"samples":[[[0],[1],1,2],[[1],[0],2,1]]});
    let exact = run(&d);
    assert_eq!(exact["sign"], "contact");
    assert_eq!(exact["value_unit"], "surplus_per_row");
    d["oscillation"] = json!("3/4");
    let low = run(&d);
    assert_eq!(low["certificate"]["value"], "-1/4");
    d["task"] = json!("verify");
    d["certificate"] = exact["certificate"].clone();
    assert!(call("transition_bound", &d).is_err());
    d["task"] = json!("search");
    d["oscillation"] = json!(3);
    d["rate"] = json!("1/2");
    assert_eq!(run(&d)["certificate"]["value"], "3/4");
    for bad in [json!(-1), json!(null), json!("invalid")] {
        let mut v = d.clone();
        v["oscillation"] = bad;
        assert!(call("transition_bound", &v).is_err());
    }
    for bad in [json!(0), json!(-1), json!(null)] {
        let mut v = d.clone();
        v["samples"][0][3] = bad;
        assert!(call("transition_bound", &v).is_err());
    }
    d["samples"][0] = json!([[0], [1], 1]);
    assert!(call("transition_bound", &d).is_err());
    let zero = json!({"task":"search","slope":5,"oscillation":0,"samples":[[[0],[1],-2],[[1],[0],2]]});
    assert_eq!(run(&zero)["certificate"]["value"], "-2");
}
