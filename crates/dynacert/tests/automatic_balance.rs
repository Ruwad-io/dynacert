use dynacert::api;
use serde_json::{json, Value};

fn run(x: &Value) -> Result<Value, String> {
    api::call("automatic_balance", x)
}

fn fails(mut x: Value, kind: &str) -> Value {
    let out = run(&x).unwrap();
    assert_eq!(out["verdict"], "not_concluded", "{out}");
    assert_eq!(out["issue"]["kind"], kind, "{out}");
    x["challenge"] = out["challenge"].clone();
    assert_eq!(out, run(&x).unwrap());
    out
}

// All binary names i of every positive length. The problem requires
// X_0=1, X_last=0 and X_i=X_(i+1) for every nonterminal i.
// At i a transducer reads i and i+1, the positive port goes to i+1,
// and the negative goes to i-1. Active terms carry X_(i+1) and -X_i.
fn chain(ranked: bool) -> Value {
    let mut next = Vec::new();
    let mut forbidden = Vec::new();
    for state in 0..8 {
        let z = state & 1 == 1;
        let carry = state & 2 == 2;
        let ok = state & 4 == 4;
        let mut row = vec![];
        let mut table = String::new();
        for u in 0..4 {
            let (x, y) = (u & 1, u >> 1);
            let z1 = z && x == 0;
            let c1 = carry && x == 1;
            let ok1 = ok && y == x ^ i32::from(carry);
            row.push(usize::from(z1) + 2 * usize::from(c1) + 4 * usize::from(ok1));
            let bad = (z && x != 1) || (carry && x != 0) || (!carry && ok && x != y);
            table.push(if bad { '1' } else { '0' });
        }
        next.push(row);
        forbidden.push(table);
    }
    let mut nodes = Vec::new();
    for state in 0..4 {
        let borrow = state & 1;
        let carry = state >> 1;
        let mut edges = Vec::new();
        for x in 0..2 {
            let prev = x ^ borrow;
            let after = x ^ carry;
            let to = borrow * (1 - x) + 2 * carry * x;
            let levels = if ranked { format!("{}{}", 1 - x, 1 - prev) } else { "00".to_string() };
            edges.push(json!([x, to, x + 2 * after, format!("{after}{prev}"), levels]));
        }
        let groups = match state {
            0 if ranked => json!([[0], [1]]),
            0 => json!([[0, 1]]),
            1 => json!([[0]]),
            2 => json!([[1]]),
            _ => json!([]),
        };
        nodes.push(json!({"edges":edges,"groups":groups}));
    }
    json!({"length":"all","system":{"initial":7,"next":next,"forbidden":forbidden},
        "certificate":{"initial":3,"pairs":[{"positive":[1],"negative":[0],"weights":[0,1]}],"nodes":nodes}})
}

#[test]
fn all_lengths_and_large_fixed_length_with_both_priority_modes() {
    for ranked in [false, true] {
        let mut x = chain(ranked);
        let ans = run(&x).unwrap();
        assert_eq!(ans["verdict"], "proved", "{ans}");
        assert_eq!(ans["property"], "no_global_assignment");
        assert_eq!(ans["ports"], 2);
        for b in [1, 2, 7, 130, 1024] {
            x["length"] = json!("1".repeat(b));
            assert_eq!(run(&x).unwrap()["verdict"], "proved");
        }
        x["challenge"] = json!("0".repeat(1024));
        assert!(run(&x).is_err());
    }
}

#[test]
fn pairing_address_rank_and_positivity_are_independent() {
    let mut x = chain(true);
    x["certificate"]["nodes"][0]["groups"] = json!([[0, 1]]);
    // At length one there is no internal name.
    let a = fails(x.clone(), "priority");
    assert_eq!(a["challenge"].as_str().unwrap().len(), 2);
    x["length"] = json!("1");
    assert_eq!(run(&x).unwrap()["verdict"], "proved");
    let mut x = chain(false);
    x["certificate"]["nodes"][3]["edges"][0][4] = json!("10");
    fails(x, "reciprocity");
    let mut x = chain(false);
    x["certificate"]["nodes"][3]["edges"][1][3] = json!("01");
    fails(x, "reciprocity");
    let mut x = chain(false);
    x["certificate"]["pairs"][0]["negative"] = json!([1]);
    // With no local change of sign on the interior, both endpoints
    // must still use identical addresses. Keep terminal bits forbidden.
    x["system"]["forbidden"] = json!(vec!["1111"; 8]);
    fails(x, "reciprocity");
    let mut x = chain(false);
    x["certificate"]["pairs"][0]["weights"] = json!([0, 0]);
    assert_eq!(fails(x, "balance")["challenge"], "0");
    let mut x = chain(false);
    x["system"]["forbidden"] = json!(vec!["0000"; 8]);
    fails(x, "balance");
}

fn vacuous(nodes: Value) -> Value {
    json!({"length":"all","system":{"initial":0,"next":[[0]],"forbidden":["1"]},
        "certificate":{"initial":0,"pairs":[],"nodes":nodes}})
}

#[test]
fn coverage_counts_paths_and_not_just_labels() {
    let x = vacuous(json!([{"edges":[[0,0,0,"",""],[0,0,0,"",""]],"groups":[]}]));
    // Total number is exactly 2^b. All paths read the same name.
    fails(x, "ambiguous");
    let mut x = vacuous(json!([{"edges":[[0,0,0,"",""],[1,1,0,"",""]],"groups":[]},
        {"edges":[[0,0,0,"",""],[1,1,0,"",""]]}]));
    x["length"] = json!("1".repeat(130));
    let out = fails(x, "missing");
    assert!(out["challenge"].as_str().unwrap().ends_with('1'));
    // Predict the last bit at the first transition. Exactly one
    // nondeterministic path survives for every nonempty name.
    let mut nodes = vec![json!({"edges":[[0,1,0,"",""],[0,3,0,"",""],[1,2,0,"",""],[1,4,0,"",""]]})];
    for i in 1..=4 {
        let offset = if i <= 2 { 1 } else { 3 };
        let mut node = json!({"edges":[[0,offset,0,"",""],[1,offset+1,0,"",""]]});
        if i == 1 || i == 4 {
            node["groups"] = json!([]);
        }
        nodes.push(node);
    }
    let mut x = vacuous(json!(nodes));
    assert_eq!(run(&x).unwrap()["verdict"], "proved");
    x["certificate"]["nodes"][4].as_object_mut().unwrap().remove("groups");
    assert_eq!(fails(x, "missing")["challenge"], "1");
}

#[test]
fn first_missing_length_and_late_mismatch() {
    let mut nodes = Vec::new();
    for i in 0..20 {
        let j = (i + 1) % 20;
        let mut row = json!({"edges":[[0,j,0,"",""],[1,j,0,"",""]]});
        if i != 0 {
            row["groups"] = json!([]);
        }
        nodes.push(row);
    }
    let mut x = vacuous(json!(nodes));
    let out = fails(x.clone(), "missing");
    assert_eq!(out["challenge"].as_str().unwrap().len(), 20);
    x["length"] = json!("1".repeat(21));
    assert_eq!(run(&x).unwrap()["verdict"], "proved");
    x["length"] = json!("1".repeat(80));
    assert_eq!(fails(x, "missing")["challenge"].as_str().unwrap().len(), 80);
}

#[test]
fn exhaustive_port_and_rank_corruption_agrees_with_direct_name_replay() {
    for edge in 0..2 {
        for node in 0..4 {
            for field in [3, 4] {
                for text in ["00", "01", "10", "11"] {
                    let mut x = chain(true);
                    x["length"] = json!("111");
                    x["certificate"]["nodes"][node]["edges"][edge][field] = json!(text);
                    let a = run(&x).unwrap();
                    let mut bad = false;
                    for name in 0..8 {
                        x["challenge"] = json!(format!("{name:03b}"));
                        if run(&x).is_ok() {
                            bad = true;
                        }
                    }
                    assert_eq!(a["verdict"] == "not_concluded", bad, "{x}");
                }
            }
        }
    }
}

#[test]
fn invalid_encodings_are_not_semantic_verdicts() {
    for (pointer, value) in [
        ("/length", json!(10)),
        ("/length", json!("")),
        ("/challenge", json!("0x1")),
        ("/system/next/0", json!([1, 1])),
        ("/system/initial", json!(9)),
        ("/system/forbidden/2", json!("01x0")),
        ("/certificate/pairs/0/negative", json!([2])),
        ("/certificate/pairs/0/positive", json!([])),
        ("/certificate/pairs/0/weights", json!(["1/2", 1])),
        ("/certificate/nodes/0/groups", json!([[1, 1]])),
        ("/certificate/nodes/0/groups", json!([[]])),
        ("/certificate/nodes/0/edges/0/3", json!("0")),
        ("/certificate/nodes/0/edges/0/2", json!(4)),
    ] {
        let mut x = chain(true);
        if pointer == "/challenge" {
            x["challenge"] = value;
        } else {
            *x.pointer_mut(pointer).unwrap() = value;
        }
        assert!(run(&x).is_err(), "{x}");
    }
}
