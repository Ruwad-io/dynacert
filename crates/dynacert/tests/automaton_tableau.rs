use dynacert::api::call;
use serde_json::{json, Value};

fn run(input: &Value) -> Value {
    call("automaton_tableau", input).unwrap()
}

// An explicit tree for four rows of sixteen sites. This oracle uses no
// carries, pruning, cyclic diagram, or linear generator from the checker.
fn full_tree(rule: &[usize]) -> Value {
    let rows = |n: usize, degree: usize| -> Vec<Vec<usize>> {
        (0..n).map(|i| (0..degree).map(|j| i * degree + j).collect()).collect()
    };
    let mut labels = [[0_usize]; 64];
    let mut row = [0; 16];
    row[0] = 1;
    for t in 0..4 {
        let mut next = [0; 16];
        for x in 0..16 {
            let a = 2 * (t % 2) + x % 2;
            let b = 2 * (t / 2) + (x / 2) % 2;
            labels[16 * a + 4 * b + 2 * ((x / 4) % 2) + x / 8] = [row[x]];
            next[x] = rule[4 * row[(x + 15) % 16] + 2 * row[x] + row[(x + 1) % 16]];
        }
        row = next;
    }
    json!({"mode":"check","alphabet":2,"rule":rule,"blank":0,"seed":1,"forbidden":[],
        "certificate":{"start":0,"prefix":[rows(1,4),rows(4,4)],"repeat":null,
                       "tail":[rows(16,2),rows(32,2)],"labels":labels.as_slice()}})
}

#[test]
fn all_binary_local_rules_match_direct_iteration_and_reject_single_cell_changes() {
    for code in 0_usize..256 {
        let rule: Vec<_> = (0..8).map(|i| (code >> i) & 1).collect();
        let mut input = full_tree(&rule);
        assert_eq!(run(&input)["verdict"], "proved");
        for j in 0..64 {
            let old = input["certificate"]["labels"][j][0].as_u64().unwrap();
            input["certificate"]["labels"][j][0] = json!(1 - old);
            assert_eq!(run(&input)["verdict"], "not concluded");
            input["certificate"]["labels"][j][0] = json!(old);
        }
    }
}

fn generate(coefficients: [usize; 3]) -> Value {
    run(&json!({"mode":"linear","coefficients":coefficients}))
}

fn finite(mut input: Value, bits: usize) -> Value {
    let graph = input["certificate"]["repeat"].take();
    input["certificate"]["prefix"] = json!(vec![graph; bits]);
    input
}

fn read(d: &Value, bits: usize, t: usize, x: usize) -> usize {
    let mut node = d["start"].as_u64().unwrap() as usize;
    for i in 0..bits {
        let letter = 2 * ((t >> i) & 1) + ((x >> i) & 1);
        node = d["repeat"][node][letter].as_u64().unwrap() as usize;
    }
    for i in 0..2 {
        node = d["tail"][i][node][(x >> (bits + i)) & 1].as_u64().unwrap() as usize;
    }
    d["labels"][node][0].as_u64().unwrap() as usize
}

#[test]
fn linear_certificates_match_direct_iteration_including_wraparound() {
    for mask in 0..8 {
        let [a, b, c] = [(mask >> 2) & 1, (mask >> 1) & 1, mask & 1];
        let input = generate([a, b, c]);
        let report = run(&input);
        assert_eq!(report["verdict"], "proved", "{report}");
        assert_eq!(report["scope"], json!({"min_time_bits":0,"all_larger":true}));
        for r in 0..=6 {
            let n = 4 << r;
            let mut row = vec![0; n];
            row[0] = 1;
            for t in 0..(1 << r) {
                for x in 0..n {
                    assert_eq!(read(&input["certificate"], r, t, x), row[x]);
                }
                row = (0..n).map(|x| (a * row[(x + n - 1) % n] + b * row[x] + c * row[(x + 1) % n]) % 2).collect();
            }
            assert_eq!(run(&finite(input.clone(), r))["verdict"], "proved");
        }
    }
}

#[test]
fn a_rule_can_reach_an_alarm_but_not_from_the_single_seed() {
    // A one-site pulse travels to the left. Two adjacent pulses would set
    // the alarm. This extension also tests a nonempty forbidden alphabet.
    let mut input = generate([0, 0, 1]);
    input["alphabet"] = json!(3);
    input["forbidden"] = json!([2]);
    let mut rule = Vec::new();
    for l in 0..3 {
        for c in 0..3 {
            for r in 0..3 {
                rule.push(if l == 2 || c == 2 || r == 2 || c * r == 1 { 2 } else { r });
            }
        }
    }
    input["rule"] = json!(rule);
    assert_eq!(run(&input)["verdict"], "proved");
    let mut broken = input.clone();
    broken["rule"][1] = json!(2);
    let report = run(&broken);
    assert_eq!(report["verdict"], "not concluded");
    assert_eq!(report["certificate_error"]["kind"], "local_step");
    assert_eq!(report["certificate_error"]["triple"], json!([0, 0, 1]));
    assert_eq!(report["certificate_error"]["address"], json!({"time_bits":1,"time_binary":"0","site_binary":"111"}));
    // At r=0 the only time is 0. No update is required.
    assert_eq!(run(&finite(broken, 0))["verdict"], "proved");
    let mut large = finite(input, 128);
    let report = run(&large);
    assert_eq!(report["scope"], json!({"min_time_bits":128,"all_larger":false}));
    assert_eq!(report["verdict"], "proved");
    large["rule"][1] = json!(2);
    let error = &run(&large)["certificate_error"]["address"];
    assert_eq!(error["time_binary"], "0".repeat(128));
    assert_eq!(error["site_binary"], "1".repeat(130));
}

#[test]
fn an_inconsistent_diagram_cannot_refute_safety() {
    let mut input = generate([1, 1, 0]);
    input["forbidden"] = json!([1]);
    let r = run(&input);
    assert_eq!(r["verdict"], "false");
    assert_eq!(
        r["counterexample"],
        json!({"address":{"time_bits":0,"time_binary":"0","site_binary":"00"},"label":[1]})
    );
    input["seed"] = json!(0);
    let r = run(&input);
    assert_eq!(r["verdict"], "not concluded");
    assert!(r.get("counterexample").is_none());
    assert_eq!(r["certificate_error"]["kind"], "initial_condition");
    input["seed"] = json!(1);
    input["rule"][0] = json!(1);
    let r = run(&input);
    assert_eq!(r["verdict"], "not concluded");
    assert!(r.get("counterexample").is_none());
    assert_eq!(r["certificate_error"]["kind"], "local_step");
}

#[test]
fn mixed_labels_distinguish_may_and_must() {
    let mut input = generate([1, 0, 1]);
    input["certificate"] = json!({"start":0,"prefix":[],"repeat":[[0,0,0,0]],
        "tail":[[[0,0]],[[0,0]]],"labels":[[0,1]]});
    assert_eq!(run(&input)["verdict"], "proved");
    input["forbidden"] = json!([0]);
    let report = run(&input);
    assert_eq!(report["verdict"], "not concluded");
    assert_eq!(report["mixed_label"]["label"], json!([0, 1]));
    input["forbidden"] = json!([0, 1]);
    assert_eq!(run(&input)["verdict"], "false");
}

#[test]
fn overlapping_pairs_detect_inconsistent_independent_labels() {
    // At time zero use symbols 0,1. Then encode (center,right) as
    // 2 + 2*center + right. The underlying dynamics is the identity.
    let mut rule = Vec::new();
    for l in 0..7 {
        for c in 0..7 {
            for r in 0..7 {
                let raw = l < 2 && c < 2 && r < 2;
                let pairs = [l, c, r].iter().all(|x| (2..6).contains(x));
                rule.push(if raw {
                    2 + 2 * c + r
                } else if pairs && l % 2 == (c - 2) / 2 && c % 2 == (r - 2) / 2 {
                    c
                } else {
                    6
                });
            }
        }
    }
    // Three bits say whether time is zero, site is zero, site is all ones.
    let graph = |arity| -> Vec<Vec<usize>> {
        (0..8)
            .map(|state| (0..arity).map(|a| state & (usize::from(a < 2) + if a % 2 == 0 { 2 } else { 4 })).collect())
            .collect()
    };
    let labels: Vec<_> = (0..8)
        .map(|s| {
            let c = usize::from(s & 2 != 0);
            let r = usize::from(s & 4 != 0);
            [if s & 1 == 1 { c } else { 2 + 2 * c + r }]
        })
        .collect();
    let mut input = json!({"mode":"check","alphabet":7,"rule":rule,"blank":0,"seed":1,"forbidden":[6],
        "certificate":{"start":7,"prefix":[],"repeat":graph(4),"tail":[graph(2),graph(2)],"labels":labels}});
    assert_eq!(run(&input)["verdict"], "proved");
    for extra in [0, 1, 2, 3, 5] {
        input["certificate"]["labels"][2] = json!([4, extra]);
        let report = run(&input);
        assert_eq!(report["verdict"], "not concluded");
        assert_eq!(report["certificate_error"]["expected"], 6);
    }
}

#[test]
fn malformed_inputs_are_refused_including_unreachable_nodes() {
    for v in [
        json!({"mode":"linear","coefficients":[1,2,0]}),
        json!({"mode":"linear","coefficients":[0,1]}),
        json!({"mode":"linear","coefficients":[1,1,1],"depth":5}),
        json!({}),
    ] {
        assert!(call("automaton_tableau", &v).is_err());
    }
    for (path, bad) in [
        ("/alphabet", json!(0)),
        ("/rule", json!([])),
        ("/alphabet", json!(u64::MAX)),
        ("/rule/1", json!(2)),
        ("/blank", json!(-1)),
        ("/seed", json!(0.1)),
        ("/forbidden", json!([2])),
        ("/certificate/start", json!(8)),
        ("/certificate/prefix", json!([[]])),
        ("/certificate/repeat/7/0", json!(100)),
        ("/certificate/repeat", json!([[0, 0, 0, 0]])),
        ("/certificate/tail/1/5", json!([0])),
        ("/certificate/tail", json!([])),
        ("/certificate/labels/1", json!([])),
        ("/certificate/labels/0", json!([0, 2])),
    ] {
        let mut v = generate([0, 0, 0]);
        *v.pointer_mut(path).unwrap() = bad;
        assert!(call("automaton_tableau", &v).is_err(), "{path}");
    }
}
