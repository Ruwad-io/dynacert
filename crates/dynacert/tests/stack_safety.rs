use dynacert::api;
use serde_json::{json, Value};
use std::collections::BTreeSet;

fn run(d: &Value) -> Result<Value, String> {
    api::call("stack_safety", d)
}

fn checked(d: &Value) -> Value {
    let out = run(d).unwrap();
    let mut again = d.clone();
    again["certificate"] = out["certificate"].clone();
    assert_eq!(out, run(&again).unwrap());
    out
}

fn movement(from: usize, to: usize, stack: usize, pop: usize, push: &[usize]) -> Value {
    json!({"from":from,"to":to,"stack":stack,"pop":pop,"push":push})
}

// x is in binary, low bit on top, the high 1 represented by a marker.
// y is unary. Q halves x and increments y, or sets x=2 at x=1.
// R doubles x and decrements y. The alarm tests odd x > 1 in Q.
fn counter() -> Value {
    let mut moves = vec![
        movement(0, 1, 0, 0, &[]),
        movement(0, 2, 0, 2, &[0, 2]),
        movement(0, 5, 0, 1, &[]),
        movement(2, 3, 0, 0, &[0]),
        movement(3, 4, 1, 0, &[]),
        movement(3, 0, 1, 2, &[2]),
    ];
    for a in [0, 2] {
        moves.push(movement(1, 0, 1, a, &[0, a]));
    }
    for a in 0..3 {
        moves.push(movement(4, 3, 0, a, &[0, a]));
    }
    json!({"states":["Q","inc","A","R","double","bad"],"initial":0,"bad":5,"alphabet":["zero","one","end"],
        "stacks":[[2],[2]],"moves":moves})
}

#[test]
fn all_time_safety_and_spurious_alarm() {
    assert!(api::COMMANDS.contains(&"stack_safety"));
    let mut d = counter();
    let result = checked(&d);
    assert_eq!(result["exact_projection"], false);
    assert_eq!(result["projected_alarm"], false);
    assert_eq!(result["verdict"], "proved");
    d["watch"] = json!(1);
    let out = checked(&d);
    assert_eq!(out["projected_alarm"], true);
    assert_eq!(out["verdict"], "not concluded");
    d["watch"] = json!(0);
    d["stacks"][0] = json!([1, 2]);
    assert_eq!(checked(&d)["verdict"], "not concluded");
    d["certificate"] = result["certificate"].clone();
    assert!(run(&d).is_err());
}

#[test]
fn nested_erasures_and_partial_proofs() {
    // The alarm is reached only after expanding 2^200 leaves.
    let k = 200;
    let mut moves = vec![movement(0, 0, 0, 0, &[]), movement(0, 1, 0, k + 1, &[])];
    for i in 1..=k {
        moves.push(movement(0, 0, 0, i, &[i - 1, i - 1]));
    }
    let alphabet: Vec<_> = (0..k + 2).map(|i| i.to_string()).collect();
    let mut d = json!({"states":["s","bad"],"initial":0,"bad":1,"alphabet":alphabet,
        "stacks":[[k,k+1]],"moves":moves});
    let out = checked(&d);
    assert_eq!(out["verdict"], "false");
    assert_eq!(out["exact_projection"], true);
    let derivation = out["certificate"]["derived"].as_array().unwrap();
    assert_eq!(derivation.len(), k + 2);
    d["certificate"] = json!({"derived":&derivation[..k+1]});
    assert!(run(&d).is_err());
    d["certificate"] = out["certificate"].clone();
    d["certificate"]["derived"].as_array_mut().unwrap().reverse();
    assert!(run(&d).is_err());
    d.as_object_mut().unwrap().remove("certificate");
    d["stacks"] = json!([[k]]);
    assert_eq!(checked(&d)["verdict"], "proved");
}

#[test]
fn bottom_marker_for_empty_stacks() {
    let mut d = json!({"states":["s","bad"],"initial":0,"bad":1,"alphabet":["z"],
        "stacks":[[],[]],"moves":[movement(0,1,1,0,&[])]});
    let out = checked(&d);
    assert_eq!(out["verdict"], "not concluded");
    assert!(out["certificate"]["derived"].as_array().unwrap().contains(&json!([0, 1, 1, 0])));
    d["watch"] = json!(1);
    assert_eq!(checked(&d)["verdict"], "proved");
    d["initial"] = json!(1);
    d["watch"] = json!(0);
    assert_eq!(checked(&d)["verdict"], "false");
    d["watch"] = json!(2);
    assert!(run(&d).is_err());
}

#[test]
fn no_self_justifying_cycles_and_no_missing_closure() {
    let mut d = json!({"states":["s","bad"],"initial":0,"bad":1,"alphabet":["a","z"],
        "stacks":[[0]],"moves":[movement(0,0,0,0,&[0]),movement(0,1,0,1,&[])]});
    assert_eq!(checked(&d)["verdict"], "proved");
    for cert in [
        json!({"derived":[[0,0,1,0]]}),
        json!({"derived":[[0,0,1,1]]}),
        json!({"derived":[[0,1,1,1]]}),
        json!({"closed":[]}),
        json!({"closed":[[0,1,1],[0,1,1]]}),
        json!({"closed":[[0,1,1],[0,0,1]]}),
        json!({"closed":[[0,1,1],[1,1,1]]}),
        json!({"closed":[[0,1,1],[1,3,1]]}),
        json!({"closed":[[0,1,1]],"derived":[]}),
        json!({"extra":[]}),
        Value::Null,
    ] {
        d["certificate"] = cert;
        assert!(run(&d).is_err(), "{d}");
    }
    // A nonminimal closed superset excluding the initial stack is valid.
    d["certificate"] = json!({"closed":[[0,1,1],[0,0,0]]});
    assert_eq!(run(&d).unwrap()["verdict"], "proved");
}

#[test]
fn compare_with_all_paths_in_nongrowing_systems() {
    let options = [
        (0, 0, 0, vec![1]),
        (0, 1, 0, vec![]),
        (0, 0, 1, vec![]),
        (0, 2, 1, vec![0]),
        (1, 0, 0, vec![0]),
        (1, 1, 1, vec![0]),
        (1, 2, 0, vec![]),
        (1, 1, 1, vec![]),
    ];
    for mask in 0usize..1 << options.len() {
        let selected: Vec<_> = options.iter().enumerate().filter(|(i, _)| mask >> i & 1 == 1).map(|(_, m)| m).collect();
        let moves: Vec<_> = selected.iter().map(|(p, q, a, u)| movement(*p, *q, 0, *a, u)).collect();
        for n in 0..=3 {
            for bits in 0..1 << n {
                let word: Vec<usize> = (0..n).map(|i| (bits >> i) & 1usize).collect();
                let mut todo = vec![(0, word.clone())];
                let mut seen = BTreeSet::new();
                let mut alarm = false;
                while let Some((p, w)) = todo.pop() {
                    if !seen.insert((p, w.clone())) {
                        continue;
                    }
                    alarm |= p == 2;
                    for &&(s, q, a, ref u) in &selected {
                        if s == p && w.first() == Some(&a) {
                            todo.push((q, [u.as_slice(), &w[1..]].concat()));
                        }
                    }
                }
                let d = json!({"states":["s","t","bad"],"initial":0,"bad":2,"alphabet":["a","b"],
                    "stacks":[word],"moves":moves});
                assert_eq!(checked(&d)["verdict"], if alarm { "false" } else { "proved" }, "{d}");
            }
        }
    }
}
