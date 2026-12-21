use dynacert::api;
use serde_json::{json, Value};

fn run(x: &Value) -> Result<Value, String> {
    api::call("query_exposure", x)
}

fn replay(mut x: Value) -> Value {
    let a = run(&x).unwrap();
    x["certificate"] = a["certificate"].clone();
    assert_eq!(a, run(&x).unwrap());
    a
}

fn sample() -> Value {
    json!({"table":["010","11"],"claims":[
        {"row":0,"value":1,"reads":[[0,0,0],[1,1,1],[1,1,1]]},
        {"row":0,"value":1,"reads":[[0,1,1],[0,2,0]]},
        {"row":1,"value":0,"reads":[]},
        {"row":0,"value":0,"reads":[[1,0,0]]}
    ]})
}

#[test]
fn choices_per_coordinate_and_partial_replay() {
    assert!(api::COMMANDS.contains(&"query_exposure"));
    let mut x = sample();
    let out = replay(x.clone());
    assert_eq!(out["verdict"], "proved");
    assert_eq!(out["active"], 3);
    assert_eq!(out["certificate"]["choices"], json!([[1, 0, 0], [2, 2]]));
    assert_eq!(out["rows"][0], json!({"label":1,"sensitive":3,"selected":3,"exposure":"5/6"}));
    assert_eq!(out["exposure"], "11/6");
    x["certificate"] = json!({"choices":[[null,0,0],[null,null]]});
    assert_eq!(replay(x.clone())["exposure"], "1/2");
    x["claims"][3]["reads"] = json!([]);
    let bad = replay(x);
    assert_eq!(bad["verdict"], "false");
    assert_eq!(bad["counterexample"], json!({"reason":"wrong_output","row":0,"claim":3,"actual":1,"claimed":0}));
    let empty = replay(json!({"table":["111"],"claims":[]}));
    assert_eq!(empty["exposure"], "0");
    assert_eq!(empty["active"], 0);
}

#[test]
fn bad_selected_claims_are_witnessed() {
    for (id, reason) in [(0, "read_coordinate"), (2, "wrong_row"), (3, "inactive")] {
        let mut x = sample();
        x["certificate"] = json!({"choices":[[id,null,null],[null,null]]});
        let out = replay(x);
        assert_eq!(out["verdict"], "false");
        assert_eq!(out["counterexample"], json!({"reason":reason,"claim":id,"row":0,"column":0}));
    }
    let x = json!({"table":["1"],"automaton":{"initial":0,"next":[[1,0],[0,1]],"labels":[u64::MAX,u64::MAX]},
                 "claims":[{"row":0,"value":u64::MAX,"reads":[]}],"certificate":{"choices":[[0]]}});
    assert_eq!(replay(x)["counterexample"]["reason"], "insensitive");
}

#[test]
fn every_small_binary_machine_against_direct_flips() {
    for n in 1..=5 {
        for word in 0..(1usize << n) {
            let bits = format!("{word:0n$b}");
            for init in 0..2 {
                for code in 0..16usize {
                    let next = [[code & 1, (code >> 1) & 1], [(code >> 2) & 1, (code >> 3) & 1]];
                    let read = |x: usize| (0..n).rev().fold(init, |s, j| next[s][(x >> j) & 1]);
                    let value = read(word);
                    let out = replay(json!({"table":[bits],"automaton":{"initial":init,"next":next,"labels":[0,1]},
                        "claims":[{"row":0,"value":value,"reads":[]}]}));
                    assert_eq!(out["verdict"], "proved");
                    let mut count = 0;
                    for j in 0..n {
                        let flip = read(word ^ (1 << (n - j - 1))) != value;
                        assert_eq!(out["certificate"]["choices"][0][j].is_number(), flip);
                        count += usize::from(flip);
                    }
                    assert_eq!(out["rows"][0]["sensitive"], count);
                }
            }
        }
    }
}

// Each output guesses the parity of all other rows. The guesses are
// simultaneously correct on exactly half the tables, with total 1.
#[test]
fn common_constraint_attains_the_bound() {
    let lengths = [1, 2, 3];
    let mut claims = Vec::new();
    for (i, &n) in lengths.iter().enumerate() {
        for mask in 0..(1usize << (6 - n)) {
            let mut reads = Vec::new();
            for (j, &m) in lengths.iter().enumerate() {
                if j != i {
                    for k in 0..m {
                        reads.push([j, k, (mask >> reads.len()) & 1]);
                    }
                }
            }
            claims.push(json!({"row":i,"value":mask.count_ones()&1,"reads":reads}));
        }
    }
    let mut x = json!({"claims":claims});
    let mut success = 0;
    for a in 0..64usize {
        let bits = format!("{a:06b}");
        x["table"] = json!([&bits[..1], &bits[1..3], &bits[3..]]);
        let ans = replay(x.clone());
        if a.count_ones() % 2 == 0 {
            assert_eq!(ans["verdict"], "proved");
            assert_eq!(ans["exposure"], "1");
            assert_eq!(ans["active"], 3);
            success += 1;
        } else {
            assert_eq!(ans["verdict"], "false");
        }
    }
    assert_eq!(success, 32);
}

// Two rows of length three. A proof skips one position. Of the two
// possible completions exactly one must give zero for the shared sum.
#[test]
fn simultaneous_omissions_in_two_rows() {
    let mut claims = Vec::new();
    for a in 0..64usize {
        let sum = (0..6).filter(|&j| (a >> j) & 1usize == 1).fold(0usize, |x, j| x ^ (1 + j % 3));
        if sum != 0 {
            continue;
        }
        for skip in 0..6usize {
            let reads = (0..6).filter(|&j| j != skip).map(|j| [j / 3, j % 3, (a >> j) & 1]).collect::<Vec<_>>();
            let i = skip / 3;
            let value = 1 ^ (((a >> (3 * i)) & 7).count_ones() & 1);
            claims.push(json!({"row":i,"value":value,"reads":reads}));
        }
    }
    let mut x = json!({"claims":claims});
    let mut success = 0;
    for a in 0..64usize {
        let bits = format!("{a:06b}");
        x["table"] = json!([&bits[..3], &bits[3..]]);
        let out = replay(x.clone());
        if out["verdict"] == "proved" {
            assert_eq!(out["active"], 2);
            assert_eq!(out["exposure"], "1/3");
            for row in 0..2 {
                assert_eq!(out["rows"][row]["selected"], 1);
            }
            success += 1;
        }
    }
    assert_eq!(success, 48);
}

#[test]
fn malformed_families_are_rejected() {
    for x in [
        json!({"table":[],"claims":[]}),
        json!({"table":[""],"claims":[]}),
        json!({"table":["1?"],"claims":[]}),
        json!({"table":["1"],"claims":[],"extra":false}),
        json!({"table":["1"],"claims":null}),
        json!({"table":["1"],"claims":[],"automaton":null}),
        json!({"table":["1"],"claims":[],"automaton":{"initial":1,"next":[[0,0]],"labels":[0]}}),
        json!({"table":["1"],"claims":[],"automaton":{"initial":0,"next":[[0,1]],"labels":[0]}}),
        json!({"table":["1"],"claims":[{"row":1,"value":0,"reads":[]}]}),
        json!({"table":["1"],"claims":[{"row":0,"value":-1,"reads":[]}]}),
        json!({"table":["1"],"claims":[{"row":0,"value":1,"reads":[[0,1,1]]}]}),
        json!({"table":["1"],"claims":[{"row":0,"value":1,"reads":[[0,0,2]]}]}),
        json!({"table":["1"],"claims":[{"row":0,"value":1,"reads":[[0,0,0],[0,0,1]]}]}),
        json!({"table":["1"],"claims":[],"certificate":{"choices":[[0]]}}),
        json!({"table":["10"],"claims":[],"certificate":{"choices":[[null]]}}),
        json!({"table":["10"],"claims":[],"certificate":null}),
    ] {
        assert!(run(&x).is_err(), "{x}");
    }
}
