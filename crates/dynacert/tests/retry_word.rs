use dynacert::api;
use rug::{Integer, Rational};
use serde_json::{json, Value};

fn run(x: &Value) -> Result<Value, String> {
    api::call("retry_word", x)
}

fn replay(mut x: Value) -> Value {
    let ans = run(&x).unwrap();
    assert!(ans.get("certificate").is_some());
    x["certificate"] = ans["certificate"].clone();
    assert_eq!(ans, run(&x).unwrap());
    ans
}

fn fair() -> Value {
    json!({"states":[[[0,0,"1/2"],[1,0,"1/2"]]]})
}

#[test]
fn finite_and_infinite_retry_bounds() {
    let ans = replay(json!({"pattern":"?".repeat(257),"controllers":[fair()]}));
    let n: Integer = Integer::from(1) << 257;
    assert_eq!(ans["verdict"], "proved");
    assert_eq!(ans["word_count"], n.to_string());
    assert_eq!(ans["expected_attempts_at_least"], n.to_string());
    assert_eq!(ans["max_probability"], format!("1/{n}"));
    let c = json!({"states":[[[0,0,1]],[[1,1,1]]]});
    let ans = replay(json!({"pattern":"??","controllers":[c]}));
    assert_eq!(ans["certificate"]["word"], "01");
    assert!(ans["expected_attempts_at_least"].is_null());
    assert_eq!(ans["max_probability"], "0");
}

// Each initial state produces a uniform word from its own block.
fn blocks(size: usize, parts: usize) -> Value {
    let mut states = Vec::new();
    let mut starts = Vec::new();
    for j in 0..parts {
        let members: Vec<usize> = (j..size).step_by(parts).collect();
        let root = states.len();
        starts.push(root);
        states.push(json!([]));
        let p = format!("1/{}", members.len());
        let mut row = Vec::new();
        for word in members {
            let a = states.len();
            row.push(json!([word >> 3, a, p]));
            states.push(json!([[(word >> 2) & 1, a + 1, 1]]));
            states.push(json!([[(word >> 1) & 1, a + 2, 1]]));
            states.push(json!([[word & 1, root, 1]]));
        }
        states[root] = json!(row);
    }
    json!({"states":states,"starts":starts})
}

#[test]
fn sharp_for_every_balanced_partition_of_four_bit_words() {
    let next: Vec<_> = (0..16).map(|i| json!([2 * i % 16, (2 * i + 1) % 16])).collect();
    for size in 1usize..=16 {
        let labels: Vec<_> = (0..16).map(|i| usize::from(i < size)).collect();
        let aut = json!({"initial":0,"next":next,"labels":labels});
        for parts in 1..=size {
            let ans = replay(json!({"pattern":"????","automaton":aut,"controllers":[blocks(size,parts)]}));
            let upper = Rational::from((1, size.div_ceil(parts)));
            assert_eq!(ans["word_count"], size.to_string());
            assert_eq!(ans["max_probability"], upper.to_string());
            assert_eq!(ans["controllers"][0]["limit"], upper.to_string());
        }
    }
}

#[test]
fn conditional_count_masks_and_nonunique_paths() {
    // At state zero both successor states can emit the same bit.
    let c = json!({"states":[[[0,0,"1/4"],[0,1,"1/4"],[1,0,"1/2"]],
                           [[1,0,"1/4"],[1,1,"3/4"]]],"limit":"1/2"});
    let a = json!({"initial":0,"next":[[0,1],[1,0]],"labels":[0,1]});
    let ans = replay(json!({"pattern":"01?","controllers":[c,fair()],"automaton":a}));
    assert_eq!(ans["word_count"], "1");
    assert_eq!(ans["certificate"]["word"], "010");
    assert_eq!(ans["controllers"][0]["probabilities"], json!(["3/32", "0"]));
    assert_eq!(ans["max_probability"], "1/8");
    assert_eq!(ans["expected_attempts_at_least"], "8");
    let none = replay(json!({"pattern":"011","controllers":[fair()],"automaton":a}));
    assert_eq!(none["verdict"], "false");
}

#[test]
fn insufficient_count_does_not_disprove_a_word() {
    let mut data = json!({"pattern":"?","controllers":[{"states":[[[0,0,1]]],"limit":"1/3"}]});
    let unknown = run(&data).unwrap();
    assert_eq!(unknown["verdict"], "not_concluded");
    assert_eq!(unknown["forbidden_upper_bound"], "2");
    data["certificate"] = json!({"word":"1"});
    assert_eq!(replay(data)["verdict"], "proved");
}

// Brute-force all private coin strings to check the exact probability
// returned by replay for every deterministic two-state update on each coin.
#[test]
fn all_two_state_fair_transducers() {
    for machine in 0..256usize {
        let action = |s: usize, c: usize| (machine >> (2 * (2 * s + c))) & 3;
        let states: Vec<_> = (0..2)
            .map(|s| {
                (0..2)
                    .map(|c| {
                        let x = action(s, c);
                        json!([x >> 1, x & 1, "1/2"])
                    })
                    .collect::<Vec<_>>()
            })
            .collect();
        let mut data = json!({"pattern":"?????","controllers":[{"states":states}]});
        let ans = replay(data.clone());
        assert_eq!(ans["controllers"][0]["limit"], "1/16");
        data["controllers"][0]["limit"] = json!(1);
        let mut brute = [[0; 32]; 2];
        for (start, row) in brute.iter_mut().enumerate() {
            for tape in 0..32usize {
                let mut s = start;
                let mut word = 0;
                for j in 0..5 {
                    let x = action(s, (tape >> j) & 1);
                    s = x & 1;
                    word = word * 2 + (x >> 1);
                }
                row[word] += 1;
            }
        }
        for word in 0..32 {
            data["certificate"] = json!({"word":format!("{word:05b}")});
            let answer = run(&data).unwrap();
            for (i, row) in brute.iter().enumerate() {
                assert_eq!(answer["controllers"][0]["probabilities"][i], Rational::from((row[word], 32)).to_string());
            }
        }
    }
}

#[test]
fn malformed_inputs_and_replay_refusals() {
    let mut v = json!({"pattern":"?","controllers":[fair()]});
    for c in [
        json!({"states":[]}),
        json!({"states":[[]]}),
        json!({"states":[[[0,0,"1/3"]]]}),
        json!({"states":[[[0,0,-1],[1,0,2]]]}),
        json!({"states":[[[2,0,1]]]}),
        json!({"states":[[[0,2,1]]]}),
        json!({"states":[[[1,0,1]]],"starts":[0,0]}),
        json!({"states":[[[1,0,1]]],"limit":0}),
        json!({"states":[[[1,0,1]]],"limit":2}),
    ] {
        v["controllers"][0] = c;
        assert!(run(&v).is_err());
    }
    let mut fixed = json!({"pattern":"0?","controllers":[{"states":[[[0,0,1]]]}]});
    for cert in [
        json!({"word":"0"}),
        json!({"word":"10"}),
        json!({"word":"00"}),
        json!({"word":null}),
        json!({"word":"01","fake":1}),
        json!(null),
    ] {
        fixed["certificate"] = cert;
        assert!(run(&fixed).is_err());
    }
    for v in [
        json!({"pattern":"?x","controllers":[fair()]}),
        json!({"pattern":"?","controllers":[]}),
        json!({"pattern":"?","controllers":[fair()],"automaton":{"initial":0,"next":[[0,0]],"labels":[2]}}),
        json!({"pattern":"?","controllers":[fair()],"automaton":{"initial":0,"next":[[0,0]],"labels":[0]},
               "certificate":{"word":"1"}}),
    ] {
        assert!(run(&v).is_err());
    }
}
