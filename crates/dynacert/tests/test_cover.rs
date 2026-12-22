use dynacert::api::{call, COMMANDS};
use serde_json::{json, Value};

fn cover(x: &Value) -> Value {
    let v = call("test_cover", x).unwrap();
    let mut again = x.clone();
    again["certificate"] = v["certificate"].clone();
    assert_eq!(call("test_cover", &again).unwrap(), v);
    v
}

fn misses(s: &str, j: usize) -> bool {
    s.as_bytes()[j] == b'-'
}

#[test]
fn tight_on_binary_digit_sets() {
    assert!(COMMANDS.contains(&"test_cover"));
    // Nonzero u gives the row of odd inner products with u. Exactly
    // half the columns hit. Fewer than b columns fail to span.
    for b in 1..=8 {
        let n = 1u32 << b;
        let hits: Vec<String> =
            (1..n).map(|x| (0..n).map(|y| if (x & y).count_ones() % 2 == 1 { '+' } else { '-' }).collect()).collect();
        let r = cover(&json!({"hits": hits}));
        assert_eq!(r["min_hit"], "1/2");
        assert_eq!(r["bound"], b);
        assert_eq!(r["certificate"]["columns"].as_array().unwrap().len(), b);
        assert_eq!(r["remaining"][b - 1], 0);
    }
}

#[test]
fn weighted_and_uncovered() {
    // All weights are positive. Even a low-mass column may be chosen.
    let x = json!({"hits":["+-","-+"],"weights":["1000000000000000000000000000000", "7"]});
    let r = cover(&x);
    assert_eq!(r["verdict"], "proved");
    assert_eq!(r["min_hit"], "7/1000000000000000000000000000007");
    assert_eq!(r["remaining"], json!([1, 0]));
    let r = cover(&json!({"hits":["++","--","+-"]}));
    assert_eq!(r["certificate"], json!({"empty_row":1}));
    assert_eq!(r["verdict"], "false");
    assert_eq!(r["bound"], Value::Null);
    let r = cover(&json!({"events":[{"positions":[],"table":"-"}]}));
    assert_eq!(r["verdict"], "false");
    let r = cover(&json!({"events":[{"positions":[],"table":"+"}]}));
    assert_eq!(r["certificate"], json!({"words":[""]}));
    assert_eq!(r["min_hit"], "1");
}

#[test]
fn sparse_positions_and_replay_of_other_valid_cover() {
    let mut x = json!({"events":[
        {"positions":[10,100000000],"table":"-++-"},
        {"positions":[10,40],"table":"-+-+"},
        {"positions":[40,100000000],"table":"-++-"},
    ]});
    let r = cover(&x);
    assert_eq!(r["positions"], json!([10, 40, 100000000]));
    assert_eq!(r["min_hit"], "1/2");
    assert_eq!(r["bound"], 2);
    x["certificate"] = json!({"words":["001","010"]});
    let replay = cover(&x);
    assert_eq!(replay["remaining"], json!([1, 0]));
    x["certificate"] = json!({"words":["010"]});
    assert!(call("test_cover", &x).is_err());
    // Each event has a separate local table. No word satisfies all three
    // tests below, yet a cover exists.
    let r = cover(&json!({"events":[
        {"positions":[1,2],"table":"-++-"},
        {"positions":[1,3],"table":"-++-"},
        {"positions":[2,3],"table":"-++-"}
    ]}));
    assert_eq!(r["certificate"]["words"].as_array().unwrap().len(), 2);
}

#[test]
fn enumerate_all_triples_of_two_variable_events() {
    let tables: Vec<String> =
        (0..16).map(|k| (0..4).map(|i| if k & (1 << i) != 0 { '+' } else { '-' }).collect()).collect();
    for a in &tables {
        for b in &tables {
            for c in &tables {
                let x = json!({"events":[
                    {"positions":[0,1],"table":a},
                    {"positions":[1,2],"table":b},
                    {"positions":[0,2],"table":c},
                ]});
                let triples = [(a, 0, 1), (b, 1, 2), (c, 0, 2)];
                let dense: Vec<String> = triples
                    .iter()
                    .map(|(row, j, k)| {
                        (0..8)
                            .map(|x: usize| {
                                let i = (((x >> (2 - j)) & 1) << 1) + ((x >> (2 - k)) & 1);
                                row.as_bytes()[i] as char
                            })
                            .collect()
                    })
                    .collect();
                let r = cover(&x);
                let explicit = cover(&json!({"hits":dense}));
                assert_eq!(r["min_hit"], explicit["min_hit"]);
                assert_eq!(r["bound"], explicit["bound"]);
                let empty = dense.iter().position(|row| !row.contains('+'));
                if let Some(i) = empty {
                    assert_eq!(r["verdict"], "false");
                    assert_eq!(r["certificate"], json!({"empty_row":i}));
                } else {
                    assert_eq!(r["verdict"], "proved");
                    let mut live: Vec<_> = dense.iter().collect();
                    let words = r["certificate"]["words"].as_array().unwrap();
                    for (step, word) in words.iter().enumerate() {
                        let j = usize::from_str_radix(word.as_str().unwrap(), 2).unwrap();
                        let all_hits: usize = live.iter().map(|s| s.matches('+').count()).sum();
                        let old = live.len();
                        live.retain(|row| misses(row, j));
                        // Check conditional expectation using all 8 explicit columns.
                        assert!((old - live.len()) * 8 >= all_hits);
                        assert_eq!(r["remaining"][step], live.len());
                    }
                    assert!(live.is_empty());
                }
            }
        }
    }
}

#[test]
fn irregular_arity_and_large_cube() {
    let mut events = vec![json!({"positions":[0,1,2],"table":"-------+"})];
    for i in 0..2048 {
        events.push(json!({"positions":[i,i+1],"table":"+--+"}));
    }
    let r = cover(&json!({"events":events}));
    assert_eq!(r["min_hit"], "1/8");
    assert_eq!(r["positions"].as_array().unwrap().len(), 2049);
    assert_eq!(r["verdict"], "proved");
}

#[test]
fn reject_tampering() {
    let mut bad = vec![
        json!({}),
        json!({"hits":[]}),
        json!({"events":[]}),
        json!({"hits":["++","-"]}),
        json!({"hits":["!"]}),
        json!({"events":[{"positions":[3,3],"table":"++++"}]}),
        json!({"events":[{"positions":[3,1],"table":"++++"}]}),
        json!({"events":[{"positions":[3],"table":"+++"}]}),
        json!({"events":[{"positions":[],"table":""}]}),
        json!({"events":[{"positions":[],"table":"?"}]}),
        json!({"events":[{"positions":[],"table":"+","fake":1}]}),
        json!({"events":[{"positions":[],"table":"+"}],"hits":["+"]}),
        json!({"hits":["+-"],"weights":[0,1]}),
        json!({"hits":["+-"],"weights":[1]}),
        json!({"events":[{"positions":[],"table":"+"}],"weights":[1]}),
    ];
    for proof in [
        json!({"empty_row":0}),
        json!({"columns":[1]}),
        json!({"columns":[]}),
        json!({"columns":[2]}),
        json!({"columns":[0,0]}),
        json!({"words":["0"]}),
        json!({"columns":[0],"unknown":true}),
        Value::Null,
    ] {
        bad.push(json!({"hits":["+-"],"certificate":proof}));
    }
    for proof in [
        json!({"words":[""]}),
        json!({"words":["0x"]}),
        json!({"words":["00"]}),
        json!({"words":["111"]}),
        json!({"columns":[1]}),
        json!({"empty_row":8}),
    ] {
        bad.push(json!({"events":[{"positions":[1,2],"table":"---+"}],"certificate":proof}));
    }
    for v in bad {
        assert!(call("test_cover", &v).is_err(), "accepted {v}");
    }
}
