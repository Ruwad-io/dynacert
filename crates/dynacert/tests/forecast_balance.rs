use dynacert::api;
use serde_json::{json, Value};

fn run(input: &Value) -> Result<Value, String> {
    api::call("forecast_balance", input)
}

fn replay(mut input: Value) -> Value {
    let result = run(&input).unwrap();
    assert_eq!(result["verdict"], "proved");
    input["certificate"] = result["certificate"].clone();
    assert_eq!(run(&input).unwrap(), result);
    result
}

#[test]
fn exact_total_and_wrong_word() {
    assert!(api::COMMANDS.contains(&"forecast_balance"));
    let mut case = json!({"tests":["0000"]});
    let r = replay(case.clone());
    assert_eq!(r["certificate"], json!({"word":"0101"}));
    assert_eq!(r["initial_total"], 6);
    assert_eq!(r["denominator_pow2"], 8);
    assert_eq!(r["final_numerator"], "738");
    assert_eq!(r["limit_numerator"], "1536");
    assert_eq!(r["perfect_limit"], 2);
    case["certificate"] = json!({"word":"0000"});
    let bad = run(&case).unwrap();
    assert_eq!(bad["verdict"], "false");
    assert_eq!(bad["final_numerator"], "6114");
    assert_eq!(bad["tests"][0], json!({"hits":4,"errors":0,"covered":4}));
    case["certificate"] = json!({"word":"1100"});
    assert_eq!(run(&case).unwrap()["verdict"], "proved");
}

#[test]
fn conflicts_and_abstention() {
    let mut case = json!({"tests":["0?","1?","?0"],"priority":[0,1,2]});
    let r = replay(case.clone());
    assert_eq!(r["certificate"]["word"], "11");
    assert_eq!(r["forced"], json!([{"step":0,"test":0},{"step":1,"test":2}]));
    assert_eq!(r["tests"][1]["hits"], 1);
    assert_eq!(r["first_forced_violation"], Value::Null);
    case["certificate"] = json!({"word":"01"});
    let bad = run(&case).unwrap();
    assert_eq!(bad["verdict"], "false");
    assert_eq!(bad["first_forced_violation"], 0);
    let silent = replay(json!({"tests":["???????"],"priority":[0]}));
    assert_eq!(silent["forced"], json!([]));
    assert_eq!(silent["limit_numerator"], silent["final_numerator"]);
    assert_eq!(silent["tests"][0]["covered"], 0);
}

#[test]
fn state_changes_on_an_unpredicted_bit() {
    let machine = json!({"outputs":["?1011","?01?0"],"next":[[0,1],[0,1]],"initial":0});
    let mut case = json!({"tests":[machine,"00000"]});
    replay(case.clone());
    case["certificate"] = json!({"word":"10010"});
    let r = run(&case).unwrap();
    assert_eq!(r["tests"][0], json!({"hits":4,"errors":0,"covered":4}));
    assert_eq!(r["tests"][1], json!({"hits":3,"errors":2,"covered":5}));
}

// Evaluate the complete product from scratch at a prefix. Use i128 here
// only for the small exhaustive examples.
fn total(rows: &[&[u8]], prefix: &[u8], levels: u32) -> i128 {
    let mut sum = 0;
    for row in rows {
        for r in 0..=levels {
            for sign in [-1, 1] {
                let mut weight = 1i128;
                for (&p, &b) in row.iter().zip(prefix) {
                    let a = if p == b'?' {
                        0
                    } else if p == b {
                        1
                    } else {
                        -1
                    };
                    weight *= (1i128 << levels) + sign * a * (1i128 << (levels - r));
                }
                sum += weight;
            }
        }
    }
    sum
}

fn row(mut number: usize, n: usize) -> String {
    (0..n)
        .map(|_| {
            let x = b"01?"[number % 3];
            number /= 3;
            char::from(x)
        })
        .collect()
}

#[test]
fn every_small_pair_chooses_the_smaller_total_at_each_step() {
    for n in 1..=4usize {
        for i in 0..3usize.pow(n as u32) {
            for j in 0..3usize.pow(n as u32) {
                let a = row(i, n);
                let b = row(j, n);
                let result = replay(json!({"tests":[a,b]}));
                let levels = result["stake_exponent_max"].as_u64().unwrap() as u32;
                let word = result["certificate"]["word"].as_str().unwrap().as_bytes();
                let tables = [a.as_bytes(), b.as_bytes()];
                for k in 1..=n {
                    let mut alt = word[..k].to_vec();
                    alt[k - 1] ^= 1;
                    let good = total(&tables, &word[..k], levels);
                    let other = total(&tables, &alt, levels);
                    assert!(good < other || good == other && word[k - 1] == b'0');
                }
                assert_eq!(result["final_numerator"], total(&tables, word, levels).to_string());
            }
        }
    }
}

// Expand all 4^2 interpretations of both labels, including two copies
// of silence. Run the literal forecast problem on all histories visited
// by the word, preserving the relative weight of the ordinary test.
fn expand_small(a: Vec<u64>, b: Vec<u64>, priority: bool) {
    let n = a.len();
    let next = [[0, 1], [1, 0]];
    let before = "?1?0?1";
    let test = &before[..n];
    let order = if priority { vec![0] } else { Vec::new() };
    let profile = json!({"outputs":[a,b],"next":next,"initial":1});
    let input = json!({"tests":[test],"profiles":[profile],"priority":order});
    let mut expanded = vec![json!(test); 16];
    for mask in 0..16usize {
        let convert =
            |v: &Vec<u64>| -> String { v.iter().map(|&x| char::from(b"01??"[(mask >> (x * 2)) & 3usize])).collect() };
        expanded.push(json!({"outputs":[convert(&a),convert(&b)],"next":next,"initial":1}));
    }
    let literal = json!({"tests":expanded,"priority":order});
    let compact = replay(input.clone());
    let full = replay(literal.clone());
    assert_eq!(compact["certificate"], full["certificate"]);
    assert_eq!(compact["forced"], full["forced"]);
    for name in ["limit_numerator", "final_numerator"] {
        let num = |v: &Value| v[name].as_str().unwrap().parse::<u128>().unwrap();
        assert_eq!(num(&compact) * 16, num(&full) << (2 * n));
    }
}

#[test]
fn adaptive_and_static_profiles_agree_with_every_interpretation() {
    for n in 1..=4 {
        for i in 0..(1 << n) {
            let labels = |j: u64| (0..n).map(|p| (j >> p) & 1).collect::<Vec<_>>();
            for j in 0..(1 << n) {
                for priority in [false, true] {
                    expand_small(labels(i), labels(j), priority);
                }
            }
        }
    }
}

#[test]
fn labels_abstention_and_independent_replay() {
    let distinct = replay(json!({"profiles":[[0,1,2,3,4,5,6,u64::MAX]]}));
    assert_eq!(distinct["final_numerator"], distinct["limit_numerator"]);
    assert_eq!(distinct["certificate"]["word"], "00000000");
    assert_eq!(distinct["profiles"][0], json!({"distinct":8,"pure_covered":8,"imbalance_l1":8,"perfect_limit":18}));
    let r = run(&json!({"profiles":[[3,3,3,3,3,3,3,3]],"certificate":{"word":"00000000"}})).unwrap();
    assert_eq!(r["verdict"], "false");
    assert_eq!(r["profiles"][0]["perfect_limit"], 4);
    let p = json!({"initial":0,"outputs":[[9,9,9,9,9,9],[8,8,8,8,8,8]],"next":[[0,1],[0,1]]});
    let r = run(&json!({"profiles":[p,[7,7,7,7,7,7]],"certificate":{"word":"110101"}})).unwrap();
    assert_eq!(r["profiles"][0], json!({"distinct":2,"pure_covered":3,"imbalance_l1":4,"perfect_limit":7}));
    assert_eq!(r["profiles"][1], json!({"distinct":1,"pure_covered":0,"imbalance_l1":2,"perfect_limit":5}));
}

#[test]
fn reject_bad_forecasts_and_malformed_certificates() {
    for input in [
        json!({"profiles":[]}),
        json!({"profiles":[[]]}),
        json!({"profiles":[[0]],"tests":["??"]}),
        json!({"profiles":[["0"]]}),
        json!({"profiles":[[1,-1]]}),
        json!({"profiles":[[1]],"priority":[0]}),
        json!({"profiles":[{"outputs":[[2],[3,4]],"next":[[0,1],[1,1]],"initial":0}]}),
        json!({"tests":[]}),
        json!({"tests":[""]}),
        json!({"tests":["1","??"]}),
        json!({"tests":["0x"]}),
        json!({"tests":[{"outputs":["1"],"initial":1,"next":[[0,0]]}]}),
        json!({"tests":[{"outputs":["1"],"initial":0,"next":[[0,1]]}]}),
        json!({"tests":[{"outputs":["1"],"initial":0,"next":[[0]]}]}),
        json!({"tests":["1"],"priority":[0,0]}),
        json!({"tests":["1"],"priority":[1]}),
        json!({"tests":["1"],"priority":null}),
        json!({"tests":["1"],"certificate":{"word":"?"}}),
        json!({"tests":["1"],"certificate":{"word":"00"}}),
        json!({"tests":["1"],"certificate":{"word":"0","extra":0}}),
        json!({"tests":["1"],"certificate":null}),
        json!({"tests":["1"],"unknown":0}),
    ] {
        assert!(run(&input).is_err(), "{input}");
    }
}
