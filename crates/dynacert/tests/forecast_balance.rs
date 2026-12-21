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

#[test]
fn reject_bad_forecasts_and_malformed_certificates() {
    for input in [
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
