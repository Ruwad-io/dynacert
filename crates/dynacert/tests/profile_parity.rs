use dynacert::api;
use serde_json::{json, Value};

fn run(d: &Value) -> Result<Value, String> {
    api::call("profile_parity", d)
}

fn sample() -> Value {
    json!({"index_bits":3,"answer_bits":1,"tests":["10101010"]})
}

#[test]
fn search_and_direct_replay_with_a_counterexample() {
    assert!(api::COMMANDS.contains(&"profile_parity"));
    let mut d = sample();
    let answer = run(&d).unwrap();
    assert_eq!(answer["verdict"], "proved");
    assert_eq!(answer["certificate"]["index"], 2);
    assert_eq!(answer["squared_sum_numerator"], "0");
    d["certificate"] = answer["certificate"].clone();
    assert_eq!(run(&d).unwrap(), answer);
    d["certificate"] = json!({"index":0});
    let out = run(&d).unwrap();
    assert_eq!(out["verdict"], "false");
    assert_eq!(out["left"], "256");
    assert_eq!(out["right"], "64");
    assert_eq!(out["differences"][0], json!({"total":4,"hits":4,"numerator":"4"}));
    d["certificate"]["index"] = json!(1);
    assert_eq!(run(&d).unwrap()["differences"][0]["numerator"], "-4");
}

#[test]
fn tight_bound_for_every_index() {
    // Predict the low answer bit with the parity of products of
    // consecutive seed pairs. The first a bits of the tail are supplied.
    for (d, k, a) in [(3, 1, 0), (6, 2, 2), (7, 3, 0), (8, 3, 1), (10, 4, 2)] {
        let mut tests = Vec::new();
        for advice in 0..1usize << a {
            let mut s = String::new();
            for u in 0..1usize << (d - 1) {
                let mut predicted = (advice & u).count_ones() as usize % 2;
                for j in (a..d - k).step_by(2) {
                    predicted ^= (u >> j) & (u >> (j + 1)) & 1;
                }
                for y in 0..1usize << k {
                    s.push(if (y & 1) == predicted { '1' } else { '0' });
                }
            }
            tests.push(s);
        }
        let mut data = json!({"index_bits":d,"answer_bits":k,"tests":tests});
        let out = run(&data).unwrap();
        assert_eq!(out["certificate"]["index"], 0);
        for i in [0, 1, (1 << d) / 3, (1 << d) - 1] {
            data["certificate"] = json!({"index":i});
            let check = run(&data).unwrap();
            assert_eq!(check["verdict"], "proved");
            assert_eq!(check["left"], check["right"]);
            let mut nonzero = Vec::new();
            for (j, delta) in check["differences"].as_array().unwrap().iter().enumerate() {
                if delta["numerator"] != "0" {
                    nonzero.push(j);
                }
            }
            assert_eq!(nonzero, [(i >> k) & ((1 << a) - 1)]);
        }
    }
}

#[test]
fn minimum_over_joint_tests() {
    let tables: Vec<String> = (1usize..=7)
        .map(|j| (0usize..256).map(|i| if (i * j + i / 3 + 7 * j) % 17 < 8 { '1' } else { '0' }).collect())
        .collect();
    let mut d = json!({"index_bits":6,"answer_bits":3,"tests":tables});
    let out = run(&d).unwrap();
    assert_eq!(out["verdict"], "proved");
    let mut scores = Vec::new();
    for i in 0..64 {
        d["certificate"] = json!({"index":i});
        let check = run(&d).unwrap();
        scores.push((check["squared_sum_numerator"].as_str().unwrap().parse::<i128>().unwrap(), i));
    }
    assert_eq!(out["certificate"]["index"], scores.into_iter().min().unwrap().1);
}

#[test]
fn refuse_malformed_tests_and_claims() {
    for (name, value) in [
        ("index_bits", json!(0)),
        ("index_bits", json!(62)),
        ("index_bits", json!(128)),
        ("answer_bits", json!(0)),
        ("answer_bits", json!(4)),
        ("answer_bits", json!(-1)),
        ("tests", json!([])),
        ("tests", json!(["10"])),
        ("tests", json!(["0101a101"])),
        ("tests", json!([10101010])),
        ("certificate", json!({"index":8})),
        ("certificate", json!({"index":0,"wrong":1})),
        ("certificate", Value::Null),
        ("extra", json!(true)),
    ] {
        let mut d = sample();
        d[name] = value;
        assert!(run(&d).is_err(), "{d}");
    }
}
