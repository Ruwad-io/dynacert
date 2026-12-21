use dynacert::api;
use serde_json::{json, Value};

fn run(d: &Value) -> Result<Value, String> {
    api::call("active_price", d)
}
fn feedback() -> Value {
    let a: Vec<_> = (0..4)
        .map(|m| {
            let mut row = vec![[4, 4]; 8];
            row[2 * m] = [1, 4];
            row[2 * m + 1] = [4, 1];
            row
        })
        .collect();
    let mut bands = vec![vec![["-1/4", "1/4"]; 4]; 3];
    for (j, m) in [(0, 2), (0, 3), (1, 1), (2, 3)] {
        bands[j][m] = ["3/4", "5/4"];
    }
    json!({"task":"search","length":4,"rounds":2,"factors":a,"experiments":bands})
}
#[test]
fn feedback_and_adverse_replies() {
    let mut d = feedback();
    let r = run(&d).unwrap();
    assert_eq!(r["optimal_cost"], "130");
    assert_eq!(r["first_experiment"], 0);
    assert_eq!(r["without_calibration"], "4096");
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    assert_eq!(run(&d).unwrap(), r);
    let mut bad = d.clone();
    bad["certificate"]["layers"][1][14][1] = json!(1);
    assert!(run(&bad).is_err());
    bad = d.clone();
    bad["certificate"]["layers"][1][14][2][0] = json!(7);
    assert!(run(&bad).is_err());
    bad = d.clone();
    bad["certificate"]["stop"][0] = json!("0");
    assert!(run(&bad).is_err());
    d["certificate"]["layers"][1][14][0] = json!("129");
    assert!(run(&d).is_err());
}
#[test]
fn common_endpoint_and_single_test() {
    let mut d = feedback();
    d["rounds"] = json!(1);
    assert_eq!(run(&d).unwrap()["optimal_cost"], "4096");
    d["rounds"] = json!(2);
    for a in d["experiments"].as_array_mut().unwrap() {
        for i in a.as_array_mut().unwrap() {
            *i = if i[0] == "3/4" { json!(["1/2", "3/2"]) } else { json!(["-1/2", "1/2"]) };
        }
    }
    let r = run(&d).unwrap();
    assert_eq!(r["optimal_cost"], "4096");
    assert_eq!(r["first_experiment"], Value::Null);
}
#[test]
fn type_counts_match_exhaustive_words() {
    for n in 1..=10 {
        let d = json!({"task":"search","length":n,"rounds":0,"experiments":[],
            "factors":[[[1,4],[3,2]],[[2,1],[1,3]]]});
        let mut total = 0u64;
        for w in 0..(1 << n) {
            let mut best = u64::MAX;
            for j in 0..2 {
                let mut worst = 0;
                for m in 0..2 {
                    let cost =
                        (0..n).map(|i| d["factors"][m][j][((w >> i) & 1) as usize].as_u64().unwrap()).product::<u64>();
                    worst = worst.max(cost);
                }
                best = best.min(worst);
            }
            total += best;
        }
        assert_eq!(run(&d).unwrap()["optimal_cost"], total.to_string());
    }
}
#[test]
fn malformed_or_outside_limits() {
    let d = feedback();
    for (field, v) in [
        ("length", json!(0)),
        ("rounds", json!(99)),
        ("factors", json!([])),
        ("factors", json!([[[1, 0]]])),
        ("experiments", json!([[[2, 1], [0, 1], [0, 1], [0, 1]]])),
    ] {
        let mut bad = d.clone();
        bad[field] = v;
        assert!(run(&bad).is_err());
    }
    let mut bad = d;
    bad["experiments"][0][0] = json!([0, 0.25]);
    assert!(run(&bad).is_err());
}
