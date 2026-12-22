use dynacert::api::call;
use serde_json::{json, Value};

fn checked(v: &Value) -> Value {
    let report = call("profile_cuts", v).unwrap();
    let mut again = v.clone();
    again["certificate"] = report["certificate"].clone();
    assert_eq!(report, call("profile_cuts", &again).unwrap());
    report
}

fn example(n: usize) -> Value {
    let row = |j| (0..n).map(|i| u8::from(i >= j)).collect::<Vec<_>>();
    json!({"profiles":[{"labels":row(3),"errors":1},{"labels":row(6),"errors":1}],"min_pairs":1})
}

#[test]
fn shared_endpoints_are_sharp() {
    let failed = checked(&example(9));
    assert_eq!(failed["verdict"], "false");
    assert_eq!(failed["cuts"], json!([]));
    assert_eq!(failed["lower_bound"], 0);
    assert_eq!(failed["guaranteed"], json!(vec![0; 8]));
    let pass = checked(&example(10));
    assert_eq!(pass["cuts"], json!([8]));
    assert_eq!(pass["guaranteed"], json!([0, 0, 0, 0, 0, 0, 0, 1, 0]));
    assert_eq!(pass["lower_bound"], 1);
    assert_eq!(pass["verdict"], "proved");
    assert_eq!(pass["certificate"]["partners"][0], json!([2, 1, 0, 9, 8, 7, 6, 5, 4, 3]));
    // Exact equality at any number of rows and radii on the common grid.
    for count in 1..=5 {
        for errors in 0..=3 {
            for target in 1..=4 {
                let step = 2 * (errors + target) - 1;
                for extra in 0..=2 {
                    let len = (count + 1) * step + extra;
                    let profiles: Vec<_> = (1..=count)
                        .map(|i| {
                            let labels: Vec<_> = (0..len).map(|x| u8::from(x >= i * step)).collect();
                            json!({"labels":labels,"errors":errors})
                        })
                        .collect();
                    let out = checked(&json!({"profiles":profiles,"min_pairs":target}));
                    assert_eq!(out["lower_bound"], extra);
                    assert_eq!(out["cuts"].as_array().unwrap().len(), extra);
                }
            }
        }
    }
}

#[test]
fn bounds_and_degenerate_cases() {
    let mut v = json!({"profiles":[{"labels":[5],"errors":0}],"min_pairs":1});
    let out = checked(&v);
    assert_eq!(out["verdict"], "false");
    assert_eq!(out["guaranteed"], json!([]));
    assert_eq!(out["certificate"]["partners"], json!([[0]]));
    v["profiles"][0]["labels"] = json!([0, u64::MAX, 0, u64::MAX, 0, u64::MAX]);
    let r = checked(&v);
    assert_eq!(r["guaranteed"], json!([1, 2, 2, 2, 1]));
    v["min_pairs"] = json!(2);
    assert_eq!(checked(&v)["cuts"], json!([2, 3, 4]));
    v["profiles"][0]["errors"] = json!("184467440737095516160000");
    assert_eq!(checked(&v)["verdict"], "false");
    v["profiles"][0]["errors"] = json!(0);
    v["min_pairs"] = json!(u64::MAX);
    assert_eq!(checked(&v)["cuts"], json!([]));
    let mixed = json!({"min_pairs":2,"profiles":[
        {"labels":[8,8,8,8,8,8,8,8],"errors":1},
        {"labels":[0,1,0,1,0,1,0,1],"errors":0}
    ]});
    let report = checked(&mixed);
    assert_eq!(report["guaranteed"], json!([0, 1, 2, 3, 2, 1, 0]));
    assert_eq!(report["cuts"], json!([3, 4, 5]));
}

#[test]
fn invalid_inputs_and_forged_involutions() {
    let mut d = example(10);
    let p = checked(&d)["certificate"].clone();
    for row in [
        json!([0, 1, 2, 9, 8, 7, 6, 5, 4, 3]), // involution but not order reversing
        json!([1, 1, 0, 9, 8, 7, 6, 5, 4, 3]),
        json!([9, 1, 2, 3, 4, 5, 6, 7, 8, 0]), // cross-label
        json!([2, 1, 0, 9, 8, 7, 6, 5, 4, 10]),
        json!([0]),
        json!([2, 1, 0, 9, 8, 7, 6, 5, 4, -1]),
    ] {
        d["certificate"] = p.clone();
        d["certificate"]["partners"][0] = row;
        assert!(call("profile_cuts", &d).is_err());
    }
    for (key, bad) in [
        ("certificate", Value::Null),
        ("certificate", json!({"partners":[]})),
        ("min_pairs", json!(0)),
        ("min_pairs", json!(-1)),
        ("unexpected", json!(1)),
        ("profiles", json!([])),
        ("profiles", json!([{"labels":[],"errors":0}])),
        ("profiles", json!([{"labels":[0,1],"errors":-1}])),
        ("profiles", json!([{"labels":[0,1],"errors":0},{"labels":[1],"errors":1}])),
        ("profiles", json!([{"labels":[null],"errors":0}])),
        ("profiles", json!([{"labels":[0,1]}])),
    ] {
        let mut d = example(10);
        d[key] = bad;
        assert!(call("profile_cuts", &d).is_err());
    }
}

// Independent minimisation. Enumerate all binary maps on the alphabet and
// every resulting binary word at the allowed Hamming distance.
#[test]
fn exhaustive_three_labels() {
    for n in 1..=6usize {
        for number in 0..3usize.pow(n as u32) {
            let labels: Vec<usize> = (0..n).map(|i| number / 3usize.pow(i as u32) % 3).collect();
            let errors = number % 3;
            let mut possible = vec![n; n - 1];
            for table in 0..8usize {
                let word = labels.iter().enumerate().fold(0usize, |x, (i, c)| x | (((table >> c) & 1) << i));
                for w in 0..1usize << n {
                    if (word ^ w).count_ones() as usize > errors {
                        continue;
                    }
                    for (i, cost) in possible.iter_mut().enumerate() {
                        let target = (1usize << (i + 1)) - 1;
                        *cost = (*cost).min((target ^ w).count_ones() as usize);
                    }
                }
            }
            let v = json!({"profiles":[{"labels":labels,"errors":errors}],"min_pairs":1});
            assert_eq!(checked(&v)["guaranteed"], json!(possible), "{v}");
        }
    }
}
