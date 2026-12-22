use dynacert::api::{call, COMMANDS};
use serde_json::{json, Value};

fn checked(value: &Value) -> Value {
    let report = call("profile_vote", value).unwrap();
    let mut again = value.clone();
    again["certificate"] = report["certificate"].clone();
    assert_eq!(report, call("profile_vote", &again).unwrap());
    report
}

fn triangle(k: usize) -> Value {
    json!({"hits":["++-","+-+","-++"],"sample_size":1,"inverse_margin":k})
}

#[test]
fn three_rows_win_but_a_sample_alone_is_inconclusive() {
    assert!(COMMANDS.contains(&"profile_vote"));
    let p = triangle(10);
    assert_eq!(checked(&p), json!({"verdict":"proved","max_votes":400,"errors":[],"certificate":{"vote":[0,1,2]}}));
    let mut p = triangle(4);
    let sample = checked(&p);
    assert_eq!(
        sample,
        json!({"verdict":"not concluded","max_votes":64,
        "row_hits":[1,1,0],"sample_max_hits":1,"all_max_hits":2,"uncovered":0,
        "certificate":{"sample":[0]}})
    );
    // The sample does not rule out a successful vote, even at the same k.
    p["certificate"] = json!({"vote":[2,1,0,1,2]});
    assert_eq!(checked(&p)["verdict"], "proved");
    p["certificate"] = json!({"vote":[0,2]});
    assert!(call("profile_vote", &p).is_err());
    let partial = checked(&json!({"hits":["++-"],"sample_size":2,"inverse_margin":10}));
    assert_eq!(partial["errors"], json!([2]));
}

#[test]
fn descent_obstruction_and_unbounded_integers() {
    let mut p = json!({"hits":["++--","+-+-","+--+"],"sample_size":1,"inverse_margin":10});
    let r = checked(&p);
    assert_eq!(r["verdict"], "false");
    assert_eq!(r["certificate"], json!({"sample":[1]}));
    assert_eq!(r["row_hits"], json!([1, 0, 0]));
    assert_eq!(r["uncovered"], 0);
    p["certificate"] = json!({"sample":[0]});
    assert!(call("profile_vote", &p).is_err());
    let miss = checked(&json!({"hits":["+++-","-++-"],"sample_size":1,"inverse_margin":10}));
    assert_eq!(miss["verdict"], "false");
    assert_eq!(miss["uncovered"], 1);
    let r = checked(&json!({"hits":["-".repeat(513),"-".repeat(513)],"sample_size":512,"inverse_margin":1000}));
    assert_eq!(r["verdict"], "false");
    assert_eq!(r["sample_max_hits"], 0);
    assert_eq!(r["certificate"]["sample"].as_array().unwrap().len(), 512);
}

#[test]
fn rejects_bad_shapes_indices_bounds_and_claims() {
    for p in [
        json!({"hits":[],"sample_size":1,"inverse_margin":10}),
        json!({"hits":[""],"sample_size":1,"inverse_margin":10}),
        json!({"hits":["+","++"],"sample_size":1,"inverse_margin":10}),
        json!({"hits":["+"],"sample_size":0,"inverse_margin":10}),
        json!({"hits":["+"],"sample_size":2,"inverse_margin":10}),
        json!({"hits":["?"],"sample_size":1,"inverse_margin":10}),
        json!({"hits":["+"],"sample_size":1,"inverse_margin":3}),
        json!({"hits":["+"],"sample_size":1,"inverse_margin":u64::MAX}),
        json!({"hits":["+"],"sample_size":1,"inverse_margin":10,"unused":0}),
    ] {
        assert!(call("profile_vote", &p).is_err());
    }
    let mut p = triangle(10);
    for cert in [
        json!({"vote":[]}),
        json!({"vote":[3]}),
        json!({"vote":[0]}),
        json!({"vote":[0,1]}),
        json!({"vote":vec![0;401]}),
        json!({"vote":[0,1,2],"sample":[0]}),
        json!({"sample":[3]}),
        json!({"sample":[0,0]}),
        json!({"sample":[0]}),
        Value::Null,
    ] {
        p["certificate"] = cert;
        assert!(call("profile_vote", &p).is_err());
    }
    p["sample_size"] = json!(2);
    p["certificate"] = json!({"sample":[1,1]});
    assert!(call("profile_vote", &p).is_err());
}

#[test]
fn every_small_hit_matrix() {
    // Direct u128 powers here are independent of the incremental GMP update.
    for n in 1..=4usize {
        for h in 1..=3usize {
            for mask in 0..1usize << (n * h) {
                let hits = (0..h)
                    .map(|i| (0..n).map(|j| if mask >> (i * n + j) & 1 == 1 { '+' } else { '-' }).collect::<String>())
                    .collect::<Vec<_>>();
                let yes = |i: usize, j: usize| hits[i].as_bytes()[j] == b'+';
                for size in 1..=n {
                    for k in [4usize, 10, 37] {
                        let p = json!({"hits":hits,"sample_size":size,"inverse_margin":k});
                        let r = checked(&p);
                        let cert = &r["certificate"];
                        if let Some(rows) = cert["vote"].as_array() {
                            assert_eq!(r["verdict"], "proved");
                            let errors = (0..n)
                                .filter(|&j| {
                                    2 * rows.iter().filter(|v| yes(v.as_u64().unwrap() as usize, j)).count()
                                        <= rows.len()
                                })
                                .collect::<Vec<_>>();
                            assert!(errors.len() < size);
                            assert_eq!(r["errors"], json!(errors));
                        } else {
                            let s = cert["sample"]
                                .as_array()
                                .unwrap()
                                .iter()
                                .map(|j| j.as_u64().unwrap() as usize)
                                .collect::<Vec<_>>();
                            assert_eq!(s.len(), size);
                            let counts = (0..h).map(|i| s.iter().filter(|&&j| yes(i, j)).count()).collect::<Vec<_>>();
                            assert_eq!(r["row_hits"], json!(counts));
                            let weights = counts
                                .iter()
                                .map(|&m| ((k + 1) as u128).pow(m as u32) * (k as u128).pow((size - m) as u32))
                                .collect::<Vec<_>>();
                            for &x in &s {
                                let ok = (0..h).filter(|&i| yes(i, x)).map(|i| weights[i]).sum::<u128>();
                                assert!(2 * k as u128 * ok < (k + 3) as u128 * weights.iter().sum::<u128>());
                            }
                            let impossible = (0..n).filter(|&j| (0..h).all(|i| !yes(i, j))).count() >= size
                                || (0..h).all(|i| 2 * (0..n).filter(|&j| yes(i, j)).count() <= n - size + 1);
                            assert_eq!(r["verdict"], if impossible { "false" } else { "not concluded" });
                        }
                    }
                }
            }
        }
    }
}
