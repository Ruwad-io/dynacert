use dynacert::api::{call, COMMANDS};
use serde_json::{json, Value};

fn run(v: Value) -> Value {
    let a = call("majority_trace", &v).unwrap();
    let mut again = v;
    again["certificate"] = a["certificate"].clone();
    assert_eq!(a, call("majority_trace", &again).unwrap());
    a
}

fn bad(v: Value) {
    assert!(call("majority_trace", &v).is_err(), "{v}");
}

fn signs(n: usize, k: u8) -> String {
    (0..n).map(|i| if k & (1 << i) != 0 { '+' } else { '-' }).collect()
}

// Direct enumeration is only a test oracle for the tiny cube.
fn close(input: &[u8]) -> Vec<u8> {
    let mut out = input.to_vec();
    loop {
        let n = out.len();
        for a in 0..n {
            for b in a + 1..n {
                for c in b + 1..n {
                    let [x, y, z] = [out[a], out[b], out[c]];
                    let v = (x & y) | (x & z) | (y & z);
                    if !out.contains(&v) {
                        out.push(v);
                    }
                }
            }
        }
        if n == out.len() {
            return out;
        }
    }
}

#[test]
fn compare_every_nonempty_relation_on_three_bits() {
    assert!(COMMANDS.contains(&"majority_trace"));
    for family in 1u16..256 {
        let rows: Vec<u8> = (0..8).filter(|x| family & (1 << x) != 0).collect();
        let closure = close(&rows);
        let strings: Vec<_> = rows.iter().map(|&x| signs(3, x)).collect();
        for y in 0u8..8 {
            let r = run(json!({"rows":strings, "target":signs(3,y)}));
            let d = rows.iter().map(|x| (x ^ y).count_ones()).min().unwrap();
            assert_eq!(r["distance"], d);
            assert_eq!(r["verdict"] == "proved", closure.contains(&y));
            if d > 0 && closure.contains(&y) {
                assert_eq!(r["robust_through"], d - 1);
                assert!(!strings.contains(&r["absent_majority"].as_str().unwrap().to_string()));
                for erased in 0u8..8 {
                    if erased.count_ones() < d {
                        let projected: Vec<_> = rows.iter().map(|x| x & !erased).collect();
                        assert!(close(&projected).len() > projected.len());
                    }
                }
            } else {
                assert!(r["absent_majority"].is_null() && r["robust_through"].is_null());
            }
        }
    }
}

#[test]
fn long_word_multiple_levels_and_erasure_bound() {
    // Every pair of positions can be negative, but a majority of just
    // three of these rows has at most three negative coordinates.
    for n in [5, 63, 64, 65, 129] {
        let mut rows = vec![];
        for i in 0..n {
            for j in i + 1..n {
                let w: String = (0..n).map(|k| if k == i || k == j { '-' } else { '+' }).collect();
                rows.push(w);
            }
        }
        let target = "-".repeat(n);
        let r = run(json!({"rows":rows,"target":target}));
        assert_eq!(r["verdict"], "proved");
        assert_eq!(r["distance"], n - 2);
        assert_eq!(r["robust_through"], n - 3);
        assert_ne!(r["absent_majority"], target);
        assert_eq!(r["certificate"]["cover"].as_array().unwrap().len(), rows.len());
        rows.pop();
        let a = run(json!({"rows":rows,"target":target}));
        assert_eq!(a["verdict"], "false");
        assert_eq!(a["certificate"]["missing_pair"], json!([n - 2, n - 1]));
    }
}

#[test]
fn diagonal_exact_and_alternative_proofs() {
    let r = run(json!({"rows":["-","-"],"target":"+"}));
    assert_eq!(r["certificate"]["missing_pair"], json!([0, 0]));
    let exact = run(json!({"rows":["+-","--","--"],"target":"--","certificate":{"nearest":2}}));
    assert_eq!(exact["distance"], 0);
    let r = run(json!({"rows":["+--","-+-","--+","-+-"],"target":"---",
        "certificate":{"nearest":2,"cover":[0,2,3],"triple":[0,1,2]}}));
    assert_eq!(r["absent_majority"], "---");
    assert_eq!(r["robust_through"], 0);
}

#[test]
fn invalid_inputs_and_certificates() {
    for v in [
        json!({"rows":[],"target":"+"}),
        json!({"rows":[""],"target":""}),
        json!({"rows":["+","--"],"target":"+"}),
        json!({"rows":["+-"],"target":"+++"}),
        json!({"rows":["+-"],"target":"10"}),
        json!({"rows":["+1"],"target":"++"}),
        json!({"rows":["+-"],"target":"++","noise":false}),
        json!({"rows":["+-","--"],"target":"--","certificate":{"nearest":0}}),
        json!({"rows":["+-","--"],"target":"++","certificate":{"nearest":1,"missing_pair":[1,1]}}),
        json!({"rows":["--"],"target":"++","certificate":{"nearest":0,"missing_pair":[1,0]}}),
    ] {
        bad(v);
    }
    for cert in [
        json!(null),
        json!({"nearest":0}),
        json!({"nearest":0,"missing_pair":[0,2]}),
        json!({"nearest":0,"missing_pair":[0,3]}),
        json!({"nearest":0,"cover":[0,1],"triple":[0,1,2]}),
        json!({"nearest":0,"cover":[0,1,2],"triple":[0,1,0]}),
        json!({"nearest":0,"cover":[0,1,2],"triple":[0,1,3]}),
        json!({"nearest":0,"cover":[0,1,2],"triple":[0,1,2],"extra":1}),
        json!({"nearest":0,"cover":[1,2,0],"triple":[0,1,2]}),
        json!({"nearest":0,"cover":[0,1,1],"triple":[0,1,2]}),
    ] {
        bad(json!({"rows":["+--","-+-","--+"],"target":"---","certificate":cert}));
    }
}
