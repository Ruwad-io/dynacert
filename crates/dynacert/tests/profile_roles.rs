use dynacert::api::call;
use serde_json::{json, Value};
use std::collections::BTreeSet;

fn data(n: usize, p: usize, c: usize) -> Value {
    let names: Vec<_> = (0..n).map(|i| format!("v{i}")).collect();
    json!({"points":names,"colors":c,"arity":p,"observations":[]})
}

fn run(d: &Value) -> Value {
    call("profile_roles", d).unwrap()
}

fn add(d: &mut Value, tuple: Value, color: usize) {
    d["observations"].as_array_mut().unwrap().push(json!({"tuple":tuple,"color":color}));
}

fn replay(d: &Value, out: &Value) {
    let mut verify = d.clone();
    verify["certificate"] = out["certificate"].clone();
    assert_eq!(run(&verify), *out);
}

#[test]
fn adaptive_queries_omit_every_marked_point() {
    let mut d = data(5, 2, 2);
    for (row, a) in [([0, 1], 0), ([1, 2], 0), ([2, 3], 1), ([3, 4], 1)] {
        add(&mut d, json!(row), a);
    }
    let r = run(&d);
    assert_eq!(r, json!({"verdict":"not concluded","threshold":5,"next":[0,2],"certificate":null}));
    for a in 0..2 {
        let mut completed = d.clone();
        add(&mut completed, r["next"].clone(), a);
        let ok = run(&completed);
        assert_eq!(ok["verdict"], "proved");
        assert_eq!(ok["certificate"]["color"], a);
        replay(&completed, &ok);
    }
}

#[test]
fn reject_forged_positions_omissions_and_colors() {
    let mut d = data(3, 2, 1);
    for t in [[0, 1], [1, 2], [0, 2]] {
        add(&mut d, json!(t), 0);
    }
    let out = run(&d);
    let proof = json!({"point":1,"color":0,"tuples":[[1,2],[0,1],[0,2]]});
    assert_eq!(out["certificate"], proof);
    replay(&d, &out);
    for (field, bad) in [
        ("point", json!(0)),
        ("color", json!(1)),
        ("tuples", json!([[1, 2], [0, 1]])),
        ("tuples", json!([[0, 1], [1, 2], [0, 2]])),
        ("tuples", json!([[1, 2], [0, 1], [0, 1]])),
        ("extra", json!(42)),
    ] {
        d["certificate"] = proof.clone();
        d["certificate"][field] = bad;
        assert!(call("profile_roles", &d).is_err());
    }
    d["certificate"] = proof;
    d["observations"].as_array_mut().unwrap().pop();
    assert!(call("profile_roles", &d).is_err());
}

#[test]
fn negative_witness_needs_complete_table_and_every_incident_pair() {
    let mut d = data(3, 2, 2);
    add(&mut d, json!([0, 1]), 0);
    add(&mut d, json!([1, 2]), 0);
    let query = run(&d);
    assert_eq!(query["next"], json!([0, 2]));
    let partial = d.clone();
    add(&mut d, json!([0, 2]), 1);
    let out = run(&d);
    assert_eq!(out["verdict"], "false");
    replay(&d, &out);
    let mut invalid = partial;
    invalid["certificate"] = out["certificate"].clone();
    assert!(call("profile_roles", &invalid).is_err());
    for a in [0, 2] {
        d["certificate"] = out["certificate"].clone();
        d["certificate"]["missing"][0][2] = json!(a);
        assert!(call("profile_roles", &d).is_err());
    }
    d["certificate"] = out["certificate"].clone();
    d["certificate"]["missing"].as_array_mut().unwrap().pop();
    assert!(call("profile_roles", &d).is_err());
}

#[test]
fn singleton_and_oversized_palette() {
    let mut d = data(3, 1, 2);
    add(&mut d, json!([0]), 0);
    add(&mut d, json!([1]), 1);
    assert_eq!(run(&d)["next"], json!([2]));
    add(&mut d, json!([2]), 1);
    let out = run(&d);
    assert_eq!(out["threshold"], 3);
    assert_eq!(out["verdict"], "proved");
    replay(&d, &out);
    for p in 1..=3 {
        let huge = data(3, p, usize::MAX);
        let unknown = run(&huge);
        assert_eq!(unknown["threshold"], Value::Null);
        assert_eq!(unknown["verdict"], "not concluded");
    }
}

#[test]
fn refuse_malformed_colors_points_and_rows() {
    for (field, value) in [
        ("points", json!(["a", "a", "b"])),
        ("points", json!([1, 2, 3])),
        ("colors", json!(0)),
        ("arity", json!(0)),
        ("arity", json!(4)),
        ("arity", json!(1.5)),
        ("certificate", Value::Null),
        ("unsupported", json!(0)),
        ("observations", json!([{"tuple":[0,2],"color":1},{"tuple":[0,2],"color":0}])),
        ("observations", json!([{"tuple":[2,0],"color":1}])),
        ("observations", json!([{"tuple":[0,1],"color":2}])),
        ("observations", json!([{"tuple":[0,3],"color":0}])),
        ("observations", json!([{"tuple":[1,1],"color":0}])),
        ("observations", json!([{"tuple":[0],"color":1}])),
    ] {
        let mut d = data(3, 2, 2);
        d[field] = value;
        assert!(call("profile_roles", &d).is_err(), "{d}");
    }
}

// Independent bit-mask enumeration for small complete tables.
fn subsets(n: usize, p: usize) -> Vec<Vec<usize>> {
    (0..1_usize << n)
        .filter(|m| m.count_ones() as usize == p)
        .map(|m| (0..n).filter(|i| m & (1 << i) != 0).collect())
        .collect()
}

#[test]
fn all_binary_colorings_agree_with_direct_test_including_adaptive_search() {
    for (n, p) in [(3, 1), (4, 2), (5, 2), (5, 3)] {
        let rows = subsets(n, p);
        for mask in 0..1_usize << rows.len() {
            let color = |i: usize| (mask >> i) & 1;
            let exists = (0..n).any(|v| {
                (0..2).any(|a| {
                    (0..=p).all(|j| {
                        rows.iter()
                            .enumerate()
                            .any(|(i, row)| color(i) == a && if j == p { !row.contains(&v) } else { row[j] == v })
                    })
                })
            });
            let mut d = data(n, p, 2);
            let mut seen = BTreeSet::new();
            loop {
                let out = run(&d);
                if out["verdict"] != "not concluded" {
                    assert_eq!(out["verdict"], if exists { "proved" } else { "false" });
                    replay(&d, &out);
                    break;
                }
                let i = rows.iter().position(|row| out["next"] == json!(row)).unwrap();
                assert!(seen.insert(i));
                add(&mut d, out["next"].clone(), color(i));
            }
        }
    }
}

#[test]
fn exact_bound_at_one_point_less() {
    for (p, c) in [(2, 3), (3, 2), (4, 2), (5, 1)] {
        let n = (p - 1) * (1 << c);
        let mut d = data(n, p, c);
        for t in subsets(n, p) {
            let diff = (t[0] / (p - 1)) ^ (t[p - 1] / (p - 1));
            let a = c - 1 - diff.ilog2() as usize;
            add(&mut d, json!(t), a);
        }
        let out = run(&d);
        assert_eq!(out["verdict"], "false");
        assert_eq!(out["threshold"], n + 1);
        replay(&d, &out);
    }
}

#[test]
fn large_arity_does_not_require_a_complete_table() {
    let (p, c) = (18, 3);
    let n = (p - 1) * (1 << c) + 1;
    let mut d = data(n, p, c);
    for i in 0..=n * (p + 1) * c {
        let out = run(&d);
        if out["verdict"] == "proved" {
            assert!(i > p);
            replay(&d, &out);
            return;
        }
        let row: Vec<usize> = serde_json::from_value(out["next"].clone()).unwrap();
        let a = (row[0] * row[3] + row[7] + row[p - 1]) % c;
        add(&mut d, json!(row), a);
    }
    panic!("query bound exceeded");
}
