use dynacert::api;
use rug::Integer;
use serde_json::{json, Value};

fn run(x: &Value) -> Result<Value, String> {
    api::call("rule_escape", x)
}

fn replay(mut x: Value) -> Value {
    let ans = run(&x).unwrap();
    x["certificate"] = ans["certificate"].clone();
    assert_eq!(ans, run(&x).unwrap());
    ans
}

#[test]
fn resets_attain_the_exact_uniform_bound() {
    for k in [0, 1, 2, 3, 7, 10, 20, 45, 91] {
        let mut rows: Vec<_> = (0..k).map(|i| json!([[0, i + 1]])).collect();
        rows.push(json!([]));
        let ans = replay(json!({"rules":rows}));
        let expected: Integer = (Integer::from(1) << (k + 1)) - 2;
        assert_eq!(ans["verdict"], "proved");
        assert_eq!(ans["height"], k);
        assert_eq!(ans["coefficient"], expected.to_string());
        assert_eq!(ans["certificate"]["ranks"][0], k);
        assert_eq!(ans["certificate"]["mean"][k], "0");
    }
}

#[test]
fn adversary_changes_policy_and_components() {
    let ans = replay(json!({"rules":[[[2],[0,1]],[[2],[0,2]],[]]}));
    // d0 = 1 + (d0+d1)/2, d1 = 1+d0/2.
    assert_eq!(ans["certificate"], json!({"ranks":[2,1,0],"mean":["6","4","0"]}));
    let ans = replay(json!({"rules":[[[1,1,0]],[[1,2]],[],[[0],[1],[2]]]}));
    assert_eq!(ans["height"], 3);
    assert_eq!(ans["certificate"]["mean"], json!(["7/2", "2", "0", "9/2"]));
}

#[test]
fn zero_weight_can_change_the_repair_coefficient_only() {
    for (p, expected) in
        [(json!([1, 0]), Value::Null), (json!([0, 1]), json!("1")), (json!(["2/5", "3/5"]), json!("5/3"))]
    {
        let out = replay(json!({"rules":[[{"premises":[0,1],"weights":p}],[]]}));
        assert_eq!(out["verdict"], "proved");
        assert_eq!(out["height"], 1);
        assert_eq!(out["coefficient"], expected);
    }
}

#[test]
fn closed_set_and_distinct_valid_trap() {
    let mut x = json!({"rules":[[[1,2]],[[2],[3]],[[1]],[]]});
    let ans = replay(x.clone());
    assert_eq!(ans["verdict"], "false");
    assert_eq!(ans["support"], json!([0, 1, 2]));
    assert!(ans["coefficient"].is_null() && ans["height"].is_null());
    x["certificate"] = json!({"ranks":[null,null,null,0],"trap":[1,2]});
    replay(x);
}

#[test]
fn malformed_rules_and_false_certificates() {
    for rows in [
        json!([]),
        json!([[[]]]),
        json!([[[1]]]),
        json!([[[-1]]]),
        json!([[{"premises":[0],"weights":[0]}]]),
        json!([[{"premises":[0,0],"weights":[-1,2]}]]),
        json!([[{"premises":[0],"weights":[1,0]}]]),
        json!([[{"premises":[0],"weights":[1.0]}]]),
        json!([[{"premises":[0],"weight":[1]}]]),
    ] {
        assert!(run(&json!({"rules":rows})).is_err());
    }
    for c in [
        json!({"ranks":[null,0],"mean":[2,0]}),
        json!({"ranks":[1,0],"mean":[1,0]}),
        json!({"ranks":[1,0],"mean":[2,1]}),
        json!({"ranks":[1,0],"trap":[]}),
        json!({"ranks":[1,0],"trap":[0]}),
        json!({"ranks":[1,0],"trap":[0,0]}),
        json!({"ranks":[1,0],"trap":[0],"mean":[2,0]}),
        json!({"ranks":[1,0],"mean":[2,0],"support":[]}),
        json!({"ranks":[1,0],"mean":[2]}),
        json!(null),
    ] {
        assert!(run(&json!({"rules":[[[0,1]],[]],"certificate":c})).is_err());
    }
    assert!(run(&json!({"rules":[[[0]]],"certificate":{"ranks":[0],"mean":[0]}})).is_err());
}

// Inspect all subsets independently for each three-vertex family of
// inclusion-minimal nonempty rules (including the empty list of rules).
#[test]
fn every_three_vertex_antichain() {
    let mut lists = Vec::new();
    for mask in 0..128 {
        let row: Vec<usize> = (1..8).filter(|k| mask & (1 << (k - 1)) != 0).collect();
        if row.iter().all(|&a| row.iter().all(|&b| a == b || a & b != a)) {
            lists.push(row);
        }
    }
    assert_eq!(lists.len(), 19);
    for a in &lists {
        for b in &lists {
            for c in &lists {
                let rows = [a, b, c];
                let mut largest = 0usize;
                for set in 1usize..8 {
                    if rows.iter().enumerate().all(|(i, row)| set & (1 << i) == 0 || row.iter().any(|r| r & set == *r))
                    {
                        largest |= set;
                    }
                }
                let members = |bits: usize| (0..3).filter(|i| bits & (1 << i) != 0).collect::<Vec<_>>();
                let input = rows.map(|row| row.iter().copied().map(members).collect::<Vec<_>>());
                let ans = replay(json!({"rules":input}));
                assert_eq!(ans["support"], json!(members(largest)));
                assert_eq!(ans["coefficient"].is_null(), largest != 0);
            }
        }
    }
}

#[test]
fn long_chain_stays_sparse() {
    let n = 10_000;
    let mut rows: Vec<_> = (0..n).map(|i| json!([[i + 1]])).collect();
    rows.push(json!([]));
    let a = replay(json!({"rules":rows}));
    assert_eq!(a["height"], n);
    assert_eq!(a["coefficient"], n.to_string());
}
