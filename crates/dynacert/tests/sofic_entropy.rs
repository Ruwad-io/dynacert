use dynacert::api;
use serde_json::{json, Value};

fn solve(d: &Value) -> Result<Value, String> {
    api::call("sofic_entropy", d)
}
fn binary() -> Value {
    json!({"task":"search","vertices":1,"source":[[0,0,0],[0,0,1]],"relation_vertices":1,"relation":[[0,0,0,0],[0,0,1,1]]})
}
fn counts(d: &Value, n: usize) -> Vec<u64> {
    let out = solve(d).unwrap();
    let b = &out["certificate"]["blocks"][0];
    let matrix = b["successors"].as_array().unwrap();
    let finals = b["finals"].as_array().unwrap();
    let mut row = vec![0u64; matrix.len()];
    row[0] = 1;
    (0..n)
        .map(|_| {
            let result = finals.iter().map(|j| row[j.as_u64().unwrap() as usize]).sum();
            let mut next = vec![0; matrix.len()];
            for (i, s) in matrix.iter().enumerate() {
                for j in s.as_array().unwrap() {
                    next[j.as_u64().unwrap() as usize] += row[i];
                }
            }
            row = next;
            result
        })
        .collect()
}
#[test]
fn full_collapsed_and_duplicate_labels() {
    let mut d = binary();
    assert_eq!(counts(&d, 6), vec![1, 2, 4, 8, 16, 32]);
    assert_eq!(solve(&d).unwrap()["positive"], true);
    d["source"] = json!([[0, 0, 0], [0, 0, 1], [0, 0, 1]]);
    assert_eq!(counts(&d, 5), vec![1, 2, 4, 8, 16]);
    d["relation"] = json!([[0, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0], [0, 0, 1, 1]]);
    assert_eq!(counts(&d, 5), vec![1, 1, 1, 1, 1]);
    assert_eq!(solve(&d).unwrap()["positive"], false);
}
#[test]
fn golden_mean_from_nontrivial_code() {
    let mut d = binary();
    let mut arcs = vec![];
    for i in 0..4 {
        for j in 0..4 {
            let (a, b, c, e) = (i / 2, i % 2, j / 2, j % 2);
            if a * (1 - c) == b * (1 - e) {
                arcs.push([i, j, a, b]);
            }
        }
    }
    d["relation_vertices"] = json!(4);
    d["relation"] = json!(arcs);
    assert_eq!(counts(&d, 9), vec![1, 2, 3, 5, 8, 13, 21, 34, 55]);
    let out = solve(&d).unwrap();
    d["task"] = json!("verify");
    d["certificate"] = out["certificate"].clone();
    assert_eq!(solve(&d).unwrap(), out);
    d["certificate"]["blocks"][0]["positive"] = json!(false);
    assert!(solve(&d).is_err());
}
#[test]
fn components_period_and_refusal() {
    let mut d = binary();
    d["vertices"] = json!(3);
    d["source"] = json!([[0, 1, 0], [1, 0, 1], [2, 2, 1], [0, 2, 1]]);
    let result = solve(&d).unwrap();
    assert_eq!(result["positive"], false);
    assert_eq!(result["certificate"]["blocks"].as_array().unwrap().len(), 2);
    assert_eq!(counts(&d, 5), vec![1, 0, 1, 0, 1]);
    d["vertices"] = json!(2);
    assert!(solve(&d).is_err());
    d["source"] = json!([[0, 1, 1]]);
    assert!(solve(&d).is_err());
}
