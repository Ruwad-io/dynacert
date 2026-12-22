use dynacert::api::call;
use serde_json::{json, Value};

fn check(mut d: Value) -> Value {
    let r = call("local_ports", &d).unwrap();
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    assert_eq!(call("local_ports", &d).unwrap(), r);
    r
}
#[test]
fn weighted_shores_and_integer_gap() {
    let edges: Vec<_> = (0..3).flat_map(|i| (3..6).map(move |j| [i, j])).collect();
    for costs in [[1, 1, 1, 1, 1, 1], [9, 9, 7, 5, 4, 8], [1, 9, 3, 7, 8, 2]] {
        let opt = costs[..3].iter().sum::<u64>().min(costs[3..].iter().sum());
        let r = check(json!({"task":"search","edges":edges,"costs":costs}));
        assert_eq!(r["verdict"], "optimal");
        assert_eq!(r["upper_cost"], opt);
    }
    let r = check(json!({"task":"search","edges":[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],"costs":[1,1,1,1]}));
    assert_eq!(r["verdict"], "bounded");
    assert_eq!(r["lower_cost"], 2);
    assert_eq!(r["upper_cost"], 3);
}
#[test]
fn reject_tampered_witnesses() {
    let d = json!({"task":"verify","edges":[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],"costs":[1,1,1,1],
        "certificate":{"cover":[0,1,2],"edge_units":[1000000,0,0,0,0,1000000]}});
    assert_eq!(call("local_ports", &d).unwrap()["lower_cost"], 2);
    for (path, bad) in [
        ("/costs/0", json!(0)),
        ("/edges/2", json!([1, 0])),
        ("/certificate/cover", json!([0, 2])),
        ("/certificate/cover", json!([0, 2, 2, 1])),
        ("/certificate/edge_units/1", json!(1)),
        ("/certificate/edge_units/1", json!(u64::MAX)),
        ("/certificate/edge_units", json!([])),
    ] {
        let mut x = d.clone();
        *x.pointer_mut(path).unwrap() = bad;
        assert!(call("local_ports", &x).is_err());
    }
}
