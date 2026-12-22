use dynacert::api::call;
use serde_json::{json, Value};

fn check(edges: &[[usize; 2]], costs: &[u64]) -> Value {
    let mut d = json!({"task":"search","edges":edges,"costs":costs});
    let r = call("tree_ports", &d).unwrap();
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    assert_eq!(call("tree_ports", &d).unwrap(), r);
    r
}

// Independent brute force over all port subsets on all increasing trees up to 7 vertices.
#[test]
fn all_small_increasing_trees() {
    for n in 2..=7 {
        let prices: Vec<u64> = (0..n).map(|i| ((i * 3 + n) % 7) as u64).collect();
        for mut code in 0..(1..n).product::<usize>() {
            let mut adj = vec![0usize; n];
            let mut edges = Vec::new();
            for i in 1..n {
                let j = code % i;
                code /= i;
                adj[i] |= 1 << j;
                adj[j] |= 1 << i;
                edges.push([i, j]);
            }
            let full = (1 << n) - 1;
            let mut opt = u64::MAX;
            for set in 1usize..=full {
                let mut black = set;
                loop {
                    let mut next = black;
                    for (i, &neighbors) in adj.iter().enumerate() {
                        let rest = neighbors & !black;
                        if black & (1 << i) != 0 && rest.count_ones() == 1 {
                            next |= rest;
                        }
                    }
                    if next == black {
                        break;
                    }
                    black = next;
                }
                if black == full {
                    opt = opt.min((0..n).filter(|i| set & (1 << i) != 0).map(|i| prices[i]).sum());
                }
            }
            assert_eq!(check(&edges, &prices)["cost"], opt);
        }
    }
}

#[test]
fn forbid_false_optimum() {
    let mut d = json!({"task":"search","edges":[[0,1],[0,2],[0,3]],"costs":[2,9,3,7]});
    let r = call("tree_ports", &d).unwrap();
    assert_eq!(r["cost"], 10);
    d["certificate"] = r["certificate"].clone();
    d["task"] = json!("verify");
    for (path, bad) in [
        ("/edges/2", json!([2, 1])),
        ("/certificate/sites", json!([0, 2])),
        ("/certificate/lower/1/1", json!(u64::MAX)),
        ("/certificate/lower/0/0", json!(11)),
        ("/certificate/lower/0/0", json!(9)),
        ("/certificate/sites", json!([2, 2, 3])),
    ] {
        let mut x = d.clone();
        *x.pointer_mut(path).unwrap() = bad;
        assert!(call("tree_ports", &x).is_err());
    }
}
