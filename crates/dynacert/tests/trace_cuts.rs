use dynacert::api::{call, COMMANDS};
use serde_json::{json, Value};

fn checked(problem: &Value) -> Value {
    let report = call("trace_cuts", problem).unwrap();
    let mut replay = problem.clone();
    replay["certificate"] = report["certificate"].clone();
    assert_eq!(report, call("trace_cuts", &replay).unwrap());
    report
}

fn example() -> Value {
    json!({"incoming":[[],[[0,5]],[],[[2,5]],[],[[4,5],[0,2]]],"block_limit":3,"budget":5})
}

#[test]
fn irregular_cuts_beat_every_periodic_offset() {
    assert!(COMMANDS.contains(&"trace_cuts"));
    let mut p = example();
    let report = checked(&p);
    assert_eq!(
        report,
        json!({
            "verdict":"proved","minimum":5,"blocks":3,"crossing_cost":2,
            "periodic_average_floor":9,
            "certificate":{"cuts":[0,2,4,6],"potential":[0,8,3,8,4,9,5]}
        })
    );
    p["budget"] = json!(4);
    let no = checked(&p);
    assert_eq!(no["verdict"], "false");
    assert_eq!(no["certificate"], report["certificate"]);
    // Replay must accept a feasible lower bound even when some prefix
    // prices differ from the maxima produced during search.
    p["certificate"] = report["certificate"].clone();
    p["certificate"]["potential"][1] = json!(7);
    assert_eq!(call("trace_cuts", &p).unwrap()["minimum"], 5);
}

#[test]
fn endpoints_weights_and_overflow() {
    let empty = checked(&json!({"incoming":[],"block_limit":2,"budget":0}));
    assert_eq!(empty["certificate"], json!({"cuts":[0],"potential":[0]}));
    assert_eq!(empty["minimum"], 0);
    let p = json!({"incoming":[[],[],[],[0,0,[1,7]]],"block_limit":1,"block_cost":0,"budget":8});
    let report = checked(&p);
    assert_eq!(report["minimum"], 9);
    assert_eq!(report["periodic_average_floor"], 9);
    assert_eq!(report["verdict"], "false");
    let wide = checked(&json!({"incoming":[[],[0],[]],"block_limit":99,"budget":1}));
    assert_eq!(wide["certificate"]["cuts"], json!([0, 3]));
    let big = checked(&json!({"incoming":[[],[[0,u64::MAX]]],"block_limit":1,"block_cost":0,"budget":u64::MAX}));
    assert_eq!(big["minimum"], u64::MAX);
}

#[test]
fn malformed_or_unproved_inputs_are_refused() {
    for p in [
        json!({"incoming":[[0]],"block_limit":1,"budget":1}),
        json!({"incoming":[[],[2]],"block_limit":1,"budget":1}),
        json!({"incoming":[[],[[0,0]]],"block_limit":1,"budget":1}),
        json!({"incoming":[[],[[0,1,1]]],"block_limit":1,"budget":1}),
        json!({"incoming":[[],[[0,u64::MAX]]],"block_limit":1,"budget":1}),
        json!({"incoming":[[],[]],"block_limit":1,"budget":1,"block_cost":u64::MAX}),
        json!({"incoming":[[]],"block_limit":0,"budget":1}),
        json!({"incoming":[[]],"block_limit":1,"budget":1,"price":0}),
        json!({"incoming":[[]],"block_limit":1}),
    ] {
        assert!(call("trace_cuts", &p).is_err());
    }
    let mut p = example();
    let valid = checked(&p)["certificate"].clone();
    for cuts in [
        json!([]),
        json!([0, 4, 6]),
        json!([1, 3, 6]),
        json!([0, 2, 4, 5]),
        json!([0, 2, 1, 4, 6]),
        json!([0, 3, 6]),
        json!([0, 3, 7, 6]),
    ] {
        p["certificate"] = valid.clone();
        p["certificate"]["cuts"] = cuts;
        assert!(call("trace_cuts", &p).is_err());
    }
    for pot in
        [json!([0]), json!([1, 8, 3, 8, 4, 9, 5]), json!([0, 0, 3, 8, 4, 9, 5]), json!([0, 8, 3, 8, 4, u64::MAX, 5])]
    {
        p["certificate"] = valid.clone();
        p["certificate"]["potential"] = pot;
        assert!(call("trace_cuts", &p).is_err());
    }
    p["certificate"] = json!({"cuts":[0,3,6],"potential":[0,8,3,8,4,9,9]});
    assert!(call("trace_cuts", &p).is_err());
}

// Independent finite enumeration. Count each edge once using the mask of
// cuts strictly after its source and no later than its destination.
fn cost(n: usize, limit: usize, base: u64, edges: &[(usize, usize, u64)], cuts: usize) -> Option<u64> {
    let mut last = 0;
    let mut value = 0;
    for b in 1..=n {
        if b == n || (cuts >> b) & 1 == 1 {
            if b - last > limit {
                return None;
            }
            last = b;
            value += base;
        }
    }
    for &(u, v, w) in edges {
        if (u + 1..=v).any(|b| (cuts >> b) & 1 == 1) {
            value += w;
        }
    }
    Some(value)
}

#[test]
fn every_forward_graph_up_to_five_steps() {
    for n in 1..=5 {
        let pairs = (0..n).flat_map(|v| (0..v).map(move |u| (u, v))).collect::<Vec<_>>();
        for graph in 0..(1usize << pairs.len()) {
            let mut rows = vec![Vec::<Value>::new(); n];
            let mut edges = Vec::new();
            for (j, &(u, v)) in pairs.iter().enumerate() {
                if graph >> j & 1 == 1 {
                    let w = 1 + (j % 4) as u64;
                    rows[v].push(json!([u, w]));
                    edges.push((u, v, w));
                }
            }
            for limit in 1..=n + 1 {
                for base in [0, 2] {
                    let min =
                        (0..1usize << (n - 1)).filter_map(|m| cost(n, limit, base, &edges, m << 1)).min().unwrap();
                    let periodic = (0..limit)
                        .map(|r| {
                            let m = (1..n).filter(|b| b % limit == r).fold(0, |bits, b| bits | 1 << b);
                            cost(n, limit, base, &edges, m).unwrap()
                        })
                        .sum::<u64>()
                        / limit as u64;
                    let p = json!({"incoming":rows,"block_limit":limit,"block_cost":base,"budget":min});
                    let out = checked(&p);
                    assert_eq!(out["minimum"], min, "{p}");
                    assert_eq!(out["periodic_average_floor"], periodic, "{p}");
                    assert_eq!(out["verdict"], "proved");
                }
            }
        }
    }
}
