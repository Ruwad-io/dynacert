use dynacert::api;
use serde_json::{json, Value};

fn axis(n: u64, h: u64, b: u64, k: u64) -> Value {
    json!({"size":n,"local_terms":h,"core":b,"terms":k})
}

fn run(x: &Value) -> Result<Value, String> {
    api::call("grid_contact", x)
}

fn replay(mut x: Value) -> Value {
    let ans = run(&x).unwrap();
    x["certificate"] = ans["certificate"].clone();
    assert_eq!(ans, run(&x).unwrap());
    ans
}

// For one constant per line a shift at (0,0) is detectable exactly when
// the corresponding edge belongs to a cycle of the bipartite graph.
fn cycle(mask: u32) -> bool {
    let mut seen = [false; 6];
    seen[0] = true;
    for _ in 0..6 {
        for i in 1..9 {
            if mask & (1 << i) != 0 {
                let (u, v) = (i / 3, i % 3 + 3);
                let connected = seen[u] || seen[v];
                seen[u] = connected;
                seen[v] = connected;
            }
        }
    }
    mask & 1 != 0 && seen[3]
}

#[test]
fn all_subsets_of_three_by_three_match_graph_connectivity() {
    let axes = vec![axis(3, 1, 1, 1); 2];
    for mask in 0..512u32 {
        let mut points = Vec::new();
        let mut bits = Vec::new();
        for i in 0..9 {
            if mask & (1 << i) != 0 {
                points.push([i / 3, i % 3]);
                bits.push(usize::from(cycle(mask & ((2 << i) - 1))));
            }
        }
        let ans = replay(json!({"axes":axes,"points":points}));
        assert_eq!(ans["verdict"], if cycle(mask) { "false" } else { "proved" });
        assert_eq!(ans["prefix_information"], json!(bits));
        if cycle(mask) {
            let p = ans["field_order"].as_u64().unwrap() as u128;
            let weights = ans["contrast"]["weights"].as_array().unwrap();
            let mut sums = [0u128; 6];
            for (point, w) in points.iter().zip(weights) {
                sums[point[0]] += w.as_u64().unwrap() as u128;
                sums[point[1] + 3] += w.as_u64().unwrap() as u128;
            }
            assert!(sums.iter().all(|s| s % p == 0));
            assert_ne!(weights[0], 0);
        } else {
            assert!(ans["contrast"].is_null());
        }
    }
}

#[test]
fn exact_intermediate_and_full_thresholds_with_repeated_observations() {
    let axes = vec![axis(5, 2, 2, 2); 2];
    let mut points = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            if i != 1 && j != 1 {
                points.push([i, j]);
            }
        }
    }
    points.push([0, 0]);
    for i in 0..4 {
        for j in 0..4 {
            if i == 1 || j == 1 {
                points.push([i, j]);
            }
        }
    }
    let ans = replay(json!({"axes":axes,"points":points}));
    assert_eq!(ans["contrast"]["read_count"], 9);
    assert_eq!(ans["first_possible_read_count"], "9");
    assert_eq!(ans["sufficient_full_read_count"], "16");
    assert_eq!(ans["message_symbols"], "4");
    assert_eq!(ans["prefix_information"][9], 1);
    assert_eq!(ans["prefix_information"][16], 4);
    assert_eq!(ans["joint_rank"], 16);
    assert_eq!(ans["local_rank"], 12);
    for (i, r) in ans["prefix_information"].as_array().unwrap().iter().enumerate() {
        let rank = r.as_u64().unwrap();
        let reads = (i + 1).min(9) + i.saturating_sub(9);
        if rank > 0 {
            let reads = reads as u64;
            assert!(reads >= 4 + rank && (reads - 4 - rank).pow(2) >= 16 * rank);
        }
    }
}

#[test]
fn nonconstant_distance_rectangular_grid_and_masked_columns() {
    let axes = [axis(5, 2, 2, 1), axis(8, 3, 3, 2)];
    let points: Vec<_> = (0..5).flat_map(|x| (0..8).map(move |y| [x, y])).collect();
    let ans = replay(json!({"axes":axes,"points":points}));
    assert_eq!(ans["minimum_distance"], "4");
    assert_eq!(ans["repair_factor"], "10");
    assert_eq!(ans["prefix_information"][39], 2);
    assert_eq!(ans["local_rank"], 25);
    assert_eq!(ans["joint_rank"], 27);
    let empty = replay(json!({"axes":axes,"points":[[4,7],[4,7],[4,0]]}));
    assert_eq!(empty["verdict"], "proved");
    assert_eq!(empty["local_rank"], 2);
}

#[test]
fn no_enumeration_of_the_grid_or_message_polynomials() {
    let axes = vec![axis(8, 4, 2, 2); 32];
    let points = [vec![0; 32], vec![1; 32], vec![1; 32]];
    let ans = replay(json!({"axes":axes,"points":points}));
    assert_eq!(ans["cells"], (1u128 << 96).to_string());
    assert_eq!(ans["message_symbols"], (1u64 << 32).to_string());
    assert_eq!(ans["first_possible_read_count"], 5u128.pow(32).to_string());
    assert_eq!(ans["verdict"], "proved");
}

#[test]
fn false_certificates_and_invalid_inputs_are_refused() {
    let data = json!({"axes":[axis(3,1,1,1)],"points":[[0],[1]]});
    let cert = run(&data).unwrap()["certificate"].clone();
    let mut bad = data.clone();
    bad["certificate"] = cert.clone();
    bad["certificate"]["local"] = json!({"indices":[],"transform":[]});
    assert!(run(&bad).is_err());
    bad["certificate"] = cert.clone();
    bad["certificate"]["products"][0]["transform"][0][0] = json!(0);
    assert!(run(&bad).is_err());
    bad["certificate"] = cert.clone();
    bad["certificate"]["joint"]["indices"][1] = json!(0);
    assert!(run(&bad).is_err());
    bad["certificate"] = cert;
    bad["certificate"]["joint"]["transform"][0][0] = json!((1u64 << 61) - 1);
    assert!(run(&bad).is_err());
    for d in [
        json!({"axes":[],"points":[]}),
        json!({"axes":[axis(2,1,1,1)],"points":[[2]]}),
        json!({"axes":[axis(3,1,2,1)],"points":[]}),
        json!({"axes":[axis(3,1,1,2)],"points":[]}),
        json!({"axes":[axis(3,0,1,1)],"points":[]}),
        json!({"axes":[axis(u64::MAX,1,1,1)],"points":[]}),
        json!({"axes":[axis(2,1,1,1)],"points":[[1,0]]}),
    ] {
        assert!(run(&d).is_err(), "{d}");
    }
}
