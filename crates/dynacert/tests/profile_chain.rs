use dynacert::api::call;
use serde_json::{json, Value};

fn run(d: &Value) -> Value {
    call("profile_chain", d).unwrap()
}

fn replay(d: &Value, out: &Value) {
    let mut again = d.clone();
    again["certificate"] = out["certificate"].clone();
    assert_eq!(run(&again), *out);
}

#[test]
fn positive_and_partial() {
    // At level one points 0 and 1 already agree, but the history
    // of point 4 now consists of the first block in color 0 only.
    let mut d = json!({"levels":[[2,2],[2,1]],"rows":[[0],[0],[1],[0,1],[0]]});
    assert_eq!(
        run(&d),
        json!({"verdict":"not concluded","threshold":"9","certificate":null,
                              "next":{"point":4,"level":1,"groups":[[0,1]]}})
    );
    d["rows"][4] = json!([0, 1]);
    let out = run(&d);
    let proof = json!({"groups":[[0,1],[3]],"terminal":4});
    assert_eq!(out, json!({"verdict":"proved","threshold":"9","certificate":proof}));
    replay(&d, &out);
    for bad in [
        json!({"groups":[[0,1],[2]],"terminal":4}),
        json!({"groups":[[0,0],[3]],"terminal":4}),
        json!({"groups":[[0,3],[1]],"terminal":4}),
        json!({"groups":[[0,1],[3]],"terminal":3}),
        json!({"groups":[[0,1],[3]],"terminal":42}),
        json!({"groups":[[0,1],[3]],"terminal":4,"cuts":[]}),
    ] {
        d["certificate"] = bad;
        assert!(call("profile_chain", &d).is_err());
    }
    d["certificate"] = proof;
    d["rows"][3] = json!([0]);
    assert!(call("profile_chain", &d).is_err());
}

#[test]
fn extremal_and_time_order() {
    let mut d = json!({"levels":[[2,2],[2,1]],"rows":[[0],[1],[0],[1],[0,0],[0,1],[1,1],[1,0]]});
    let out = run(&d);
    assert_eq!(out, json!({"verdict":"false","threshold":"9","certificate":{"cuts":[0,0,0,0,1,1,1,1]}}));
    replay(&d, &out);
    d["rows"].as_array_mut().unwrap().push(json!([1, 1]));
    let hit = run(&d);
    assert_eq!(hit["certificate"], json!({"groups":[[1,3],[6]],"terminal":8}));
    replay(&d, &hit);
    // Capacity alone is insufficient: the first child may not come
    // before an item assigned to its own parent.
    let mut fake = json!({"levels":[[1,1],[2,1]],"rows":[[0,1],[0,0],[0,0]],"certificate":{"cuts":[1,0,1]}});
    assert!(call("profile_chain", &fake).is_err());
    fake["certificate"] = json!({"cuts":[0,1,1]});
    assert!(call("profile_chain", &fake).is_err());
    fake["certificate"] = json!({"cuts":[0,1,u64::MAX]});
    assert!(call("profile_chain", &fake).is_err());
}

#[test]
fn large_and_invalid() {
    let empty = json!({"levels":[[1u64<<50,1],[1u64<<50,1]],"rows":[]});
    let out = run(&empty);
    assert_eq!(out["threshold"], ((1u128 << 100) + (1u128 << 50) + 1).to_string());
    replay(&empty, &out);
    for d in [
        json!({"levels":[],"rows":[]}),
        json!({"levels":[[2,0]],"rows":[]}),
        json!({"levels":[[0,2]],"rows":[]}),
        json!({"levels":[[2,1]],"rows":[[2]]}),
        json!({"levels":[[2,1]],"rows":[[0,0]]}),
        json!({"levels":[[2,1]],"rows":[],"extra":false}),
        json!({"levels":[[2,1]],"rows":[[]],"certificate":{"cuts":[0]}}),
    ] {
        assert!(call("profile_chain", &d).is_err());
    }
}

fn direct(rows: &[usize], first: usize, second: usize) -> bool {
    (0..rows.len()).any(|last| {
        let v = rows[last];
        // Enumerate the boundary between the two nonempty groups.
        (0..last).any(|split| {
            rows[..split].iter().filter(|&&w| w / 2 == v / 2).count() >= first
                && rows[split..last].iter().filter(|&&w| w == v).count() >= second
        })
    })
}

#[test]
fn exhaustive_binary_pairs() {
    for width in 0..=7 {
        for mask in 0..1_usize << (2 * width) {
            let rows: Vec<_> = (0..width).map(|i| (mask >> (2 * i)) & 3).collect();
            for (p, q) in [(1, 1), (2, 1), (1, 2)] {
                let digits: Vec<_> = rows.iter().map(|&v| [v / 2, v % 2]).collect();
                let d = json!({"levels":[[2,p],[2,q]],"rows":digits});
                let out = run(&d);
                assert_eq!(out["verdict"], if direct(&rows, p, q) { "proved" } else { "false" });
                replay(&d, &out);
            }
        }
    }
}

#[test]
fn three_levels_and_early_success() {
    let mut d = json!({"levels":[[3,1],[3,1],[3,2]],"rows":[[0],[2],[0,1],[0,2],[0,1,2],[0,1,0],[0,1,2],[0,1,2],[]]});
    let out = run(&d);
    assert_eq!(out, json!({"verdict":"proved","threshold":"67","certificate":{"groups":[[0],[2],[4,6]],"terminal":7}}));
    replay(&d, &out);
    // Non-greedy witnesses are accepted if all the comparisons are supplied.
    d["rows"][1] = json!([0]);
    d["certificate"] = json!({"groups":[[1],[2],[4,6]],"terminal":7});
    assert_eq!(run(&d)["verdict"], "proved");
}
