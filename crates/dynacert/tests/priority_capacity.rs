use dynacert::api;
use rug::Integer;
use serde_json::{json, Value};

fn run(x: &Value) -> Result<Value, String> {
    api::call("priority_capacity", x)
}

fn replay(mut x: Value) -> Value {
    let out = run(&x).unwrap();
    assert_eq!(out["verdict"], "proved");
    x["certificate"] = out["certificate"].clone();
    assert_eq!(run(&x).unwrap(), out);
    out
}

#[test]
fn listed_supports_have_different_best_successors() {
    let mut x = json!({"bounds":[2,3,5,7],"supports":[[3,1,0],[0,2],[3,2]]});
    let out = replay(x.clone());
    assert_eq!(out["capacity"], "105");
    assert_eq!(out["exchanges"], json!(["2", "0", "15"]));
    assert_eq!(out["certificate"]["prices"], json!(["35", "7", "7", "1"]));
    assert_eq!(out["certificate"]["initial"], 1);
    assert_eq!(out["certificate"]["steps"], json!([1, 0, 2]));
    for (field, val) in [
        ("initial", json!(0)),
        ("steps", json!([0, 0, 2])),
        ("steps", json!([1, 2, 2])),
        ("prices", json!([34, 7, 7, 1])),
        ("prices", json!([35, 7, 7, 2])),
        ("prices", json!([35, 8, 7, 1])),
        ("prices", json!([36, 7, 7, 1])),
    ] {
        x["certificate"] = out["certificate"].clone();
        x["certificate"][field] = val;
        // A nonminimal price at an unused coordinate can remain valid.
        if x["certificate"]["prices"] == json!([35, 8, 7, 1]) {
            assert_eq!(run(&x).unwrap()["capacity"], "105");
        } else {
            assert!(run(&x).is_err(), "{x}");
        }
    }
}

// Independent tiny oracle. Enumerate all permitted signed digit triples.
// Minimize the largest loss over integer scalar prices nonnegative on
// every lexicographically positive triple. Here price 1 at the last
// coordinate and prices at most 2,6 before it suffice even with full support.
fn brute(b: [i32; 3], family: &[u32]) -> i32 {
    let mut positive = Vec::new();
    for x in -b[0]..=b[0] {
        for y in -b[1]..=b[1] {
            for z in -b[2]..=b[2] {
                let bits = u32::from(x != 0) + 2 * u32::from(y != 0) + 4 * u32::from(z != 0);
                if (x, y, z) > (0, 0, 0) && family.iter().any(|&s| s & bits == bits) {
                    positive.push((x, y, z));
                }
            }
        }
    }
    let mut least = i32::MAX;
    for u in 0..=6 {
        for v in 0..=2 {
            let cost = |&(x, y, z): &(i32, i32, i32)| x * u + y * v + z;
            if positive.iter().all(|p| cost(p) >= 0) {
                least = least.min(positive.iter().map(cost).max().unwrap());
            }
        }
    }
    least
}

#[test]
fn all_covering_families_of_three_priorities_match_signed_enumeration() {
    let mut checked = 0;
    for mask in 1..128 {
        let family: Vec<u32> = (1..8).filter(|i| mask & (1 << (i - 1)) != 0).collect();
        if family.iter().fold(0, |s, t| s | t) != 7 {
            continue;
        }
        let supports: Vec<Vec<_>> = family.iter().map(|s| (0..3).filter(|j| s & (1 << j) != 0).collect()).collect();
        for word in 0..8 {
            let b = [1 + (word & 1), 1 + ((word >> 1) & 1), 1 + ((word >> 2) & 1)];
            let ans = replay(json!({"bounds":b,"supports":supports}));
            assert_eq!(ans["capacity"], brute(b, &family).to_string());
            checked += 1;
        }
    }
    assert_eq!(checked, 872);
}

#[test]
fn compact_cardinality_equals_full_list_even_for_nonuniform_bounds() {
    for n in 1..=8 {
        for width in 1..=n {
            let bounds: Vec<_> = (0..n).map(|i| 1 + (3 * i) % 5).collect();
            let supports: Vec<Vec<_>> = (1u32..1 << n)
                .filter(|m| m.count_ones() == width)
                .map(|s| (0..n).filter(|i| s & (1 << i) != 0).collect())
                .collect();
            let a = replay(json!({"bounds":bounds,"supports":supports}));
            let b = replay(json!({"bounds":bounds,"width":width}));
            assert_eq!(a["capacity"], b["capacity"]);
            assert_eq!(a["certificate"]["prices"], b["certificate"]["prices"]);
        }
    }
}

#[test]
fn fibonacci_and_power_thresholds_include_large_exact_counts() {
    let mut f = Integer::from(1);
    let mut g = Integer::from(1);
    for n in 2..=36 {
        let a = replay(json!({"bounds":vec![1;n],"width":3}));
        assert_eq!(a["capacity"], Integer::from(&g * 2).to_string());
        (f, g) = (g.clone(), f + g);
    }
    let a = replay(json!({"bounds":vec![1;1025],"width":1025}));
    let value = Integer::from(1) << 1024u32;
    assert_eq!(a["capacity"], value.to_string());
    let a = replay(json!({"bounds":[value.to_string(),1],"width":2}));
    assert_eq!(a["capacity"], (value + 1u32).to_string());
    assert_eq!(replay(json!({"bounds":[17,42,3],"width":1}))["capacity"], "3");
    assert_eq!(replay(json!({"bounds":[9],"width":999}))["capacity"], "9");
}

#[test]
fn exact_capacity_can_be_used_as_local_repair_factor() {
    let mut x = json!({"factor":{"bounds":[1,1,1],"width":3},"bags":[
        {"variables":[0],"defect":[0,1]},{"variables":[0],"loss":[0,4]}]});
    let a = api::call("local_repair", &x).unwrap();
    assert_eq!(a["verdict"], "proved");
    let proof = run(&x["factor"]).unwrap();
    x["factor"]["certificate"] = proof["certificate"].clone();
    x["certificate"] = a["certificate"].clone();
    assert_eq!(api::call("local_repair", &x).unwrap(), a);
    x["factor"]["certificate"]["prices"][0] = json!(1);
    assert!(api::call("local_repair", &x).is_err());
    x["factor"] = json!({"bounds":[1,1,1],"width":2});
    x.as_object_mut().unwrap().remove("certificate");
    assert_eq!(api::call("local_repair", &x).unwrap()["verdict"], "false");
}

#[test]
fn missing_priorities_malformed_membership_and_tampering_are_errors() {
    for x in [
        json!({"bounds":[1,2],"supports":[[1]]}),
        json!({"bounds":[1],"supports":[[1]]}),
        json!({"bounds":[1],"supports":[[0,0]]}),
        json!({"bounds":[1],"supports":[[]]}),
        json!({"bounds":[1],"width":1,"supports":[[0]]}),
        json!({"bounds":[0],"width":1}),
        json!({"bounds":[],"width":1}),
        json!({"bounds":["3/2"],"width":1}),
        json!({"bounds":[1],"width":0}),
        json!({"bounds":[1,2,1],"width":2,"certificate":{"prices":[1,1,1]}}),
        json!({"bounds":[1,1],"width":2,"certificate":{"prices":[3,1]}}),
        json!({"bounds":[1],"width":1,"certificate":{"prices":[1],"steps":[]}}),
    ] {
        assert!(run(&x).is_err(), "{x}");
    }
}
