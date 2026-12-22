//! Exact acquisition and independent replay. All masks are synthetic.
use dynacert::api;
use serde_json::{json, Value};

fn run(v: &Value) -> Result<Value, String> {
    api::call("lemma_cover", v)
}
fn gap() -> Value {
    serde_json::from_str(include_str!("common/lemma_cover.json")).unwrap()
}
fn solve(mut v: Value) -> Value {
    let report = run(&v).unwrap();
    v["task"] = json!("plan");
    let plan = run(&v).unwrap();
    assert_eq!(plan["verdict"], "planned");
    v["task"] = json!("check");
    v["certificate"] = report["certificate"].clone();
    assert_eq!(run(&v).unwrap(), report);
    report
}

#[test]
fn separates_groups_and_rounds_up() {
    assert!(api::COMMANDS.contains(&"lemma_cover"));
    let v = json!({"target":"111111","library":["110000","011000","101000","000110","000011","000101"]});
    let r = solve(v);
    assert_eq!(r["verdict"], "optimal");
    assert_eq!(r["price"], json!({"lower":4,"upper":4}));
    assert_eq!(r["entries"], r["price"]);
    assert_eq!(r["height"], json!({"lower":3,"upper":6}));
    assert!(r["count"].is_null());
    assert_eq!(r["certificate"]["packing"].as_array().unwrap().len(), 2);
}

#[test]
fn beyond_fractional_cover() {
    for price in [1, 200, 1_000_000] {
        let mut v = gap();
        v["costs"] = json!(vec![price; 4]);
        let r = solve(v.clone());
        assert_eq!(r["verdict"], "optimal");
        assert_eq!(r["packing_lower"], price * 2);
        assert_eq!(r["count"], json!({"words":"0","subsets":64,"price_lower":3*price}));
        assert_eq!(r["price"]["lower"], price * 3);
        v["task"] = json!("check");
        v["certificate"] = r["certificate"].clone();
        v["certificate"].as_object_mut().unwrap().remove("count");
        assert_eq!(run(&v).unwrap()["verdict"], "bounded");
        v["certificate"]["count"] = json!({"positions":[0,1,2,3,4,5],"unit":price,"budget":3});
        let positive = run(&v).unwrap();
        assert_eq!(positive["verdict"], "bounded");
        // Exactly the permutations of three distinct vertices.
        assert_eq!(positive["count"]["words"], "24");
    }
}

#[test]
fn purchased_laws_are_free_on_reuse() {
    let mut v = json!({"target":"1111","library":["1111","1010","0100","0001","0101"],
        "costs":[10,0,1,1,3]});
    let r = solve(v.clone());
    assert_eq!(r["price"], json!({"lower":2,"upper":2}));
    assert_eq!(r["certificate"]["selected"], json!([1, 2, 3]));
    v["costs"] = json!([10, 0, 0, 0, 3]);
    let again = solve(v);
    assert_eq!(again["price"], json!({"lower":0,"upper":0}));
    assert_eq!(again["entries"]["lower"], 1);
    let e = solve(json!({"target":"00","library":[]}));
    assert_eq!(e["price"]["lower"], 0);
    assert_eq!(e["entries"]["lower"], 0);
    let u = solve(json!({"target":"101","library":["011","001"]}));
    assert_eq!(u["verdict"], "uncovered");
    assert_eq!(u["missing"], 0);
}

#[test]
fn arbitrary_costs_signed_count_is_exact() {
    // All normalized words of cost s covering two independent demands,
    // with letter costs 2,3 and one waiting letter of cost 1.
    let mut v = json!({"task":"check","target":"11","library":["10","01"],"costs":[2,3],
        "certificate":{"selected":[0,1],"packing":[],
            "count":{"positions":[0,1],"unit":1,"budget":0}}});
    for (b, words) in [(0, 0), (1, 0), (4, 0), (5, 2), (6, 6), (7, 15)] {
        v["certificate"]["count"]["budget"] = json!(b);
        let r = run(&v).unwrap();
        assert_eq!(r["count"]["words"], words.to_string());
        assert_eq!(r["price"]["lower"], if b < 5 { b + 1 } else { 0 });
    }
    v["certificate"]["count"]["budget"] = json!(64);
    let huge = run(&v).unwrap();
    assert_ne!(huge["count"]["words"], "0");
}

#[test]
fn exact_counter_does_not_wrap() {
    let count = json!({"positions":[0],"unit":1,"budget":64});
    let r = run(&json!({"task":"check","target":"1","library":["1","1","1"],
        "certificate":{"selected":[0],"packing":[],"count":count}}))
    .unwrap();
    assert_eq!(r["count"]["words"], u128::MAX.to_string());
}

#[test]
fn catalog_and_witness_refusals() {
    for v in [
        json!({"library":[],"target":""}),
        json!({"target":"1","library":["10"]}),
        json!({"target":"2","library":["0"]}),
        json!({"target":"1","library":["1"],"costs":[]}),
        json!({"target":"1","library":["1"],"costs":[-1]}),
        json!({"target":"1","library":["1"],"costs":[1000001]}),
        json!({"target":"1","library":["1"],"task":"solve","certificate":{}}),
        json!({"target":"1".repeat(4097),"library":[]}),
        json!({"target":"1","library":vec!["0";2049]}),
        json!({"target":"1","library":["1"],"task":true}),
    ] {
        assert!(run(&v).is_err(), "{v}");
    }
    let mut v = json!({"task":"check","target":"110","library":["110","100","010"]});
    for cert in [
        json!({"selected":[0,0],"packing":[]}),
        json!({"selected":[0,4],"packing":[]}),
        json!({"selected":[1],"packing":[]}),
        json!({"missing":0}),
        json!({"missing":2}),
        json!({"missing":3}),
        json!({"missing":1,"selected":[]}),
        json!({"selected":[0],"packing":[{"unit":1,"weights":[[0,1],[1,1]]}]}),
        json!({"selected":[0],"packing":[{"unit":2,"weights":[[0,1]]},{"unit":2,"weights":[[1,1]]}]}),
        json!({"selected":[0],"packing":[{"unit":1,"weights":[[2,1]]}]}),
        json!({"selected":[0],"packing":[{"unit":1,"weights":[[1,0]]}]}),
        json!({"selected":[0],"packing":[{"unit":0,"weights":[[1,2]]}]}),
        json!({"selected":[0],"packing":[{"unit":1,"weights":[[0,u64::MAX]]}]}),
        json!({"selected":[0],"packing":[{"unit":3,"weights":[[0,1],[0,1]]}]}),
        json!({"selected":[0],"packing":[],"count":{"positions":[0],"unit":2,"budget":1}}),
        json!({"selected":[0],"packing":[],"count":{"positions":[0,1],"unit":1,"budget":65}}),
        json!({"selected":[0],"packing":[],"count":{"positions":[0,0],"unit":1,"budget":1}}),
        json!({"selected":[0],"packing":[],"count":{"positions":[2],"unit":1,"budget":1}}),
        json!({"selected":[0],"packing":[],"count":{"positions":[0],"unit":1,"budget":1,"words":"0"}}),
    ] {
        v["certificate"] = cert;
        assert!(run(&v).is_err(), "{v}");
    }
}

#[test]
fn exact_bounds_on_small_weighted_catalogs() {
    // Independent finite test oracle. Enumerate at most 64 choices per fixture.
    let mut state = 0xD4C1_94FBu32;
    let mut next = || {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        state >> 16
    };
    for _ in 0..96 {
        let n = 1 + next() % 6;
        let size = (next() % 7) as usize;
        let target = next() % (1 << n);
        let masks: Vec<_> = (0..size).map(|_| next() % (1 << n)).collect();
        let costs: Vec<_> = (0..size).map(|_| next() % 7).collect();
        let encode = |x: &u32| format!("{x:0width$b}", width = n as usize);
        let v = json!({"target":encode(&target),
            "library":masks.iter().map(encode).collect::<Vec<_>>(), "costs":costs});
        let r = run(&v).unwrap();
        let feasible: Vec<_> = (0u32..1 << size)
            .filter_map(|s| {
                let mut covered = 0;
                let mut price = 0;
                for i in 0..size {
                    if s & (1 << i) != 0 {
                        covered |= masks[i];
                        price += costs[i];
                    }
                }
                (target & !covered == 0).then_some((price as u64, s.count_ones() as u64))
            })
            .collect();
        if feasible.is_empty() {
            assert_eq!(r["verdict"], "uncovered");
            continue;
        }
        let best = feasible.iter().map(|p| p.0).min().unwrap();
        let smallest = feasible.iter().map(|p| p.1).min().unwrap();
        for (field, truth) in [("price", best), ("entries", smallest)] {
            let lo = r[field]["lower"].as_u64().unwrap();
            let hi = r[field]["upper"].as_u64().unwrap();
            assert!(lo <= truth && truth <= hi, "{v}\n{r}");
        }
        assert_eq!(r["verdict"], "optimal", "{v}\n{r}");
    }
}
