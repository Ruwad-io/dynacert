use dynacert::api;
use serde_json::{json, Value};

fn run(d: &Value) -> Result<Value, String> {
    api::call("local_repair", d)
}

fn replay(mut x: Value, verdict: &str) -> Value {
    let a = run(&x).unwrap();
    assert_eq!(a["verdict"], verdict, "{a}");
    x["certificate"] = a["certificate"].clone();
    assert_eq!(run(&x).unwrap(), a);
    a
}

fn triangle() -> Value {
    json!({"factor":1, "bags":[
        {"variables":[],"loss":[1]},
        {"variables":[1,2],"defect":[1,0,0,1]},
        {"variables":[2,3],"defect":[1,0,0,1]},
        {"variables":[3,1],"defect":[1,0,0,1]}
    ]})
}

#[test]
fn pairwise_laws_can_differ_from_any_joint_law() {
    let mut x = triangle();
    let a = replay(x.clone(), "false");
    assert_eq!(a["slack"], "-1");
    assert_eq!(a["certificate"]["laws"][1], json!(["0", "1/2", "1/2", "0"]));
    x["bags"].as_array_mut().unwrap().push(json!({"variables":[3,2,1],"loss":[0,0,0,0,0,0,0,0]}));
    let proof = replay(x.clone(), "proved");
    assert_eq!(proof["slack"], "0");
    x["factor"] = json!("2/3");
    let neg = replay(x.clone(), "false");
    assert_eq!(neg["slack"], "-1/3");
    x["certificate"] = proof["certificate"].clone();
    assert!(run(&x).is_err());
}

fn twins(m: usize, k: u32) -> Value {
    let mut bags = vec![
        json!({"variables":[0],"defect":[0,1]}),
        json!({"variables":[1],"defect":[0,1]}),
        json!({"variables":[2*m],"loss":[0,1]}),
    ];
    // Each copy is a separate constraint. The last layer has only one bit.
    for i in 2..=2 * m {
        let a = i / 2 * 2 - 2;
        bags.push(json!({"variables":[a,i,a+1],"defect":[0,1,1,0,1,0,0,1]}));
    }
    for mask in 1usize..(1 << (2 * m + 1)) {
        if mask.count_ones() == k {
            let vars: Vec<_> = (0..=2 * m).filter(|i| mask & (1 << i) != 0).collect();
            bags.push(json!({"variables":vars,"loss":vec![0;1<<k]}));
        }
    }
    json!({"factor":1,"bags":bags})
}

#[test]
fn sharp_three_and_four_register_inequalities() {
    for m in 1..=4 {
        for k in 3..=4 {
            let mut x = twins(m, k);
            let optimum = if k == 3 { 1 << ((m - 1) / 2) } else { 1 };
            x["factor"] = json!(optimum);
            let proof = replay(x.clone(), "proved");
            assert_eq!(proof["slack"], "0");
            x["factor"] = json!(format!("{}/2", 2 * optimum - 1));
            replay(x, "false");
        }
    }
}

#[test]
fn one_bag_and_empty_intersection() {
    let mut x = json!({"factor":"5/7","bags":[{"variables":[],"loss":[2],"defect":["14/5"]}]});
    assert_eq!(replay(x.clone(), "proved")["links"], 0);
    x["bags"][0]["loss"][0] = json!("7/3");
    assert_eq!(replay(x, "false")["slack"], "-1/3");
    let x = json!({"factor":1,"bags":[{"variables":[0],"defect":[3,3]},{"variables":[9],"loss":[1,2]}]});
    let ans = replay(x, "proved");
    assert_eq!(ans["slack"], "1");
    assert_eq!(ans["links"], 1);
}

#[test]
fn full_intersection_uses_more_than_one_bit_marginals() {
    let mut x = json!({"factor":1,"bags":[
        {"variables":[9,5],"loss":[1,0,0,1]},
        {"variables":[5,9],"defect":[1,0,0,1]}]});
    replay(x.clone(), "proved");
    // All singletons agree. The common two-bit law fails.
    x["certificate"] = json!({"laws":[["1/2",0,0,"1/2"],[0,"1/2","1/2",0]]});
    assert!(run(&x).is_err());
    // Distinct positions of the same variable in the two bags.
    x["bags"][0]["loss"] = json!([0, "6/13", 0, 0]);
    x["bags"][1]["defect"] = json!([0, 0, "6/13", 0]);
    x.as_object_mut().unwrap().remove("certificate");
    replay(x.clone(), "proved");
    x["bags"][1]["defect"] = json!([0, "6/13", 0, 0]);
    assert_eq!(replay(x, "false")["slack"], "-6/13");
}

#[test]
fn discounts_and_tampering() {
    let huge = "1".to_string() + &"0".repeat(420);
    let mut x = json!({"factor":"1/4","bags":[
        {"variables":[0],"loss":[0,format!("1/{huge}")]},
        {"variables":[0],"defect":[0,format!("4/{huge}")]}]});
    let a = replay(x.clone(), "proved");
    x["certificate"] = a["certificate"].clone();
    x["certificate"]["transfers"][1] = json!(0);
    assert!(run(&x).is_err());
    let mut x = triangle();
    let ok = run(&x).unwrap()["certificate"].clone();
    for row in [json!([0, "1/2", "1/2", "1/4"]), json!([0, 0, 1, 0]), json!([-1, 1, 1, 0]), json!([1])] {
        x["certificate"] = ok.clone();
        x["certificate"]["laws"][1] = row;
        assert!(run(&x).is_err());
    }
    x["certificate"] = ok;
    x["certificate"]["transfers"] = json!([]);
    assert!(run(&x).is_err());
}

#[test]
fn refuses_malformed_tables() {
    for bag in [
        json!({"variables":[0,0],"loss":[1,1,1,1]}),
        json!({"variables":[0],"defect":[0]}),
        json!({"variables":[],"loss":[-1]}),
        json!({"variables":[5]}),
        json!({"variables":vec![1;usize::BITS as usize],"loss":[]}),
        json!({"variables":[-1],"defect":[0,1]}),
        json!({"variables":[],"defect":[0],"other":1}),
    ] {
        assert!(run(&json!({"factor":1,"bags":[bag]})).is_err());
    }
    for bad in [json!({"bags":[],"factor":1}), json!({"bags":[{"variables":[],"loss":[0]}],"factor":-1})] {
        assert!(run(&bad).is_err());
    }
}
