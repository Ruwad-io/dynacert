use dynacert::api;
use serde_json::{json, Value};

fn call(data: &Value) -> Result<Value, String> {
    api::call("proof_balance", data)
}

fn rule(conclusion: usize, premises: &[usize], cost: Value) -> Value {
    json!({"conclusion":conclusion, "premises":premises, "cost":cost})
}

fn example() -> Value {
    json!({"penalties":[9,20,20], "demand":[0,0,"3/2"], "budget":"7/4",
        "rules":[rule(0,&[],json!("1/3")), rule(1,&[0,0],json!("1/6")),
                 rule(2,&[1,0],json!(0)),rule(0,&[2],json!(0))]})
}

#[test]
fn rational_prices_and_repeated_premises() {
    assert!(api::COMMANDS.contains(&"proof_balance"));
    let mut d = example();
    let out = call(&d).unwrap();
    assert_eq!(out["verdict"], "proved");
    assert_eq!(out["minimum"], "7/4");
    assert_eq!(out["certificate"]["potential"], json!(["1/3", "5/6", "7/6"]));
    assert_eq!(out["rule_mass"], json!(["9/2", "3/2", "3/2", "0"]));
    assert_eq!(out["unproved_mass"], json!(["0", "0", "0"]));
    d["certificate"] = out["certificate"].clone();
    assert_eq!(out, call(&d).unwrap());
    d["budget"] = json!("17499999999999999999/10000000000000000000");
    assert_eq!(call(&d).unwrap()["verdict"], "false");
}

#[test]
fn cycles_do_not_generate_free_supply() {
    let mut d = json!({"penalties":[4,8],"demand":[1,2],"rules":[rule(0,&[1],json!(0)),rule(1,&[0],json!(0))]});
    let out = call(&d).unwrap();
    assert_eq!(out["verdict"], "false");
    assert_eq!(out["minimum"], "12");
    assert_eq!(out["unproved_mass"], json!(["3", "0"]));
    d["certificate"] = out["certificate"].clone();
    assert_eq!(call(&d).unwrap(), out);
    // Both rules are tight. A cycle cannot replace the grounded witness.
    d["certificate"]["choice"] = json!([0, 1]);
    assert!(call(&d).is_err());
    d["certificate"]["potential"] = json!([0, 0]);
    assert!(call(&d).is_err());
}

#[test]
fn equal_cost_alternatives_and_a_paid_leaf() {
    let mut d = json!({"penalties":[1,3], "demand":[0,1],"rules":
        [rule(0,&[],json!(1)),rule(1,&[0],json!("1/2"))]});
    let out = call(&d).unwrap();
    assert_eq!(out["minimum"], "3/2");
    assert_eq!(out["unproved_mass"], json!(["1", "0"]));
    let mut witness = out["certificate"].clone();
    witness["choice"][0] = json!(0);
    d["certificate"] = witness;
    let alternative = call(&d).unwrap();
    assert_eq!(alternative["minimum"], out["minimum"]);
    assert_eq!(alternative["rule_mass"], json!(["1", "1"]));
    assert_eq!(alternative["unproved_mass"], json!(["0", "0"]));
    // The unused axiom now gives a strict improvement, invalidating the old bound.
    d["certificate"] = out["certificate"].clone();
    d["rules"][0]["cost"] = json!("2/3");
    assert!(call(&d).is_err());
}

#[test]
fn exact_large_counts_without_expansion() {
    let mut rules = vec![rule(0, &[], json!(0))];
    for i in 1..=150 {
        rules.push(rule(i, &[i - 1, i - 1], json!(0)));
    }
    let mut demand = vec![0; 151];
    demand[150] = 1;
    let d = json!({"penalties":vec![1;151],"demand":demand,"rules":rules});
    let out = call(&d).unwrap();
    assert_eq!(out["verdict"], "proved");
    assert_eq!(out["minimum"], "0");
    assert_eq!(out["rule_mass"][0], "1427247692705959881058285969449495136382746624");
}

#[test]
fn malformed_data_and_false_certificates_are_refused() {
    let base = example();
    let certificate = call(&base).unwrap()["certificate"].clone();
    for (key, bad) in [
        ("budget", json!(-1)),
        ("budget", json!(0.1)),
        ("budget", json!("1/0")),
        ("rules", json!([rule(3, &[], json!(1))])),
        ("rules", json!([rule(2, &[3], json!(1))])),
        ("rules", json!([rule(2, &[], json!(-1))])),
        ("rules", json!([{"conclusion":2,"cost":0}])),
        ("penalties", json!([])),
        ("demand", json!([0, 1])),
        ("demand", json!([-1, 1, 1])),
        ("certificate", Value::Null),
        ("extra", json!(0)),
    ] {
        let mut d = base.clone();
        d[key] = bad;
        assert!(call(&d).is_err(), "{d}");
    }
    for (key, bad) in [
        ("potential", json!(["1/3", "1/2", "7/6"])),
        ("order", json!([0, 0, 2])),
        ("order", json!([2, 0, 1])),
        ("order", json!([0, 1, 3])),
        ("choice", json!([0, 1, 4])),
        ("choice", json!([0, 1, null])),
        ("choice", json!([0, 0, 2])),
        ("extra", json!(false)),
    ] {
        let mut d = base.clone();
        d["certificate"] = certificate.clone();
        d["certificate"][key] = bad;
        assert!(call(&d).is_err(), "{d}");
    }
}

#[test]
fn all_two_item_graphs_with_up_to_two_premises() {
    let lists: [&[usize]; 6] = [&[], &[0], &[1], &[0, 0], &[0, 1], &[1, 1]];
    for mask in 0..4096_u32 {
        let mut graph = Vec::new();
        let mut rows = Vec::new();
        for i in 0..12 {
            if mask & (1 << i) != 0 {
                let head = i / 6;
                let args = lists[i % 6];
                let w = (i + 1) % 3;
                graph.push((head, args, w));
                rows.push(rule(head, args, json!(w)));
            }
        }
        // A cheapest tree of minimum size has no repeated item on a branch.
        // Compare with two synchronous layers, independently of queue order.
        let mut u = [4, 5];
        for _ in 0..2 {
            let prev = u;
            for &(head, args, w) in &graph {
                u[head] = u[head].min(w + args.iter().map(|&i| prev[i]).sum::<usize>());
            }
        }
        let d = json!({"penalties":[4,5],"demand":[1,2],"rules":rows});
        let out = call(&d).unwrap();
        assert_eq!(out["minimum"], (u[0] + 2 * u[1]).to_string(), "{d}");
        assert_eq!(out["certificate"]["potential"], json!([u[0].to_string(), u[1].to_string()]));
    }
}
