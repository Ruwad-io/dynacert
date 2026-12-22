//! Independent replay and exact checks of both sides of the probe contract.
use dynacert::api;
use rug::{Integer, Rational as Q};
use serde_json::{json, Value};

fn run(v: &Value) -> Result<Value, String> {
    api::call("power_probe", v)
}
fn q(v: &Value) -> Q {
    api::q(v).unwrap()
}
fn request() -> Value {
    serde_json::from_str(include_str!("common/power_probe.json")).unwrap()
}

fn replay(d: &Value) -> Value {
    let r = run(d).unwrap();
    let mut plan = d.clone();
    plan["task"] = json!("plan");
    let p = run(&plan).unwrap();
    assert_eq!(p["verdict"], "planned");
    assert_eq!(p["certificate"], r["certificate"]);
    assert_eq!(p["length"], r["length"]);
    let mut check = d.clone();
    check["task"] = json!("check");
    check["certificate"] = r["certificate"].clone();
    assert_eq!(r, run(&check).unwrap());
    assert_eq!(r["verdict"], "separated");
    assert!(q(&r["guaranteed_gap"]) >= Q::from((1, 160000)));
    r
}

#[test]
fn infinite_class_and_unspecified_middle_entry() {
    let d = request();
    let r = replay(&d);
    let bounds = r["bounds"].as_array().unwrap();
    assert_eq!(bounds.len(), 42);
    assert_eq!(bounds.last().unwrap()["exponent"], json!({"at_least":68}));
    assert_eq!(r["certificate"]["orientation"], -1);
    let centre = Q::from((7, 4112));
    let margin = Q::from((1, 160000));
    for v in bounds {
        let n = v["exponent"].as_u64().unwrap_or(68);
        assert_ne!(n, 30);
        let b = &v["probability"];
        if [26, 29, 32].contains(&n) {
            assert!(q(&b["lower"]) >= centre.clone() + &margin);
        } else {
            assert!(q(&b["upper"]) <= centre.clone() - &margin);
        }
    }
    for n in [26, 28, 68, 256, 1024] {
        let b = run(&json!({"task":"value","certificate":r["certificate"],"exponent":n})).unwrap();
        let p = &b["probability"];
        assert!(q(&p["lower"]) <= q(&p["upper"]));
        if n == 26 {
            assert!(q(&p["lower"]) > centre);
        } else {
            assert!(q(&p["upper"]) < centre);
        }
    }
}

#[test]
fn positive_and_negative_against_a_plan_not_from_the_filter() {
    let mut v = json!({"task":"check","certificate":{"orientation":1,"stages":[]},"labels":[-1]});
    let r = run(&v).unwrap();
    assert_eq!(r["length"], "1");
    assert_eq!(r["verdict"], "separated");
    assert_eq!(r["bounds"][0]["probability"], json!({"lower":"0","upper":"0"}));
    v["labels"] = json!([1]);
    assert_eq!(run(&v).unwrap()["verdict"], "unknown");
    v["certificate"]["orientation"] = json!(-1);
    assert_eq!(run(&v).unwrap()["verdict"], "separated");
}

#[test]
fn all_requested_signs_and_sparse_long_words() {
    replay(&json!({"task":"learn","labels":[-1,1,-1,1,1,-1,1,1,1,1,1,1,1,-1,1,1,-1]}));
    for high in [80, 256] {
        let mut labels = vec![0; high - 25];
        labels[0] = 1;
        labels[high - 26] = -1;
        let r = replay(&json!({"task":"learn","labels":labels}));
        let len = r["length"].as_str().unwrap().parse::<Integer>().unwrap();
        assert!(len > Integer::from(1) << high as u32 && len < Integer::from(77) << high as u32);
        assert_eq!(r["bounds"].as_array().unwrap().len(), 2);
    }
}

fn table() -> Value {
    json!({"task":"product","prior":["1/3","2/3"],"letters":[[["1/3","2/3"],["1/2","1/2"]],[[0,1],[1,0]]],
        "accepting":[0],"modulus":17,"start":5,"stages":[[0,2],[8,43],[15,"42"],[17,1],[4,21]]})
}

#[test]
fn arbitrary_stochastic_actions_noncommutative_and_exact() {
    let v = table();
    let r = run(&v).unwrap();
    let mut state = 5;
    let mut probability = Q::from((1, 3));
    let mut counts = [0u32, 0];
    for (a, l) in [(0, 2), (8, 43), (15, 42), (17, 1), (4, 21)] {
        for _ in 0..l {
            counts[usize::from(state < a)] += 1;
            probability = if state < a { Q::from(1) - probability } else { Q::from((1, 2)) - probability / 6 };
            state = (state + 17 - a) % 17;
        }
    }
    assert_eq!(r["end"], state);
    assert_eq!(r["counts"], json!([counts[0].to_string(), counts[1].to_string()]));
    let lo = q(&r["probability"]["lower"]);
    let hi = q(&r["probability"]["upper"]);
    assert!(lo <= probability && probability <= hi);
    assert!(hi - lo < Q::from(1) >> 64u32);
    let mut empty = v.clone();
    empty["stages"] = json!([]);
    assert_eq!(run(&empty).unwrap()["probability"], json!({"lower":"1/3","upper":"1/3"}));
}

#[test]
fn astronomic_product_of_permutations() {
    let length = (Integer::from(1) << 1600u32) + 1u32;
    let d = json!({"task":"product","prior":[0,1],"letters":[[[1,0],[0,1]],[[0,1],[1,0]]],
        "accepting":[0],"modulus":999999937,"start":0,"stages":[[73891339,length.to_string()]]});
    let result = run(&d).unwrap();
    let ones = (length * 73891339u32 + 999999936u32) / 999999937u32;
    assert_eq!(result["counts"][1], ones.to_string());
    let sign = if ones.is_odd() { "1" } else { "0" };
    assert_eq!(result["probability"], json!({"lower":sign,"upper":sign}));
}

#[test]
fn malformed_or_unbounded_work_is_refused() {
    for bad in [json!([2]), json!([]), json!([true]), json!([-1.0])] {
        let mut v = request();
        v["labels"] = bad;
        assert!(run(&v).is_err());
    }
    let mut v = json!({"task":"check","labels":[1],"certificate":{"stages":[],"orientation":1}});
    for bad in [
        json!([[40001, 1]]),
        json!([[1, -1]]),
        json!([[1, "001"], [-1, 4]]),
        json!([[1, "1000000000000000000000000"]]),
        json!([[0, "1".repeat(9000)]]),
    ] {
        v["certificate"]["stages"] = bad;
        assert!(run(&v).is_err());
    }
    for (key, bad) in [
        ("modulus", json!(0)),
        ("start", json!(17)),
        ("prior", json!([0, 2])),
        ("accepting", json!([0, 0])),
        ("letters", json!([[[0, 1], [1, 0]]])),
    ] {
        let mut v = table();
        v[key] = bad;
        assert!(run(&v).is_err());
    }
}
