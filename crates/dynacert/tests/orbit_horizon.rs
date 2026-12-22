//! Both directions of the compressed word certificate, checked against
//! direct short-word enumeration and a separate invariant-envelope command.
use dynacert::api;
use rug::Rational as Q;
use serde_json::{json, Value};

fn run(v: &Value) -> Result<Value, String> {
    api::call("orbit_horizon", v)
}
fn replayed(d: &Value) -> Value {
    let mut result = run(d).unwrap();
    let mut replay = d.clone();
    replay["certificate"] = result["certificate"].clone();
    assert_eq!(result["search"]["products"], result["verification"]["products"]);
    result.as_object_mut().unwrap().remove("search").unwrap();
    assert_eq!(result, run(&replay).unwrap());
    result
}
fn decay() -> Value {
    json!({"prior":[1,0,0],"letters":[[["1/2","1/2",0],[0,1,0],[0,0,1]]],
       "tolerance":"1/1000","readouts":[[0,1,0],[-1,2,-3],[7,7,7]]})
}

#[test]
fn exact_finite_horizon_and_equivalent_pointer() {
    let mut d = decay();
    d["horizon"] = json!("5");
    d["tolerance"] = json!(0);
    let r = replayed(&d);
    assert_eq!(r["plan"]["source"], "requested");
    assert_eq!(r["verdict"], "exact");
    assert_eq!(r["answers"][0]["length"], "5");
    assert_eq!(r["answers"][0]["lower"], "31/32");
    assert_eq!(r["answers"][1]["upper"], "61/32");
    assert_eq!(r["verification"]["products"], 23);
    d["certificate"] = r["certificate"].clone();
    // The second leaf can be multiplied by the identity on either side.
    d["certificate"]["blocks"][1]["choices"][1] = json!([1, 0]);
    assert_eq!(run(&d).unwrap()["answers"], r["answers"]);
}

#[test]
fn empty_words_and_no_letters() {
    let mut d = decay();
    d["horizon"] = json!(0);
    let r = replayed(&d);
    assert_eq!(r["verification"]["entries"], 1);
    assert_eq!(r["answers"][1]["lower"], "-1");
    assert_eq!(r["answers"][1]["upper"], "-1");
    assert_eq!(r["answers"][1]["entry"], Value::Null);
    d.as_object_mut().unwrap().remove("horizon");
    d["letters"] = json!([]);
    assert_eq!(replayed(&d)["answers"], r["answers"]);
}

#[test]
fn a_common_table_for_new_priors_and_readouts() {
    let mut d = json!({"prior":[1,0,0],"tolerance":0,"letters":[
        [[0,1,0],[1,0,0],[0,0,1]],[[0,1,0],[0,0,1],[1,0,0]]]});
    let r = replayed(&d);
    assert_eq!(r["reason"], "exact_closure");
    assert_eq!(r["verification"]["entries"], 6);
    assert_eq!(r["answers"], json!([]));
    d["prior"] = json!(["1/6", "1/3", "1/2"]);
    d["readouts"] = json!([[0, 1, 0], [1, 1, 0], [2, 1, -1]]);
    let reference = api::call("orbit_envelope", &d).unwrap();
    d["certificate"] = r["certificate"].clone();
    let checked = run(&d).unwrap();
    assert_eq!(checked["gap"], "0");
    for i in 0..3 {
        assert_eq!(checked["answers"][i]["lower"], reference["answers"][i]["upper"]);
    }
}

#[test]
fn free_and_long_horizons_need_no_word_expansion() {
    let mut d = decay();
    let r = replayed(&d);
    assert_eq!(r["plan"]["source"], "three_state");
    assert_eq!(r["plan"]["target_horizon"], "1485266944");
    assert_eq!(r["reason"], "rounded_closure");
    assert_eq!(r["verdict"], "within_tolerance");
    assert_eq!(r["answers"][0]["upper"], "1");
    assert!(api::q(&r["answers"][0]["lower"]).unwrap() < 1);
    assert!(api::q(&r["gap"]).unwrap() <= Q::from((1, 1000)));
    assert_eq!(r["answers"][2]["width"], "0");
    d["horizon"] = json!("1208925819614629174706176");
    let r = replayed(&d);
    assert_eq!(r["plan"]["source"], "requested");
    assert_eq!(r["reason"], "rounded_closure");
    assert_eq!(r["verification"]["tail_allowance"], "0");
    assert!(r["certificate"]["blocks"].as_array().unwrap().len() < 15);
}

#[test]
fn elementary_contraction_and_reset() {
    let mut d = decay();
    d["letters"][0][2] = json!([0, "1/2", "1/2"]);
    let r = replayed(&d);
    assert_eq!(r["plan"]["contraction"], "1/2");
    assert_eq!(r["plan"]["source"], "contraction");
    assert_eq!(r["plan"]["target_horizon"], "22");
    assert_eq!(r["answers"][0]["upper"], "1");
    let row = json!([0, "1/3", "2/3"]);
    d["letters"] = json!([[row, row, row]]);
    let r = replayed(&d);
    assert_eq!(r["gap"], "0");
    assert_eq!(r["plan"]["target_horizon"], "1");
    assert_eq!(r["answers"][0]["upper"], "1/3");
}

#[test]
fn lost_mass_in_an_omitted_duplicate_still_counts_as_rounding() {
    let d0 = json!([1, 0, 0]);
    let d1 = json!([
        "999999999999999999999999999999/1000000000000000000000000000000",
        "1/1000000000000000000000000000000",
        0
    ]);
    let d = json!({"prior":[0,0,1],"letters":[[d0,d0,d0],[d1,d1,d1]],
                 "tolerance":0,"horizon":1,"readouts":[[0,1,0]]});
    let r = replayed(&d);
    assert_eq!(r["certificate"]["blocks"][0]["choices"], json!([0, 1]));
    assert_eq!(r["verification"]["rounded"], true);
    assert_eq!(r["verdict"], "bounded");
    assert!(api::q(&r["answers"][0]["upper"]).unwrap() >= api::q(&d1[1]).unwrap());
}

#[test]
fn complete_blocks_only_when_the_budget_runs_out() {
    let mut d = decay();
    d["horizon"] = json!(5);
    for (budget, used, lower) in [(0, 0, "1/2"), (3, 0, "1/2"), (4, 4, "3/4"), (12, 4, "3/4"), (22, 13, "15/16")] {
        d["max_products"] = json!(budget);
        let r = replayed(&d);
        assert_eq!(r["verdict"], "bounded");
        assert_eq!(r["reason"], "product_budget");
        assert_eq!(r["verification"]["products"], used);
        assert_eq!(r["verification"]["tail_allowance"], Value::Null);
        assert_eq!(r["answers"][0]["lower"], lower);
        assert_eq!(r["answers"][0]["upper"], "1");
    }
    d["max_products"] = json!(23);
    assert_eq!(replayed(&d)["verdict"], "exact");
    d["max_products"] = json!(0);
    d["horizon"] = json!("9".repeat(512));
    assert_eq!(replayed(&d)["verification"]["products"], 0);
}

#[test]
fn reject_tampered_blocks_and_invalid_inputs() {
    let mut d = decay();
    d["horizon"] = json!(2);
    let r = replayed(&d);
    for (key, bad) in [
        ("length", json!(2)),
        ("parents", json!([1, 1])),
        ("choices", json!([])),
        ("choices", json!([[0, 0], [0, 1]])),
        ("choices", json!([[0, 0], [0, 1], [1, 0]])),
        ("choices", json!([[0, 0], [0, 1], [0, 1]])),
        ("choices", json!([[0, 0], [0, 1], [1, 3]])),
        ("choices", json!([[0, 0], [0, 1], [1, -1]])),
        ("secret", json!(0)),
    ] {
        let mut v = d.clone();
        v["certificate"] = r["certificate"].clone();
        v["certificate"]["blocks"][1][key] = bad;
        assert!(run(&v).is_err());
    }
    let mut v = d.clone();
    v["certificate"] = r["certificate"].clone();
    v["certificate"]["blocks"].as_array_mut().unwrap().pop();
    assert!(run(&v).is_err());
    v["certificate"] = r["certificate"].clone();
    v["letters"][0][0] = json!([1, 0, 0]);
    assert!(run(&v).is_err());
    for (key, bad) in [
        ("horizon", json!(-1)),
        ("horizon", json!("1e3")),
        ("horizon", json!("9".repeat(513))),
        ("tolerance", json!(-1)),
        ("tolerance", json!("3/2")),
        ("tolerance", json!(0.1)),
        ("prior", json!([1, 1, -1])),
        ("prior", json!([0, 0, 0])),
        ("readouts", json!([[1, 0]])),
        ("readouts", json!([[0, 0, "1".repeat(65)]])),
        ("max_products", json!(65537)),
        ("letters", json!(vec![d["letters"][0].clone(); 25])),
        ("letters", json!([[[1], [1], [1]]])),
        ("certificate", json!(null)),
        ("rounded", json!(false)),
    ] {
        let mut v = d.clone();
        v[key] = bad;
        assert!(run(&v).is_err(), "{key}");
    }
}

// Only short words are expanded in this independent reference calculation.
fn expand(blocks: &[Value], k: usize, i: usize, word: &mut Vec<usize>) {
    let p = &blocks[k]["choices"][i];
    if k == 0 {
        if let Some(a) = (p.as_u64().unwrap() as usize).checked_sub(1) {
            word.push(a);
        }
        return;
    }
    for j in 0..2 {
        expand(blocks, blocks[k]["parents"][j].as_u64().unwrap() as usize, p[j].as_u64().unwrap() as usize, word);
    }
}
fn score(d: &Value, word: &[usize], f: &Value) -> Q {
    let mut x = (0..3).map(|j| api::q(&d["prior"][j]).unwrap()).collect::<Vec<_>>();
    for &a in word {
        x = (0..3).map(|j| (0..3).fold(Q::new(), |s, i| s + api::q(&d["letters"][a][i][j]).unwrap() * &x[i])).collect();
    }
    (0..3).fold(Q::new(), |s, j| s + api::q(&f[j]).unwrap() * &x[j])
}
#[test]
fn all_short_words_agree_with_the_bounds_and_the_witness() {
    let mut d = decay();
    d["prior"] = json!(["1/7", "2/7", "4/7"]);
    d["letters"] = json!([
        [["1/3", "1/3", "1/3"], [0, 0, 1], [1, 0, 0]],
        [["2/10000019", 0, "10000017/10000019"], [0, 1, 0], ["1/2", "1/2", 0]]
    ]);
    for h in 0usize..=6 {
        d["horizon"] = json!(h);
        let r = replayed(&d);
        let blocks = r["certificate"]["blocks"].as_array().unwrap();
        for (f, a) in d["readouts"].as_array().unwrap().iter().zip(r["answers"].as_array().unwrap()) {
            let best = (1..1usize << (h + 1))
                .map(|bits| {
                    let word = (0..bits.ilog2()).map(|b| (bits >> b) & 1).collect::<Vec<_>>();
                    score(&d, &word, f)
                })
                .max()
                .unwrap();
            let mut word = vec![];
            if let Some(i) = a["entry"].as_u64() {
                expand(blocks, blocks.len() - 1, i as usize, &mut word);
            }
            assert!(word.len() <= h);
            assert_eq!(a["length"], word.len().to_string());
            assert!(api::q(&a["lower"]).unwrap() <= score(&d, &word, f));
            assert!(best <= api::q(&a["upper"]).unwrap());
            let values = (0..3).map(|i| api::q(&f[i]).unwrap()).collect::<Vec<_>>();
            let span = Q::from(values.iter().max().unwrap() - values.iter().min().unwrap());
            assert!(api::q(&a["width"]).unwrap() <= api::q(&r["gap"]).unwrap() * span);
        }
    }
}
