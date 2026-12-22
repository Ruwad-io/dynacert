//! Public-API regressions for equation-only discovery, transfer and rejection.
use dynacert::api::call;
use serde_json::{json, Value};

fn run(v: &Value) -> Value {
    call("invariant_lemma", v).unwrap()
}
fn reject(v: &Value) {
    assert!(call("invariant_lemma", v).is_err(), "{v}")
}
fn solve(v: &Value, want: &str) -> Value {
    let got = run(v);
    assert_eq!(got["verdict"], want, "{v} -> {got}");
    if want != "inconclusive" {
        let mut d = v.clone();
        d.as_object_mut().unwrap().remove("library");
        d["task"] = json!("verify");
        d["certificate"] = got["certificate"].clone();
        let checked = run(&d);
        for k in ["verdict", "certificate", "replay"] {
            assert_eq!(got[k], checked[k]);
        }
    }
    got
}
fn mixing() -> Value {
    json!({"task":"learn","modes":[[[1,"3/8","1/8"],[1,"1/8","3/8"]]],"goal":[2,-1,0]})
}

#[test]
fn learns_from_equations_and_transfers_across_alphabets_and_goals() {
    let mut d = mixing();
    let r = run(&d);
    assert_eq!(r["rank"], 2);
    let lem = &r["lemma"];
    assert_eq!(
        lem,
        &json!({
            "shape":"wedge","first":["2","-1","0"],"second":["1","-3/8","-1/8"],
            "lower":["0","0","0"],"upper":["4/5","0","0"]
        })
    );
    d["task"] = json!("solve");
    d["initial"] = json!([2, 1]);
    let cold = solve(&d, "safe");
    assert_eq!(cold["source"], "discovery");
    d["library"] = json!([lem]);
    d["modes"] = json!([[[1, "1/4", "1/4"], [1, "1/4", "1/4"]], [[1, "7/16", "1/16"], [1, "1/16", "7/16"]]]);
    for x in [json!([0, 4]), json!([1, 3]), json!([2, 2]), json!([2, 1])] {
        d["initial"] = x;
        let s = solve(&d, "safe");
        assert_eq!(s["source"]["library"], 0);
        assert_eq!(s["search"]["intervals"], 0);
        assert_eq!(s["certificate"]["lemma"], *lem);
    }
    d["goal"] = json!([4, -1, -1]);
    assert_eq!(solve(&d, "safe")["source"]["library"], 0);
    d["goal"] = json!([2, -1, 0]);
    d["modes"] = json!([[[1, "1/8", "3/8"], [1, "3/8", "1/8"]]]);
    d["initial"] = json!([1, 3]);
    assert_eq!(solve(&d, "violated")["certificate"]["word"], json!([0]));
    d.as_object_mut().unwrap().remove("library");
    d["task"] = json!("verify");
    d["certificate"] = json!({"lemma":lem});
    reject(&d);
}

#[test]
fn line_zero_and_hidden_coordinates() {
    let mut d = json!({"task":"solve","initial":[0,3],"goal":[0,0,0],"modes":[[[0,1,1],[2,1,3]]]});
    solve(&d, "safe");
    d["goal"] = json!([-1, 0, 0]);
    assert_eq!(solve(&d, "violated")["certificate"]["word"], json!([]));
    d["goal"] = json!([0, 1, 0]);
    d["modes"] = json!([[[0, -2, 0], [1, 1, 3]]]);
    assert_eq!(solve(&d, "safe")["certificate"]["lemma"]["shape"], "kernel");
    d["initial"] = json!([1, 0]);
    solve(&d, "violated");
    d["modes"] = json!([[[0, 2, 0], [1, 1, 3]]]);
    assert_eq!(solve(&d, "safe")["certificate"]["lemma"]["shape"], "halfspace");
    d["modes"] = json!([[[0, 0, 1], [0, 0, 0]]]);
    solve(&d, "safe");
}

#[test]
fn lineality_origin_and_reversed_directions() {
    let mut d = json!({"task":"solve","initial":[1,1],"goal":[0,1,0],
        "modes":[[[0,0,1],[0,-1,2]],[[0,2,-1],[0,1,0]]]});
    let r = solve(&d, "safe");
    let l = &r["certificate"]["lemma"];
    assert_eq!(l["lower"], json!(["1/2", "0", "0"]));
    assert_eq!(l["lower"], l["upper"]);
    // The negative ray satisfies both slanted equalities. Its sum is negative.
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    d["initial"] = json!([-1, -1]);
    reject(&d);
    d.as_object_mut().unwrap().remove("certificate");
    d["task"] = json!("solve");
    d["initial"] = json!([0, 0]);
    d["modes"] = json!([[[0, 0, 1], [0, -1, 0]]]);
    assert_eq!(solve(&d, "safe")["certificate"]["lemma"]["shape"], "apex");
    d["initial"] = json!([1, 0]);
    assert_eq!(solve(&d, "violated")["certificate"]["word"], json!([0, 0]));
    d["modes"] = json!([[[0, 0, 1], [0, 1, 0]], [[0, 2, -1], [0, -1, 2]]]);
    d["initial"] = json!([1, 1]);
    solve(&d, "safe");
    d["initial"] = json!([1, 2]);
    solve(&d, "violated");
}

#[test]
fn irrational_endpoints_pell_neighbours() {
    let mut d = json!({"task":"solve","initial":[1,0],"goal":[0,1,0],
        "modes":[[[0,"3/64","2/64"],[0,"4/64","3/64"]],[[0,"3/64","-2/64"],[0,"-4/64","3/64"]]]});
    let r = solve(&d, "safe");
    let lem = &r["certificate"]["lemma"];
    assert_ne!(lem["lower"][1], "0");
    assert_ne!(lem["upper"][1], "0");
    let (mut b, mut a) = (1i64, 1i64);
    for _ in 0..28 {
        for y in [b, -b] {
            d["initial"] = json!([a, y]);
            let ok = i128::from(y).pow(2) < 2 * i128::from(a).pow(2);
            solve(&d, if ok { "safe" } else { "violated" });
        }
        (b, a) = (b + 2 * a, b + a);
    }
    d["task"] = json!("verify");
    d["initial"] = json!([1, 0]);
    d["certificate"] = json!({"lemma":lem});
    d["certificate"]["lemma"]["lower"][2] = json!("-1");
    reject(&d);
}

#[test]
fn exhaustion_does_not_unroll_the_first_counterexample() {
    let mut d = json!({"task":"solve","modes":[[["-1/1099511627776",1]]],"goal":[0,1],"initial":[1]});
    let s = solve(&d, "violated");
    assert_eq!(s["certificate"], json!({"exhaustion":true}));
    d["modes"] = json!([[[1, 1]]]);
    solve(&d, "safe");
    d["task"] = json!("verify");
    d["certificate"] = s["certificate"].clone();
    reject(&d);
    d["modes"] = json!([[[0, 1]]]);
    reject(&d);
}

#[test]
fn above_rank_only_an_actual_word_can_refute() {
    let mut d = json!({"task":"solve","initial":[1,1,1],"goal":[0,1,0,0],
        "modes":[[[0,0,1,0],[0,0,0,1],[0,1,0,0]]]});
    solve(&d, "inconclusive");
    d["initial"] = json!([1, 1, -1]);
    assert_eq!(solve(&d, "violated")["certificate"]["word"], json!([0, 0]));
    d["task"] = json!("verify");
    d["certificate"] = json!({"exhaustion":true});
    reject(&d);
    d["certificate"] = json!({"word":[0,0,1]});
    reject(&d);
}

#[test]
fn no_free_assumptions_or_rounded_contacts() {
    let mut d = mixing();
    let r = run(&d);
    d["lemma"] = r["lemma"].clone();
    d["task"] = json!("check");
    assert_eq!(run(&d)["verdict"], "sufficient");
    d["lemma"]["upper"][0] =
        json!("80000000000000000000000000000000000000001/100000000000000000000000000000000000000000");
    reject(&d);
    d["lemma"] = r["lemma"].clone();
    d["lemma"]["second"] = d["lemma"]["first"].clone();
    reject(&d);
    d["lemma"] = r["lemma"].clone();
    d["lemma"]["second"] = json!([0, 1]);
    reject(&d);
    for key in ["modes", "goal", "lemma"] {
        let mut e = d.clone();
        e[key] = Value::Null;
        reject(&e);
    }
    d = mixing();
    d["initial"] = json!([1, 3]);
    reject(&d);
    d["task"] = json!("solve");
    d["goal"][0] = json!(2.0);
    reject(&d);
    d["goal"][0] = json!("1/0");
    reject(&d);
}

#[test]
fn crosscheck_small_matrices_against_integer_words() {
    for a in -2..=2 {
        for b in -2..=2 {
            for c in -2..=2 {
                for e in -2..=2 {
                    let d = json!({"task":"solve","goal":[0,1,0],"initial":[1,2],"modes":[[[0,a,b],[0,c,e]]]});
                    let (mut x, mut y) = (1i128, 2i128);
                    let mut bad = false;
                    for _ in 0..40 {
                        (x, y) = (a * x + b * y, c * x + e * y);
                        bad |= x < 0;
                    }
                    solve(&d, if bad { "violated" } else { "safe" });
                }
            }
        }
    }
}

#[test]
fn positive_slack_free_and_paid_discovery() {
    let mut d = mixing();
    let lemma = run(&d)["lemma"].clone();
    d["task"] = json!("solve");
    d["initial"] = json!([1, 3]);
    d["goal"] = json!(["17/8", -1, 0]);
    let cold = solve(&d, "safe");
    assert_eq!(cold["source"], "strengthening");
    d["library"] = json!([lemma]);
    assert_eq!(solve(&d, "safe")["source"]["library"], 0);
    // Less source is admissible. A positive drift in the sum is not.
    d["modes"][0][0][0] = json!("7/8");
    assert_eq!(solve(&d, "safe")["source"]["library"], 0);
    d["modes"][0][0][0] = json!("9/8");
    solve(&d, "violated");
    d = mixing();
    d["task"] = json!("solve");
    d["initial"] = json!(["21/10", 1]);
    d["goal"] = json!(["17/8", -1, 0]);
    // The stronger predicate is false already at the empty word,
    // yet the requested bound holds. Exhaustion would be unsound.
    solve(&d, "inconclusive");
    d["task"] = json!("verify");
    d["certificate"] = json!({"exhaustion":true});
    reject(&d);
}

#[test]
fn proof_export_shares_the_rule_and_checks_its_inputs() {
    let mut m = mixing();
    let lemma = run(&m)["lemma"].clone();
    m["task"] = json!("verify");
    m["certificate"] = json!({"lemma":lemma});
    m["initial"] = json!([1, 3]);
    let mut s = m.clone();
    s["initial"] = json!([0, 4]);
    s["modes"] = json!([[[1, "1/4", "1/4"], [1, "1/4", "1/4"]]]);
    let mut word = m.clone();
    word["initial"] = json!([3, 3]);
    word["certificate"] = json!({"word":[]});
    let mut d = json!({"task":"lean","proofs":[m,s,word]});
    let export = run(&d);
    assert_eq!(export["verdict"], "source");
    assert_eq!(export["distinct_lemmas"], 1);
    assert_eq!(export["distinct_preservations"], 2);
    assert_eq!(export["distinct_implications"], 1);
    let code = export["lean"].as_str().unwrap();
    assert_eq!(code.matches("theorem transfer0 ").count(), 1);
    assert_eq!(code.matches("(transfer0 step").count(), 2);
    assert!(!code.contains("sorry"));
    assert!(!code.contains("native_decide"));
    d["proofs"][1]["initial"] = json!([3, 0]);
    reject(&d);
}

#[test]
fn export_can_mix_quadratic_fields() {
    let mut d = json!({"task":"solve","goal":[0,1,0],"initial":[1,0],
        "modes":[[[0,"3/8","2/8"],[0,"4/8","3/8"]],[[0,"5/16","-1/8"],[0,"-11/32","3/16"]]]});
    let s = solve(&d, "safe");
    d["task"] = json!("verify");
    d["certificate"] = s["certificate"].clone();
    let src = run(&json!({"task":"lean","proofs":[d]}));
    assert!(src["lean"].as_str().unwrap().contains("(root4 "));
    let late = json!({"task":"verify","modes":[[["-1/1099511627776",1]]],"goal":[0,1],"initial":[1],
        "certificate":{"exhaustion":true}});
    reject(&json!({"task":"lean","proofs":[late]}));
}

#[test]
fn explicit_session_memory_and_ablation() {
    let seed = json!({"initial":[1,3],"goal":[2,-1,0],"modes":[[[1,"3/8","1/8"],[1,"1/8","3/8"]]]});
    let changed = json!({"initial":[0,4],"goal":[2,-1,0],"modes":[[[1,"1/4","1/4"],[1,"1/4","1/4"]]]});
    let mut other = seed.clone();
    other["initial"] = json!([2, 1]);
    let cases = json!([seed, other, changed, seed]);
    for (policy, used) in [
        ("fresh", [false, false, false]),
        ("exact", [false, false, true]),
        ("first", [true, true, true]),
        ("equations", [true, false, true]),
        ("ablated", [false, false, false]),
        ("rolling", [true, true, true]),
    ] {
        let r = run(&json!({"task":"stream","policy":policy,"cases":cases}));
        for (i, u) in used.iter().enumerate() {
            let v = &r["answers"][i + 1];
            assert_eq!(v["verdict"], "safe");
            assert_eq!(v.get("origin").is_some(), *u);
            if *u {
                assert_eq!(v["origin"], 0)
            }
        }
    }
    reject(
        &json!({"task":"stream","policy":"exact","cases":[{"initial":[0],"goal":[0,1],"modes":[[[0,1]]],"answer":"safe"}]}),
    );
    let sig = |q: &Value| run(&json!({"task":"signature","case":q}));
    assert_ne!(sig(&seed), sig(&changed));
    let mut twin = seed.clone();
    twin["goal"] = json!([4, -2, 0]);
    twin["modes"] = json!([seed["modes"][0], seed["modes"][0]]);
    assert_eq!(sig(&seed), sig(&twin));
}

#[test]
fn paired_trace_prices_the_origin_and_replays_both_policies() {
    let c = json!({"modes":[[[1,"3/8","1/8"],[1,"1/8","3/8"]]],"goal":[2,-1,0],"initial":[1,3]});
    let cases = json!([c, c, c]);
    let policy = |p: &str, t: Value| {
        let v = run(&json!({"task":"stream","policy":p,"cases":cases}));
        json!({"policy":p,"answers":v["answers"],"cumulative":t})
    };
    let mut d = json!({"task":"compare","cases":cases,"budgets":[0,3,7],
        "before":policy("fresh",json!([[1,3,9],[1,5,7]])),
        "after":policy("first",json!([[1,4,6],[1,3,5]]))});
    let answer = run(&d);
    assert_eq!(answer["permanent_thresholds"], json!([4, 0]));
    let r = &answer["scores"][1];
    assert_eq!(r["gained"], json!([[1, 1]]));
    assert_eq!(r["lost"], json!([[1, 1]]));
    assert_eq!(r["wins"], 1);
    assert_eq!(r["losses"], 1);
    assert_eq!(answer["scores"][2]["gained"], json!([[2, 1]]));
    let mut malformed = d.clone();
    malformed["before"]["cumulative"][0][2] = json!(2);
    reject(&malformed);
    malformed = d.clone();
    malformed["after"]["cumulative"] = json!([[0, 1, 2]]);
    reject(&malformed);
    d["after"]["answers"][1]["origin"] = json!(2);
    reject(&d);
}
