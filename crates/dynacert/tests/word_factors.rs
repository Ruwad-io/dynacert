use dynacert::api::call;
use serde_json::json;
use std::collections::BTreeSet;

#[test]
fn factors_can_improve_on_doubling() {
    let word = "0000001000011000101000111001001011001101001111010101110110111111";
    let r = call("word_factors", &json!({"word":word,"max_rules":8})).unwrap();
    assert_eq!(
        r,
        json!({"verdict":"proved","length":64,"window":9,"distinct_factors":56,
            "allowance":22,"factor_deficit":0,"grammar_lower_bound":9,"counterexample_rules":null})
    );
}

#[test]
fn distinguish_unknown_and_refuted() {
    let mut d = json!({"word":"01010101","max_rules":5});
    let r = call("word_factors", &d).unwrap();
    assert_eq!(
        r,
        json!({"verdict":"not concluded","length":8,"window":5,"distinct_factors":2,
            "allowance":4,"factor_deficit":2,"grammar_lower_bound":5,"counterexample_rules":null})
    );
    d["grammar"] = json!(["0", "1", [0, 1], [2, 2], [3, 3]]);
    let r = call("word_factors", &d).unwrap();
    assert_eq!(r["verdict"], "false");
    assert_eq!(r["counterexample_rules"], 5);
}

#[test]
fn grammar_replay_rejects_cycles_truncation_and_excess() {
    for grammar in [
        json!([]),
        json!(["0", [0, 1]]),
        json!(["0", "1", [1, 0]]),
        json!(["0", "1", [0, 1]]),
        json!(["0", "1", [0, 1], [2, 2], [3, 3]]),
        json!(["0", "1", [0, 1], [2, 3], [2, 2]]),
        json!(["0", "1", [0, 1], [2, "2"]]),
    ] {
        assert!(call("word_factors", &json!({"word":"0101","max_rules":7,"grammar":grammar})).is_err());
    }
    let mut grammar = vec![json!("0")];
    for j in 0..200 {
        grammar.push(json!([j, j]));
    }
    assert!(call("word_factors", &json!({"word":"00","max_rules":201,"grammar":grammar})).is_err());
}

#[test]
fn refuse_malformed_claims() {
    for d in [
        json!({"word":"0","max_rules":0}),
        json!({"word":"01a01","max_rules":4}),
        json!({"word":"01","max_rules":-1}),
        json!({"word":"01","max_rules":1.5}),
        json!({"word":"01","max_rules":3,"window":0}),
        json!({"word":"01","max_rules":2,"grammar":["0","1",[0,1]]}),
        json!({"word":"01"}),
        json!({"max_rules":3}),
    ] {
        assert!(call("word_factors", &d).is_err());
    }
}

#[test]
fn exhaustive_small_words_include_overlapping_windows() {
    for n in 2_usize..=10 {
        for value in 0..1_usize << n {
            let word = format!("{value:0n$b}");
            let mut l = 1_usize;
            while 1_usize << l < n {
                l += 1;
            }
            let mut r = 1_usize;
            while r * r < l {
                r += 1;
            }
            let k = l + r;
            let mut factors = BTreeSet::new();
            for i in k..=n {
                factors.insert(&word[i - k..i]);
            }
            let answer = call("word_factors", &json!({"word":word,"max_rules":0})).unwrap();
            assert_eq!(answer["window"], k);
            assert_eq!(answer["distinct_factors"], factors.len());
            assert_eq!(answer["factor_deficit"], (n - n.div_ceil(r)).saturating_sub(factors.len()));
            assert_eq!(answer["verdict"], "proved");
        }
    }
}
