use dynacert::{api, arith::binom};
use rug::Integer;
use serde_json::{json, Value};

fn run(x: &Value) -> Result<Value, String> {
    api::call("sparse_clock", x)
}

fn replay(mut x: Value) -> Value {
    let ans = run(&x).unwrap();
    x["certificate"] = ans["certificate"].clone();
    assert_eq!(run(&x).unwrap(), ans);
    ans
}

fn row(word: u32, reset: bool) -> Value {
    let positions: Vec<_> = (0..32).filter(|i| (word >> i) & 1 != 0).map(|i| i.to_string()).collect();
    json!({"reset":reset,"positions":positions})
}

// Independent reference: sort normal rows as integers. Insert a moving
// run in each gap using the lowest ones of the next word. No binomials.
fn reference(columns: u32, markers: u32) -> Vec<Value> {
    let mut list = Vec::new();
    let mut prev = 0u32;
    for word in 1u32..1 << columns {
        if word.count_ones() != markers {
            continue;
        }
        if prev != 0 && word & 1 != 0 {
            let mask = (1 << word.trailing_ones()) - 1;
            for gap in (1..=prev.trailing_zeros()).rev() {
                list.push(row((word & !mask) | (mask << gap), true));
            }
        }
        list.push(row(word, false));
        prev = word;
    }
    list
}

#[test]
fn all_times_through_thirteen_columns() {
    for m in 1..=13 {
        let mut max = 0;
        for r in 1..=m {
            let rows = reference(m, r);
            for t in max + 1..=rows.len() {
                let i = rows.len() - t;
                let ans = replay(json!({"columns":m,"remaining":t}));
                assert_eq!(ans["verdict"], "proved");
                assert_eq!(ans["markers"], r);
                assert_eq!(ans["rows"], rows.len().to_string());
                assert_eq!(ans["rank"], i.to_string());
                assert_eq!(ans["certificate"], rows[i]);
                assert_eq!(ans["next"], *rows.get(i + 1).unwrap_or(&Value::Null));
            }
            max = max.max(rows.len());
        }
        let no = replay(json!({"columns":m,"remaining":max+1}));
        assert_eq!(no["verdict"], "false");
        assert_eq!(no["maximum_rows"], max.to_string());
    }
}

#[test]
fn arbitrary_width_and_duration() {
    let m: Integer = Integer::from(1) << 311;
    let t: Integer = Integer::from(1) << 4096;
    let ans = replay(json!({"columns":m.to_string(),"remaining":t.to_string()}));
    assert_eq!(ans["markers"], 14);
    let next = replay(json!({"columns":m.to_string(),"remaining":(t-1u32).to_string()}));
    assert_eq!(ans["next"], next["certificate"]);
}

#[test]
#[cfg(target_pointer_width = "64")]
fn wide_binomial_indices_do_not_wrap() {
    let n: usize = (1 << 32) + 10;
    let expected = (Integer::from(n) * (n - 1)) / 2u32;
    assert_eq!(binom(n, 2), expected);
    assert_eq!(binom(n, n - 2), expected);
    assert_eq!(binom(10, n), 0);
    assert_eq!(binom(n, n), 1);
}

#[test]
fn refuse_malformed_unreachable_or_nonminimal_rows() {
    for input in [
        json!({"columns":0,"remaining":1}),
        json!({"columns":1,"remaining":0}),
        json!({"columns":5,"remaining":"-1"}),
        json!({"columns":"1 1","remaining":2}),
        json!({"columns":5,"remaining":10,"hint":1}),
        json!({"columns":5,"remaining":1,"certificate":{"positions":[3,4],"reset":false}}),
        json!({"columns":5,"remaining":2,"certificate":{"positions":[5],"reset":false}}),
        json!({"columns":5,"remaining":10,"certificate":{"positions":[1,3],"reset":false}}),
        json!({"columns":5,"remaining":10,"certificate":{"positions":[1,1],"reset":true}}),
        json!({"columns":5,"remaining":10,"certificate":{"positions":[3,1],"reset":true}}),
        json!({"columns":5,"remaining":10,"certificate":{"positions":[1,2],"reset":true}}),
        json!({"columns":5,"remaining":9,"certificate":{"positions":[0,3],"reset":true}}),
        json!({"columns":5,"remaining":10,"certificate":{"peak":2}}),
        json!({"columns":5,"remaining":14,"certificate":{"peak":1}}),
    ] {
        assert!(run(&input).is_err(), "{input}");
    }
}
