use dynacert::api::{call, COMMANDS};
use serde_json::{json, Value};

fn checked(value: &Value) -> Value {
    let report = call("shattered_columns", value).unwrap();
    let mut again = value.clone();
    again["certificate"] = report["certificate"].clone();
    assert_eq!(report, call("shattered_columns", &again).unwrap());
    report
}

#[test]
fn dense_family_and_constant_columns() {
    assert!(COMMANDS.contains(&"shattered_columns"));
    let p = json!({"patterns":["---","+--","-+-","++-","--+","--+"],"min_columns":2});
    assert_eq!(
        checked(&p),
        json!({"verdict":"proved","distinct_patterns":5,"distinct_splits":3,
        "count_lower":2,"count_upper":2,"certificate":{"columns":[0,1],"extensions":[0,1,2,3]}})
    );
    let p = json!({"patterns":["--++","++--","--++"],"min_columns":2});
    assert_eq!(
        checked(&p),
        json!({"verdict":"false","distinct_patterns":2,"distinct_splits":1,
        "count_lower":1,"count_upper":1,"certificate":{"columns":[0],"extensions":[0,1]}})
    );
    let p = json!({"patterns":["+++"],"min_columns":0});
    assert_eq!(
        checked(&p),
        json!({"verdict":"proved","distinct_patterns":1,"distinct_splits":0,
        "count_lower":0,"count_upper":0,"certificate":{"columns":[],"extensions":[0]}})
    );
    let r = checked(&json!({"patterns":["+".repeat(2001),"-".repeat(2001)],"min_columns":u64::MAX}));
    assert_eq!(r["count_upper"], 1);
    assert_eq!(r["verdict"], "false");
}

#[test]
fn shifts_can_miss_a_larger_projection() {
    let mut p = json!({"patterns":["+-----","-+--+-","--+--+","---+++"],"min_columns":2});
    assert_eq!(
        checked(&p),
        json!({"verdict":"not concluded","distinct_patterns":4,"distinct_splits":6,
        "count_lower":1,"count_upper":2,"certificate":{"columns":[0],"extensions":[1,0]}})
    );
    p["certificate"] = json!({"columns":[4,5],"extensions":[0,1,2,3]});
    assert_eq!(checked(&p)["verdict"], "proved");
}

#[test]
fn refuse_ill_formed_proofs_and_tables() {
    for p in [
        json!({"patterns":[],"min_columns":1}),
        json!({"patterns":[""],"min_columns":0}),
        json!({"patterns":["+","++"],"min_columns":1}),
        json!({"patterns":["x"],"min_columns":1}),
        json!({"patterns":["--"],"min_columns":-1}),
        json!({"patterns":["-"]}),
        json!({"patterns":["-"],"min_columns":1,"unused":false}),
    ] {
        assert!(call("shattered_columns", &p).is_err());
    }
    let mut p = json!({"patterns":["---","+--","-+-","++-","--+"],"min_columns":2});
    for cert in [
        json!({"columns":[1,0],"extensions":[0,2,1,3]}),
        json!({"columns":[0,1],"extensions":[0,2,1,3]}),
        json!({"columns":[0,1],"extensions":[0,1,2,2]}),
        json!({"columns":[0,1],"extensions":[0,1,2,5]}),
        json!({"columns":[0,0],"extensions":[0,1,2,3]}),
        json!({"columns":[0,3],"extensions":[0,1,2,3]}),
        json!({"columns":[0,1],"extensions":[0,1,2]}),
        json!({"columns":[0,1],"extensions":[0,1,2,3],"unused":0}),
        json!({"columns":[0],"extensions":[0,1]}),
        json!({"columns":vec![0;128],"extensions":[]}),
        Value::Null,
    ] {
        p["certificate"] = cert;
        assert!(call("shattered_columns", &p).is_err());
    }
}

#[test]
fn all_nonempty_families_of_width_at_most_four() {
    for n in 1..=4usize {
        let words = (0..1usize << n)
            .map(|w| (0..n).map(|j| if w >> j & 1 == 1 { '+' } else { '-' }).collect::<String>())
            .collect::<Vec<_>>();
        for family in 1..1usize << words.len() {
            let ids = (0..words.len()).filter(|&w| family >> w & 1 == 1).collect::<Vec<_>>();
            let patterns = ids.iter().map(|&i| &words[i]).collect::<Vec<_>>();
            let target = n.div_ceil(2);
            let r = checked(&json!({"patterns":patterns,"min_columns":target}));
            let cert = &r["certificate"];
            let cols =
                cert["columns"].as_array().unwrap().iter().map(|x| x.as_u64().unwrap() as usize).collect::<Vec<_>>();
            let ext = cert["extensions"].as_array().unwrap();
            assert_eq!(ext.len(), 1 << cols.len());
            for (i, x) in ext.iter().enumerate() {
                let w = ids[x.as_u64().unwrap() as usize];
                for (j, &col) in cols.iter().enumerate() {
                    assert_eq!(i >> j & 1, w >> col & 1);
                }
            }
            // Independent truth table for all coordinate projections.
            let exact = (0..words.len())
                .filter(|&u| {
                    let mut seen = 0usize;
                    for &w in &ids {
                        seen |= 1usize << (u & w);
                    }
                    seen.count_ones() == 1u32 << u.count_ones()
                })
                .map(|u| u.count_ones() as usize)
                .max()
                .unwrap();
            let lower = r["count_lower"].as_u64().unwrap() as usize;
            let upper = r["count_upper"].as_u64().unwrap() as usize;
            assert!(lower <= cols.len() && cols.len() <= exact && exact <= upper);
            if 2 * ids.len() > words.len() {
                assert!(cols.len() >= target);
            }
            assert_eq!(
                r["verdict"],
                if cols.len() >= target {
                    "proved"
                } else if upper < target {
                    "false"
                } else {
                    "not concluded"
                }
            );
        }
    }
}
