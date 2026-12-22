use dynacert::api::{call, COMMANDS};
use serde_json::{json, Value};

fn checked(value: &Value) -> Value {
    let report = call("span_support", value).unwrap();
    let mut again = value.clone();
    again["certificate"] = report["certificate"].clone();
    assert_eq!(report, call("span_support", &again).unwrap());
    report
}

// Gates: true, copy(0), false, or(1,2). Each pair of atoms is
// indexed by the claimed bit, false then true.
fn example() -> Value {
    json!({"vectors":["00","10","00","01","00","10","00","01"],
           "rules":[[0,0],[1,3,1],[1,2,0],[2,5],
                    [3,7,3,5],[3,6,3,4],[3,6,2,5],[3,6,2,4]],"target":7})
}

#[test]
fn the_copy_is_used_before_its_source_disappears() {
    assert!(COMMANDS.contains(&"span_support"));
    let mut p = example();
    assert_eq!(checked(&p), json!({"verdict":"proved","rank":1,"certificate":{"basis":[[2,5]]}}));
    // Another valid proof using the first occurrence of the same vector.
    p["certificate"] = json!({"basis":[[2,1]]});
    assert_eq!(call("span_support", &p).unwrap()["verdict"], "proved");
    p.as_object_mut().unwrap().remove("certificate");
    p["rank_limit"] = json!(0);
    assert_eq!(
        checked(&p),
        json!({"verdict":"false","rank":1,"target_removed":false,
                                 "overflow":true,"certificate":{"fired":[3]}})
    );
    p["rank_limit"] = json!(2);
    for r in p["rules"].as_array_mut().unwrap() {
        r[0] = json!(0);
    }
    assert_eq!(
        checked(&p),
        json!({"verdict":"false","rank":2,"target_removed":true,
                                 "overflow":false,"certificate":{"fired":[3,1]}})
    );
}

#[test]
fn zero_rows_large_dates_and_long_vectors() {
    let mut p = json!({"vectors":[""],"rules":[],"target":0});
    assert_eq!(checked(&p)["certificate"], json!({"fired":[]}));
    p["vectors"] = json!(["1"]);
    assert_eq!(checked(&p)["certificate"], json!({"basis":[]}));
    p["certificate"] = json!({"basis":[[0,0]]});
    assert!(call("span_support", &p).is_err());
    let mut p = json!({"vectors":[format!("1{}1","0".repeat(127)),format!("1{}","0".repeat(128)),
                                      format!("{}1","0".repeat(128))],
                       "target":0,"rules":[[u64::MAX,1,2,2],[0,2],[u64::MAX,0,0]]});
    assert_eq!(checked(&p)["certificate"], json!({"fired":[1,0]}));
    p["rank_limit"] = json!(1);
    let r = checked(&p);
    assert_eq!(r["overflow"], true);
    assert_eq!(r["target_removed"], true);
    p["rules"] = json!([[0, 1, 2], [u64::MAX, 2], [0, 1, 0]]);
    assert_eq!(checked(&p)["certificate"], json!({"basis":[[u64::MAX,2]]}));
}

#[test]
fn rejected_inputs_and_proofs() {
    for p in [
        json!({"vectors":[],"target":0,"rules":[]}),
        json!({"vectors":["1","10"],"target":0,"rules":[]}),
        json!({"vectors":["1"],"target":1,"rules":[]}),
        json!({"vectors":["+"],"target":0,"rules":[]}),
        json!({"vectors":["1"],"target":0,"rules":[[0]]}),
        json!({"vectors":["1"],"target":0,"rules":[[0,1]]}),
        json!({"vectors":["1"],"target":0,"rules":[[0,0,1]]}),
        json!({"vectors":["1"],"target":0,"rules":[[-1,0]]}),
        json!({"vectors":["1"],"target":0,"rules":[],"rank_limit":2}),
        json!({"vectors":["1"],"target":0,"rules":[],"rank_limit":null}),
        json!({"vectors":["1"],"target":0,"rules":[],"other":true}),
    ] {
        assert!(call("span_support", &p).is_err());
    }
    let mut p = example();
    for cert in [
        Value::Null,
        json!({"basis":[],"fired":[]}),
        json!({"basis":[]}),
        json!({"basis":[[1,1]]}),
        json!({"basis":[[4,1]]}),
        json!({"basis":[[3,1],[2,3]]}),
        json!({"basis":[[2,1],[2,5]]}),
        json!({"basis":[[2,5],[3,7]]}),
        json!({"basis":[[2,8]]}),
        json!({"basis":[[2]]}),
        json!({"fired":[]}),
        json!({"fired":[1]}),
        json!({"fired":[3,1]}),
        json!({"fired":[3]}),
        json!({"fired":[3,3]}),
        json!({"fired":[0]}),
        json!({"fired":[8]}),
        json!({"fired":[3,1,2,0]}),
    ] {
        p["certificate"] = cert;
        assert!(call("span_support", &p).is_err(), "{p}");
    }
}

// Independent enumeration on the full binary vector space, via its
// subsets closed under XOR. Here each atom index equals its vector.
fn nested(d: usize) -> Vec<[usize; 2]> {
    let n = 1 << d;
    let spaces = (0..1usize << n)
        .filter(|&w| {
            let has = |x: usize| w & (1usize << x) != 0;
            has(0) && (0..n).all(|x| (0..n).all(|y| !has(x) || !has(y) || has(x ^ y)))
        })
        .collect::<Vec<_>>();
    let mut out = Vec::new();
    for &w in &spaces {
        for &v in &spaces {
            if w & !v == 0 {
                out.push([w, v]);
            }
        }
    }
    out
}

fn compare(d: usize, flags: &[[usize; 2]], rules: &[Vec<usize>]) {
    let stable = flags
        .iter()
        .filter(|w| {
            rules.iter().all(|r| {
                let has = |x: usize| w[r[0]] & (1usize << x) != 0;
                has(r[1]) || r[2..].iter().any(|&x| !has(x))
            })
        })
        .collect::<Vec<_>>();
    let n = 1 << d;
    let vs = (0..n).map(|i| format!("{i:0d$b}")).collect::<Vec<_>>();
    let mut p = json!({"vectors":vs,"rules":rules});
    for cap in 0..=d {
        p["rank_limit"] = json!(cap);
        for z in 0..n {
            p["target"] = json!(z);
            let possible = stable.iter().any(|w| w[1].count_ones() <= 1 << cap && w[1] & (1 << z) == 0);
            let r = checked(&p);
            assert_eq!(possible, r["verdict"] == "proved", "{p}");
            assert!(r["rank"].as_u64().unwrap() <= (cap + 1) as u64);
        }
    }
}

#[test]
fn all_pairs_of_dated_unary_rules_in_two_dimensions() {
    let flags = nested(2);
    assert_eq!(flags.len(), 12);
    let rule = |i: usize| vec![i / 16, (i / 4) % 4, i % 4];
    for i in 0..32 {
        for j in 0..32 {
            compare(2, &flags, &[rule(i), rule(j)]);
        }
    }
}

#[test]
fn cycles_and_linear_dependencies_in_three_dimensions() {
    let flags = nested(3);
    assert_eq!(flags.len(), 66);
    for x in 0..8 {
        for y in 0..8 {
            for z in 0..8 {
                compare(
                    3,
                    &flags,
                    &[
                        vec![1, 7, x, y, z],
                        vec![0, y, z],
                        vec![1, z, x ^ y],
                        vec![0, z, y],
                        vec![0, x ^ z, y, z],
                        vec![1, x ^ y, z],
                        vec![0, x],
                    ],
                );
            }
        }
    }
}

// One run for a whole list of possible singleton positions. Add an
// independent target bit, force all original rows, and keep just the
// indices of the basis or of the first over-limit prefix.
#[test]
fn an_omitted_index_cannot_be_kept_alone() {
    for cap in 0..=3 {
        for vectors in [
            ["001", "010", "100", "111", "000", "001", "011", "101"],
            ["100", "010", "110", "100", "000", "000", "000", "000"],
            ["000", "000", "000", "000", "000", "000", "000", "000"],
        ] {
            let mut rows = vectors.iter().map(|v| format!("0{v}")).collect::<Vec<_>>();
            rows.push("1000".into());
            let rules = (0..8).map(|i| json!([0, i])).collect::<Vec<_>>();
            let p = json!({"vectors":rows,"target":8,"rank_limit":cap,"rules":rules});
            let r = checked(&p);
            let cert = &r["certificate"];
            let kept = if let Some(l) = cert["basis"].as_array() {
                l.iter().map(|pair| pair[1].as_u64().unwrap() as usize).collect::<Vec<_>>()
            } else {
                assert_eq!(r["overflow"], true);
                cert["fired"].as_array().unwrap().iter().map(|i| i.as_u64().unwrap() as usize).collect()
            };
            assert!(kept.len() <= cap + 1);
            for i in 0..8 {
                if kept.contains(&i) {
                    continue;
                }
                let mut other = p.clone();
                other["target"] = json!(i);
                other["rules"].as_array_mut().unwrap().remove(i);
                assert_eq!(checked(&other)["verdict"], "false");
            }
        }
    }
}
