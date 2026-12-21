use dynacert::api::call;
use serde_json::{json, Value};

fn checked(d: &Value) -> Value {
    let out = call("profile_width", d).unwrap();
    let mut again = d.clone();
    again["certificate"] = out["certificate"].clone();
    assert_eq!(out, call("profile_width", &again).unwrap());
    out
}

fn chain(w: usize) -> Value {
    json!({"width":w,"labels":"0101","edges":[[0,1],[1,2],[2,3]]})
}

#[test]
fn product_and_replay() {
    let mut d = json!({"levels":[{"width":4,"labels":"01"},chain(2),chain(1)]});
    let ok = checked(&d);
    assert_eq!(ok["verdict"], "proved");
    assert_eq!(ok["rises"], json!([1, 2, 2]));
    assert_eq!(ok["bottom"], "4");
    assert_eq!(ok["cut"], Value::Null);
    assert_eq!(ok["certificate"][2], json!({"rank":[0,1,1,2],"path":[0,1,2,3]}));
    d["levels"][1]["width"] = json!(1);
    d["levels"][0]["width"] = json!(3);
    let no = checked(&d);
    assert_eq!(no["verdict"], "false");
    assert_eq!(no["cut"], json!({"level":1,"required":"2","available":"1"}));
    d["levels"][1]["width"] = json!(2);
    assert_eq!(checked(&d)["cut"]["level"], 0);
    d["levels"][2] = json!({"width":1,"labels":"10"});
    let out = checked(&d);
    assert_eq!(out["local"], 2);
    assert_eq!(out["bottom"], "1");
    assert_eq!(out["verdict"], "proved");
    d["levels"][2] = json!({"width":1,"labels":"1010","edges":[[0,1],[3,0],[1,2]]});
    let out = checked(&d);
    assert_eq!(out["rises"][2], 2);
    assert_eq!(out["certificate"][2]["path"], json!([3, 0, 1, 2]));
}

#[test]
fn alternate_potential_and_malformed() {
    let lower = json!({"width":1,"labels":"01"});
    let upper = json!({"width":1,"labels":"010","edges":[[0,1]]});
    let mut d = json!({"levels":[lower,upper]});
    let mut out = checked(&d);
    out["certificate"][1]["rank"][2] = json!(1);
    d["certificate"] = out["certificate"].clone();
    assert_eq!(call("profile_width", &d).unwrap(), out);
    for c in [
        json!({"rank":[0,0,0],"path":[0,1]}),
        json!({"rank":[0,1,1],"path":[0]}),
        json!({"rank":[0,1,1],"path":[2,1]}),
        json!({"rank":[0,1,u64::MAX],"path":[0,1]}),
        json!({"rank":[0,1,1],"path":[0,u64::MAX]}),
        json!({"rank":[0,1,1],"path":[]}),
        json!({"rank":[0,1,1],"path":[0,1],"extra":true}),
    ] {
        d["certificate"][1] = c;
        assert!(call("profile_width", &d).is_err());
    }
    for bad in [
        json!({"width":0,"labels":"00"}),
        json!({"width":"-1","labels":"0"}),
        json!({"width":1,"labels":"000"}),
        json!({"width":1,"labels":"0x"}),
        json!({"width":1,"labels":"01","edges":[[0,1],[1,0]]}),
        json!({"width":1,"labels":"01","edges":[[0,2]]}),
    ] {
        assert!(call("profile_width", &json!({"levels":[bad,lower]})).is_err());
    }
    assert!(call("profile_width", &json!({"levels":[lower]})).is_err());
}

#[test]
fn large_products() {
    let mut levels: Vec<Value> =
        (0..=100).rev().map(|i| json!({"width":(1u128<<i).to_string(),"labels":"01101001"})).collect();
    let out = checked(&json!({"levels":levels}));
    assert_eq!(out["bottom"], (1u128 << 100).to_string());
    assert_eq!(out["verdict"], "proved");
    levels[0]["width"] = json!(((1u128 << 100) - 1).to_string());
    assert_eq!(checked(&json!({"levels":levels}))["verdict"], "false");
}

// Count rises by direct enumeration of coordinate orders.
fn maximum(f: u32, x: u32) -> u32 {
    (0..4)
        .filter(|i| x & (1 << i) == 0)
        .map(|i| {
            let y = x | (1 << i);
            maximum(f, y) + u32::from((f >> x) & 1 < (f >> y) & 1)
        })
        .max()
        .unwrap_or(0)
}

#[test]
fn all_four_bit_labelings() {
    for f in 0..65536u32 {
        let labels: String = (0..16).map(|i| if (f >> i) & 1 == 1 { '1' } else { '0' }).collect();
        let d = json!({"levels":[{"labels":"01","width":1},{"labels":labels,"width":1}]});
        let out = call("profile_width", &d).unwrap();
        let count = maximum(f, 0);
        assert_eq!(out["rises"][1], count);
        assert_eq!(out["verdict"] == "proved", count <= 1);
    }
}

// Exhaust the actual equations on one three-level example, allowing
// feedback from all levels except for a direct top-to-bottom wire.
// The terminal rule can be arbitrary in the bottom variable.
fn increasing(zsize: usize) -> Vec<u32> {
    (0..1u32 << (8 * zsize))
        .filter(|&v| {
            (0..(8 * zsize)).all(|i| {
                (v >> i) & 1 == 0
                    || (i % 2 == 1 || (v >> (i + 1)) & 1 != 0)
                        && (i % 8 >= 6 || (v >> (i + 2)) & 1 != 0)
                        && (zsize == 1 || i >= 8 || (v >> (i + 8)) & 1 != 0)
            })
        })
        .collect()
}

#[test]
fn all_monotone_equations_with_feedback() {
    let d = json!({"levels":[{"labels":"01","width":1},chain(1),{"labels":"01","width":1}]});
    assert_eq!(checked(&d)["verdict"], "false");
    let pair = increasing(1);
    let triple = increasing(2);
    let mut cases = 0usize;
    for &a in &pair {
        for &b in &triple {
            for &c0 in &pair {
                for &c1 in &pair {
                    assert!((0..16).any(|i| {
                        let x = i % 2;
                        let y = i / 2 % 4;
                        let z = i / 8;
                        let c = if x == 0 { c0 } else { c1 };
                        (a >> (x + 2 * y)) & 1 == x && (b >> i) & 1 == y % 2 && (c >> (z + 2 * y)) & 1 == z
                    }));
                    cases += 1;
                }
            }
        }
    }
    assert_eq!(cases, 15 * 105 * 15 * 15);
    // One extra bottom bit suffices. The two thresholds determine
    // the rise count. At a fixed count the top rule is increasing.
    let d = json!({"levels":[{"labels":"01","width":2},chain(1),{"labels":"01","width":1}]});
    assert_eq!(checked(&d)["verdict"], "proved");
    for i in 0..32 {
        let a = i % 2;
        let b = i / 2 % 2;
        let y = i / 4 % 4;
        let z = i / 16;
        let final_bit = match a + b {
            0 => 1,
            1 => i32::from(y >= 2),
            _ => 0,
        };
        assert!(!(a == i32::from(y >= 1) && b == i32::from(y >= 3) && y % 2 == z && final_bit == z));
    }
}
