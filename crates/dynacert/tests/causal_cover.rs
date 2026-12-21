use dynacert::api::call;
use serde_json::{json, Value};

fn base() -> Value {
    json!({"task":"search","single_tags":1,"double_tags":1,"hold_alphabet":4,"length":4,
        "holds":2,"probes":0,"check_bits":2,"messages":30})
}
fn replay(d: &Value) -> Value {
    let r = call("causal_cover", d).unwrap();
    let mut v = d.clone();
    v["task"] = json!("verify");
    v["certificate"] = r["certificate"].clone();
    assert_eq!(r, call("causal_cover", &v).unwrap());
    for k in ["minimum_probes", "minimum_holds", "full", "fixed", "causal", "extra"] {
        let mut bad = v.clone();
        bad["certificate"][k] = json!(33);
        assert!(call("causal_cover", &bad).is_err());
    }
    r
}
#[test]
fn three_prices() {
    let r = replay(&base());
    assert_eq!(r["verdict"], "sufficient");
    assert_eq!(
        r["certificate"],
        json!({"full":"21","causal":"30","fixed":"48",
        "minimum_holds":2,"minimum_probes":0})
    );
}
#[test]
fn probe_threshold_and_reject_nonminimal() {
    for (m, t) in [(30, Some(0)), (29, Some(1)), (23, Some(1)), (22, Some(2)), (21, Some(2)), (20, None)] {
        let mut d = base();
        d["messages"] = json!(m);
        let c = replay(&d)["certificate"].clone();
        assert_eq!(c["minimum_probes"], json!(t));
        d["task"] = json!("verify");
        d["certificate"] = c;
        d["certificate"]["minimum_probes"] = json!(if t == Some(2) { 1 } else { 2 });
        assert!(call("causal_cover", &d).is_err());
    }
}
#[test]
fn boundary_models() {
    let mut d = base();
    d["holds"] = json!(1);
    let r = replay(&d);
    assert_eq!(r["verdict"], "impossible");
    assert_eq!(r["certificate"]["minimum_probes"], 1);
    assert!(r["certificate"]["causal"].is_null());
    d["holds"] = json!(4);
    d["check_bits"] = json!(0);
    assert_eq!(replay(&d)["certificate"]["causal"], "256");
    d["check_bits"] = json!(128);
    assert_eq!(replay(&d)["certificate"]["causal"], "1");
    d["check_bits"] = json!(2);
    d["hold_alphabet"] = json!(3);
    assert_eq!(replay(&d)["certificate"]["causal"], "21");
}
#[test]
fn malformed() {
    for (k, v) in [
        ("single_tags", json!(0)),
        ("double_tags", json!(0)),
        ("hold_alphabet", json!(2)),
        ("length", json!(2049)),
        ("probes", json!(5)),
        ("check_bits", json!(129)),
        ("holds", json!(8)),
        ("messages", json!("-1")),
        ("extra", json!(0)),
        ("task", json!("verify")),
    ] {
        let mut d = base();
        d[k] = v;
        assert!(call("causal_cover", &d).is_err());
    }
}

#[test]
fn recurrence_and_strict_gap() {
    // Independent small-integer oracle for the two binomial sums.
    for (p, q, m) in [(1u64, 1u64, 4u64), (2, 1, 5), (1, 2, 7), (3, 3, 9)] {
        let k = p + 2 * q;
        let mut row = [1u64; 13];
        for n in 1..=12u32 {
            for j in (1..=12).rev() {
                row[j] = p * row[j] + 2 * q * row[j - 1];
            }
            row[0] *= m;
            for s in 0..=n {
                let l = 1u64 << s;
                let full = k.pow(n).div_ceil(l);
                for a in 0..=n - s {
                    let d = json!({"task":"search","single_tags":p,"double_tags":q,
                        "hold_alphabet":m,"length":n,"holds":n,"probes":a,
                        "check_bits":s,"messages":full});
                    let c = &call("causal_cover", &d).unwrap()["certificate"];
                    let u = a + s;
                    let count = row[u as usize].div_ceil(l);
                    assert_eq!(c["causal"], count.to_string());
                    assert_eq!(c["minimum_probes"], if m > k { n - s } else { 0 });
                    if m > k && u < n {
                        assert!(count > full);
                        if u > 0 {
                            assert!(count < m.pow(n - u) * k.pow(u).div_ceil(l));
                        }
                    }
                }
            }
        }
    }
}
