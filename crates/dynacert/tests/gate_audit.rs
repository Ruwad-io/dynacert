use dynacert::api::{call, COMMANDS};
use serde_json::{json, Value};

fn read(v: &Value) -> Value {
    call("gate_audit", v).unwrap()
}

fn bit(s: &str, j: usize) -> usize {
    match s.as_bytes()[j] {
        b'0' => 0,
        b'1' => 1,
        _ => panic!("missing value"),
    }
}

// Independent truth-table check. The certificate must use only queried bits.
fn conflict(v: &Value) -> Value {
    let mut report = read(v);
    assert_eq!(report["verdict"], "false");
    let search = report.as_object_mut().unwrap().remove("search").unwrap();
    let seen = search["queries"].as_array().unwrap();
    assert!(seen.len() <= search["bound"].as_u64().unwrap() as usize);
    let i = report["certificate"]["gate"].as_u64().unwrap() as usize;
    let gate = &v["gates"][i];
    let claims = v["claims"].as_str().unwrap();
    let mut index = 0;
    for p in gate["parents"].as_array().unwrap() {
        assert!(seen.contains(p));
        index = 2 * index + bit(claims, p.as_u64().unwrap() as usize);
    }
    assert!(seen.contains(&json!(i)));
    assert_ne!(bit(claims, i), bit(gate["table"].as_str().unwrap(), index));
    let mut replay = v.clone();
    replay["certificate"] = report["certificate"].clone();
    assert_eq!(read(&replay), report);
    search
}

#[test]
fn certificates_and_requests() {
    assert!(COMMANDS.contains(&"gate_audit"));
    let mut v = json!({"gates":[
        {"parents":[],"table":"1"},
        {"parents":[],"table":"1"},
        {"parents":[0,1],"table":"0001"}],"claims":"110"});
    let search = conflict(&v);
    assert_eq!(search["status"], "conflict");
    let mut transcript = vec![b'?'; 3];
    for i in search["queries"].as_array().unwrap() {
        v["claims"] = json!(std::str::from_utf8(&transcript).unwrap());
        let next = read(&v);
        assert_eq!(next["search"]["next"], *i);
        let j = i.as_u64().unwrap() as usize;
        assert_eq!(transcript[j], b'?');
        transcript[j] = b"110"[j];
    }
    v["claims"] = json!("001");
    assert_eq!(read(&v)["search"]["status"], "output_matches");
    assert_eq!(read(&v)["verdict"], "inconclusive");
    v["output"] = json!(0);
    conflict(&v);
    v["certificate"] = json!({"gate":1});
    v["claims"] = json!("?0?");
    assert_eq!(read(&v)["rule_bit"], 1); // Can replay a different fault.
    for bad in [json!({"gate":2}), json!({"gate":3}), json!({"gate":1,"extra":1}), Value::Null] {
        v["certificate"] = bad;
        assert!(call("gate_audit", &v).is_err());
    }
    v["certificate"] = json!({"gate":1});
    v["claims"] = json!("111");
    assert!(call("gate_audit", &v).is_err());
}

#[test]
fn every_binary_table_with_all_aliases() {
    for ab in 0..4 {
        for mask in 0..16 {
            let table = format!("{mask:04b}");
            for i in 0..2 {
                for j in 0..2 {
                    let actual = format!("{ab:02b}");
                    let out = bit(&table, 2 * bit(&actual, i) + bit(&actual, j));
                    let mut v = json!({"gates":[
                        {"parents":[],"table":&actual[0..1]},
                        {"parents":[],"table":&actual[1..2]},
                        {"parents":[i,j],"table":table}]});
                    for claims in 0..8 {
                        v["claims"] = json!(format!("{claims:03b}"));
                        if out == (claims & 1) {
                            assert_eq!(read(&v)["search"]["status"], "output_matches");
                        } else {
                            conflict(&v);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn two_composed_binary_rules() {
    for ab in 0..4 {
        let actual = format!("{ab:02b}");
        for mask in 0..256 {
            let table = format!("{mask:08b}");
            let out = bit(&table, 4 + 2 * bit(&table, ab) + bit(&actual, 1));
            let mut v = json!({"gates":[
                {"parents":[],"table":&actual[0..1]},
                {"parents":[],"table":&actual[1..2]},
                {"parents":[0,1],"table":&table[0..4]},
                {"parents":[2,1],"table":&table[4..8]}]});
            for claims in 0..16 {
                v["claims"] = json!(format!("{claims:04b}"));
                if out == (claims & 1) {
                    assert_eq!(read(&v)["search"]["status"], "output_matches");
                } else {
                    conflict(&v);
                }
            }
        }
    }
}

#[test]
fn long_shared_regions_end_in_a_local_fault() {
    for table in ["0001", "0111"] {
        let n = 4096;
        let mut rows = vec![json!({"parents":[],"table":"1"}); 2];
        for i in 2..n {
            rows.push(json!({"parents":[i-2,i-1],"table":table}));
        }
        let mut v = json!({"gates":rows});
        for cut in [0, 1, 13, 1059, n - 1] {
            v["claims"] = json!(format!("{}{}", "1".repeat(cut), "0".repeat(n - cut)));
            let s = conflict(&v);
            assert!(s["runs"].as_u64().unwrap() <= 2);
            assert!(s["queries"].as_array().unwrap().len() <= 107);
        }
    }
}

#[test]
fn malformed_inputs_are_not_conflicts() {
    for v in [
        json!({"gates":[],"claims":""}),
        json!({"gates":[{"parents":[0],"table":"01"}],"claims":"0"}),
        json!({"gates":[{"parents":[],"table":"11"}],"claims":"0"}),
        json!({"gates":[{"parents":[],"table":"1"}],"claims":"."}),
        json!({"gates":[{"parents":[],"table":"1"}],"claims":"00"}),
        json!({"gates":[{"parents":[],"table":"1"}],"claims":"0","output":1}),
        json!({"gates":[{"parents":[],"table":"1","form":"0"}],"claims":"0"}),
    ] {
        assert!(call("gate_audit", &v).is_err());
    }
}

// The masked network with three shifts in Z/4Z. Only terminal
// equations may fail. Every complete output bit should be one.
fn masked(mut seed: usize) -> Value {
    let mut labels = vec![0];
    for _ in 0..3 {
        let c = seed % 4;
        seed /= 4;
        for v in &mut labels {
            *v = (*v + c) % 4;
        }
        labels.push(c);
    }
    let mut gates = vec![json!({"parents":[], "table":"1"}); 16];
    let mut claimed: Vec<bool> = (0..16).map(|i| labels[i / 4] != i % 4).collect();
    let mut layer = (0..16).collect::<Vec<usize>>();
    let mut append = |i: usize, j: usize, and_gate: bool| {
        let index = gates.len();
        let table = if and_gate { "0001" } else { "0111" };
        claimed.push(if and_gate { claimed[i] && claimed[j] } else { claimed[i] || claimed[j] });
        gates.push(json!({"parents":[i,j],"table":table}));
        index
    };
    for r in (0..3).rev() {
        let mut next = Vec::new();
        for j in 0..=r {
            for v in 0..4 {
                let t: [usize; 4] =
                    std::array::from_fn(|w| append(layer[4 * j + (v + w) % 4], layer[4 * (r + 1) + w], false));
                let a = append(t[0], t[1], true);
                let b = append(t[2], t[3], true);
                next.push(append(a, b, true));
            }
        }
        layer = next;
    }
    assert!(!claimed[layer[0]]);
    let s = claimed.iter().map(|&x| if x { '1' } else { '0' }).collect::<String>();
    json!({"gates":gates,"claims":s,"output":layer[0]})
}

#[test]
fn shared_masked_layers_preserve_every_nonterminal_equation() {
    let mut worst = 0;
    for seed in 0..64 {
        let p = masked(seed);
        let s = conflict(&p);
        assert!(read(&p)["certificate"]["gate"].as_u64().unwrap() < 16);
        worst = worst.max(s["queries"].as_array().unwrap().len());
        let xs = p["claims"].as_str().unwrap();
        for (i, g) in p["gates"].as_array().unwrap().iter().enumerate().skip(16) {
            let at = |j: usize| bit(xs, g["parents"][j].as_u64().unwrap() as usize);
            assert_eq!(bit(xs, i), bit(g["table"].as_str().unwrap(), 2 * at(0) + at(1)));
        }
    }
    assert!(worst > 3);
}
