use dynacert::api::{call, q};
use rug::Rational;
use serde_json::{json, Value};

fn checked(d: &Value) -> Value {
    let out = call("prefix_energy", d).unwrap();
    let mut again = d.clone();
    again["certificate"] = out["certificate"].clone();
    assert_eq!(out, call("prefix_energy", &again).unwrap());
    out
}

fn example(high: bool) -> Value {
    let labels = if high { [0, 1, 2, 2, 0] } else { [0, 2, 1, 2, 0] };
    json!({"mask":"????","threshold":1,"automaton":{
        "initial":0, "next":[[1,2],[1,3],[4,2],[3,3],[4,4]], "labels":labels}})
}

#[test]
fn same_counts_different_energies() {
    let high = checked(&example(true));
    let low = checked(&example(false));
    for r in [&high, &low] {
        assert_eq!(r["free_count"], "9");
        assert_eq!(r["survivor_count"], "8");
    }
    assert_eq!(high["verdict"], "proved");
    assert_eq!(high["maximum"], "292/81");
    assert_eq!(high["capital"], "33/16");
    assert_eq!(high["certificate"]["word"], "1111");
    assert_eq!(low["verdict"], "false");
    assert_eq!(low["maximum"], "49/81");
    assert_eq!(low["capital"], "25/18");
    assert_eq!(low["certificate"]["word"], "0000");

    let mut d = example(true);
    d["mask"] = json!("0?1?");
    d["threshold"] = json!("49/81");
    let constrained = checked(&d);
    assert_eq!(constrained["free_count"], "9");
    assert_eq!(constrained["survivor_count"], "4");
    assert_eq!(constrained["maximum"], "49/81");
    assert_eq!(constrained["verdict"], "proved");
    d["mask"] = json!("0000");
    d["threshold"] = json!(0);
    let no = checked(&d);
    assert_eq!(no["maximum"], Value::Null);
    assert_eq!(no["capital"], Value::Null);
    assert_eq!(no["certificate"]["word"], Value::Null);
    assert_eq!(no["verdict"], "false");
}

#[test]
fn empty_words_and_large_counts() {
    let mut d = json!({"mask":"","threshold":0,"automaton":{"initial":0,"next":[[0,0]],"labels":[2]}});
    let r = checked(&d);
    assert_eq!(r["certificate"]["word"], "");
    assert_eq!(r["capital"], "1");
    d["automaton"]["labels"][0] = json!(0);
    assert_eq!(checked(&d)["free_count"], "0");
    d["automaton"]["labels"][0] = json!(2);
    d["mask"] = json!("?".repeat(160));
    let r = checked(&d);
    assert_eq!(r["free_count"], "1461501637330902918203684832716283019655932542976");
    assert_eq!(r["maximum"], "0");
    assert_eq!(r["capital"], "1");
    assert_eq!(r["certificate"]["word"], "0".repeat(160));
}

#[test]
fn tampering_and_alternate_upper_bounds() {
    let mut d = example(true);
    let cert = checked(&d)["certificate"].clone();
    let mut c = cert.clone();
    // State 4 is dead. Its copy at the largest horizon is unreachable.
    c["upper"][4][4] = json!("99");
    d["certificate"] = c;
    let r = checked(&d);
    assert_eq!(r["maximum"], "292/81");
    for (h, s, v) in [
        (0, 2, Value::Null),
        (0, 2, json!(-1)),
        (2, 2, json!("1.5")),
        (3, 1, json!(10)),
        (4, 0, json!("292/80")),
        (4, 0, Value::Null),
    ] {
        d["certificate"] = cert.clone();
        d["certificate"]["upper"][h][s] = v;
        assert!(call("prefix_energy", &d).is_err());
    }
    for w in [json!("0000"), json!("0010"), json!("111"), json!("abcd"), Value::Null] {
        d["certificate"] = cert.clone();
        d["certificate"]["word"] = w;
        assert!(call("prefix_energy", &d).is_err());
    }
    d["certificate"] = cert;
    d["mask"] = json!("0???");
    assert!(call("prefix_energy", &d).is_err());
    for (key, bad) in [
        ("mask", json!("??2?")),
        ("certificate", Value::Null),
        ("extra", json!(0)),
        ("threshold", json!(-1)),
        ("automaton", json!({"initial":0,"labels":[3],"next":[[0,0]]})),
        ("automaton", json!({"initial":0,"labels":[2],"next":[[0,1]]})),
    ] {
        let mut v = example(false);
        v[key] = bad;
        assert!(call("prefix_energy", &v).is_err());
    }
}

// Independent check by enumeration of every word, with explicit prefix counts.
#[test]
fn exhaustive_two_states() {
    for code in 0..16 {
        let next: [[usize; 2]; 2] = [[code & 1, (code >> 1) & 1], [(code >> 2) & 1, (code >> 3) & 1]];
        for i in 0..9 {
            let labels = [i % 3, i / 3];
            for mask in ["?", "???", "0?1", "??1?", "?1??0"] {
                let d = json!({"mask":mask,"threshold":"3/4","automaton":{
                    "initial":0,"next":next,"labels":labels}});
                let report = checked(&d);
                let mut free = Vec::new();
                let mut survivors = Vec::new();
                let n = mask.len();
                for a in 0..(1usize << n) {
                    let word = format!("{a:0n$b}");
                    let state = word.bytes().fold(0, |s, bit| next[s][usize::from(bit - b'0')]);
                    if labels[state] != 0 {
                        free.push(word.clone());
                    }
                    if labels[state] == 2 && mask.bytes().zip(word.bytes()).all(|(m, x)| m == b'?' || m == x) {
                        survivors.push(word);
                    }
                }
                let mut best = None;
                let mut arg = None;
                for w in &survivors {
                    let mut sum = Rational::new();
                    for k in 0..n {
                        let mut counts = [0i64; 2];
                        for z in &free {
                            if z.starts_with(&w[..k]) {
                                counts[usize::from(z.as_bytes()[k] - b'0')] += 1;
                            }
                        }
                        let [a, b] = counts;
                        sum += Rational::from((a - b, a + b)).square();
                    }
                    if best.as_ref().is_none_or(|b| &sum > b) {
                        best = Some(sum);
                        arg = Some(w);
                    }
                }
                assert_eq!(report["free_count"], free.len().to_string());
                assert_eq!(report["survivor_count"], survivors.len().to_string());
                assert_eq!(report["certificate"]["word"], json!(arg));
                match best {
                    Some(max) => {
                        assert_eq!(q(&report["maximum"]).unwrap(), max);
                        let capital = q(&report["capital"]).unwrap();
                        let lhs = capital.square() * free.len();
                        let rhs = (Rational::from(1) + max / 8) * (1usize << n);
                        assert!(lhs >= rhs);
                    }
                    None => assert_eq!(report["maximum"], Value::Null),
                }
            }
        }
    }
}
