//! Shared physical test cases, deliberately separate from the learner.
use dynacert::api;
use rug::Rational as Q;
use serde_json::{json, Value};

pub fn base() -> Value {
    serde_json::from_str(include_str!("power.json")).unwrap()
}

pub fn lift(v: &Value, s: &[usize]) -> Value {
    let indices = (0..4).map(|k| s.iter().position(|&i| i == k).unwrap()).collect::<Vec<_>>();
    let mut prior = vec![0; s.len()];
    prior[indices[3]] = 1;
    let active: Vec<_> = (0..s.len()).filter(|&j| s[j] == 0).collect();
    let mut letters = vec![];
    for m in v["letters"].as_array().unwrap() {
        let mut action = vec![];
        for (i, &j) in s.iter().enumerate() {
            let mut row = vec![json!(0); s.len()];
            for (k, &a) in indices.iter().enumerate() {
                let last = s.iter().rposition(|&l| l == k).unwrap();
                // Unobservable conditional choices differ inside a fibre.
                if i % 2 == 0 || last == a {
                    row[a] = m[j][k].clone();
                } else {
                    let p: Q = api::q(&m[j][k]).unwrap() / 3;
                    row[a] = json!(p.to_string());
                    row[last] = json!((p * 2u32).to_string());
                }
            }
            action.push(row);
        }
        letters.push(action);
    }
    json!({"task":"discover","prior":prior,"accepting":active,"letters":letters})
}

pub fn mixture(x: &Value, y: &Value) -> Value {
    let mut mix = x.clone();
    for i in 0..4 {
        for j in 0..4 {
            let p: Q = (api::q(&x[i][j]).unwrap() + 2u32 * api::q(&y[i][j]).unwrap()) / 3;
            mix[i][j] = json!(p.to_string());
        }
    }
    mix
}

pub fn point(a: Q, b: Q, c: Q) -> Value {
    let d = Q::from(1) - &a - &b - &c;
    json!([a.to_string(), b.to_string(), c.to_string(), d.to_string()])
}
