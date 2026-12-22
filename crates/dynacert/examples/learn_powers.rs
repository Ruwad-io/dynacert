//! Exercise learning, transfer, point queries and independent replay.
//! One record per line. Pass --lean to include statements for a separate checker.
#[path = "../tests/common/power.rs"]
mod power;

use dynacert::api;
use power::{base, lift, mixture, point};
use rug::{ops::Pow, Rational as Q};
use serde_json::{json, Value};
use std::time::Instant;

fn run(d: &Value) -> Result<Value, String> {
    api::call("power_invariant", d)
}

fn elapsed_ns(d: &Value, expected: &Value) -> Result<u64, String> {
    let mut times = Vec::new();
    for _ in 0..21 {
        let start = Instant::now();
        let reply = run(d)?;
        times.push(u64::try_from(start.elapsed().as_nanos()).map_err(|_| "clock overflow")?);
        if &reply != expected {
            return Err("nondeterministic output".into());
        }
    }
    times.sort_unstable();
    Ok(times[10])
}

fn record(name: &str, d: Value, lean: bool) -> Result<Value, String> {
    let answer = run(&d)?;
    let mut check = d.clone();
    if d["task"] == "member" {
        check["ticket"] = answer["ticket"].clone();
    } else {
        check["task"] = json!("check");
        check.as_object_mut().unwrap().remove("lemma");
        check["certificate"] = answer["certificate"].clone();
    }
    if run(&check)? != answer {
        return Err("disagreement on replay".into());
    }
    let mut record = json!({"name":name, "request":d, "replay":check, "answer":answer,
        "learn_and_check_ns":elapsed_ns(&d,&answer)?, "check_ns":elapsed_ns(&check,&answer)?});
    if lean {
        check["lean"] = json!(true);
        record["lean"] = run(&check)?["lean"].clone();
    }
    println!("{record}");
    Ok(answer)
}

fn main() -> Result<(), String> {
    let lean = std::env::args().any(|a| a == "--lean");
    let b = base();
    let mut start = lift(&b, &[2, 3, 1, 3, 0, 0]);
    start["letters"].as_array_mut().unwrap().reverse();
    let result = record("Learn", start, lean)?;
    let rule = &result["certificate"]["lemma"];

    let mut v = b.clone();
    v["lemma"] = rule.clone();
    v["task"] = json!("reuse");
    let x = v["letters"].as_array_mut().unwrap().remove(2);
    record("Limit", v.clone(), lean)?;
    let y = v["letters"].as_array_mut().unwrap().pop().unwrap();
    v["letters"].as_array_mut().unwrap().push(mixture(&x, &y));
    record("Mix", v.clone(), lean)?;
    v["letters"] = json!([]);
    record("Empty", v, lean)?;

    let member = |x: Value| json!({"task":"member","lemma":rule,"point":x});
    let zero = Q::new();
    let pos = Q::from((1, 1u64 << 26)).pow(17u32) / 4u32;
    record("Depth", member(point(zero.clone(), zero.clone(), pos)), lean)?;
    let a = Q::from((1, 1024));
    let c = Q::from((1, 512));
    record("Peak", member(point(a.clone(), zero, c.clone())), lean)?;
    let mut rejected = point(a, Q::from((127, 512)), c);
    record("Refute", member(rejected.clone()), lean)?;
    rejected[3] = json!("1/2");
    record("Mass", member(rejected), lean)?;
    Ok(())
}
