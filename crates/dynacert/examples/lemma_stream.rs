//! Time sequential, resettable proof sessions. JSON Lines input has an
//! initial training request followed by the future requests in public order.
//! Write raw traces and summaries to stdout. No answers are part of the input.
use dynacert::persistence::knowledge::Session;
use serde_json::{json, Value};
use std::time::Instant;

const POLICIES: [&str; 6] = ["fresh", "exact", "equations", "first", "ablated", "rolling"];
const REPEATS: usize = 20;

struct Run {
    times: Vec<u64>,
    answers: Vec<String>,
}

fn run(name: &str, lines: &[&str]) -> Result<Run, String> {
    let mut times = Vec::with_capacity(lines.len());
    let mut answers = Vec::with_capacity(lines.len());
    let clock = Instant::now();
    let mut session = Session::new(name)?;
    for line in lines {
        let d: Value = serde_json::from_str(line).map_err(|e| e.to_string())?;
        let answer = session.step(&d)?;
        answers.push(answer.to_string());
        times.push(clock.elapsed().as_nanos().try_into().map_err(|_| "clock overflow")?);
    }
    Ok(Run { times, answers })
}
fn median(mut t: Vec<u64>) -> u64 {
    t.sort_unstable();
    let n = t.len();
    t[(n - 1) / 2].midpoint(t[n / 2])
}
fn main() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    let path = args.next().ok_or("usage: lemma_stream cases.jsonl [validation-results.json]")?;
    let content = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let lines: Vec<_> = content.lines().collect();
    let n = lines.len().checked_sub(1).filter(|n| *n > 0).ok_or("need an origin and future requests")?;
    let mut answers = Vec::new();
    let mut times: Vec<Vec<Vec<u64>>> = vec![Vec::new(); POLICIES.len()];
    for name in POLICIES {
        answers.push(run(name, &lines)?.answers);
    }
    for i in 0..REPEATS {
        for j in 0..POLICIES.len() {
            let k = if i % 2 == 0 { j } else { POLICIES.len() - 1 - j };
            let r = run(POLICIES[k], &lines)?;
            if r.answers != answers[k] {
                return Err("nonreproducible stream".into());
            }
            times[k].push(r.times);
        }
    }
    let calibration = if let Some(path) = args.next() {
        let buf = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
        let results: Value = serde_json::from_str(&buf).map_err(|e| e.to_string())?;
        [
            results["calibration_ns"][0].as_u64().ok_or("bad calibration")?,
            results["calibration_ns"][1].as_u64().ok_or("bad calibration")?,
        ]
    } else {
        [
            median(times[0].iter().map(|t| t[0]).collect()),
            median(times[0].iter().map(|t| (t[n] - t[0]) / n as u64).collect()),
        ]
    };
    let mut budgets = Vec::new();
    for q in [1u64, 2, 3, 4, 8] {
        let cost = calibration[1]
            .checked_mul(n as u64)
            .and_then(|v| v.checked_mul(q))
            .and_then(|v| calibration[0].checked_add(v / 4))
            .ok_or("budget overflow")?;
        budgets.push(cost);
    }
    let mut summary = serde_json::Map::new();
    for (k, name) in POLICIES.iter().enumerate() {
        let rows: Vec<Value> = answers[k].iter().map(|s| serde_json::from_str(s).unwrap()).collect();
        let proved = |i: usize| rows[i]["verdict"] == "safe" || rows[i]["verdict"] == "violated";
        let count = (1..=n).filter(|i| proved(*i)).count();
        let hits = (1..=n).filter(|i| rows[*i].get("origin").is_some()).count();
        let mut scores = Vec::new();
        for b in &budgets {
            let at_budget: Vec<_> =
                times[k].iter().map(|t| (1..=n).filter(|i| t[*i] <= *b && proved(*i)).count() as u64).collect();
            scores.push(json!({"median_floor":median(at_budget.clone()),"trials":at_budget}));
        }
        let cost = median(times[k].iter().map(|t| t[n]).collect());
        summary.insert(
            (*name).to_owned(),
            json!({"answered":count,"reused":hits,"median_total_ns":cost,
            "scores":scores,"cumulative_ns":times[k],"answers":rows}),
        );
    }
    println!(
        "{}",
        json!({"calibration_ns":calibration,"budgets_ns":budgets,"n":n,"repeats":REPEATS,
        "policies":summary,"order":POLICIES})
    );
    Ok(())
}
