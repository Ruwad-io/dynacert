//! Compare success sets for supplied cumulative costs on a finite trace.
//! Policies are replayed from scratch. No claim is made about clock integrity.
use super::{fields, tuple, Rules, Session};
use serde_json::{json, Value};

const PAIRS: usize = 256;
const BUDGETS: usize = 32;

struct Trace {
    solved: Vec<bool>,
    rows: Vec<Vec<u64>>,
}

fn unsigned(v: &Value) -> Result<u64, String> {
    v.as_u64().ok_or("unsigned cost expected".into())
}

impl Trace {
    fn read(d: &Value, cases: &[Value]) -> Result<Self, String> {
        fields(d, &["policy", "answers", "cumulative"])?;
        let rows =
            d["cumulative"].as_array().filter(|v| (1..=PAIRS).contains(&v.len())).ok_or("invalid repetitions")?;
        let mut costs = Vec::new();
        for row in rows {
            let time = tuple(row, cases.len())?.iter().map(unsigned).collect::<Result<Vec<_>, _>>()?;
            if !time.is_sorted() {
                return Err("costs must be nondecreasing".into());
            }
            costs.push(time);
        }
        let mut policy = Session::new(d["policy"].as_str().ok_or("missing policy")?)?;
        let mut solved = Vec::with_capacity(cases.len());
        for (case, expected) in cases.iter().zip(tuple(&d["answers"], cases.len())?) {
            let r = policy.step(case)?;
            if r != *expected {
                return Err(format!("replay mismatch at request {}", solved.len()));
            }
            solved.push(r["verdict"] == "safe" || r["verdict"] == "violated");
        }
        Ok(Self { solved, rows: costs })
    }
}

// Largest end of a strictly nonempty missed-budget interval [old, new).
// If any old verdict disappears, no finite permanent threshold exists.
fn permanent(old: &Trace, new: &Trace, i: usize) -> Option<u64> {
    let mut beta = 0;
    for k in 1..old.solved.len() {
        if old.solved[k] {
            if !new.solved[k] {
                return None;
            }
            if old.rows[i][k] < new.rows[i][k] {
                beta = beta.max(new.rows[i][k]);
            }
        }
    }
    Some(beta)
}

fn median(mut v: Vec<usize>) -> usize {
    v.sort_unstable();
    v[(v.len() - 1) / 2].midpoint(v[v.len() / 2])
}

fn score(old: &Trace, new: &Trace, budget: u64) -> Value {
    let n = old.solved.len();
    let mut gain = vec![0usize; n];
    let mut loss = vec![0usize; n];
    let (mut before, mut after) = (Vec::new(), Vec::new());
    let (mut better, mut worse) = (0, 0);
    for (a, b) in old.rows.iter().zip(&new.rows) {
        let (mut x, mut y) = (0usize, 0usize);
        for k in 1..n {
            let left = old.solved[k] && a[k] <= budget;
            let right = new.solved[k] && b[k] <= budget;
            x += usize::from(left);
            y += usize::from(right);
            gain[k] += usize::from(!left && right);
            loss[k] += usize::from(left && !right);
        }
        better += usize::from(y > x);
        worse += usize::from(y < x);
        before.push(x);
        after.push(y);
    }
    let changes = |v: &[usize]| -> Vec<[usize; 2]> {
        v.iter().enumerate().filter(|(_, count)| **count != 0).map(|(k, &count)| [k, count]).collect()
    };
    json!({"budget":budget, "old_median_floor":median(before), "new_median_floor":median(after),
           "wins":better, "losses":worse, "ties":old.rows.len()-better-worse,
           "gained":changes(&gain), "lost":changes(&loss)})
}

pub(super) fn compare(d: &Value) -> Result<Value, String> {
    fields(d, &["task", "cases", "before", "after", "budgets"])?;
    let cases =
        d["cases"].as_array().filter(|v| (2..=Rules::STREAM).contains(&v.len())).ok_or("invalid trace length")?;
    let budgets = d["budgets"].as_array().filter(|v| (1..=BUDGETS).contains(&v.len())).ok_or("invalid budgets")?;
    let old = Trace::read(&d["before"], cases)?;
    let new = Trace::read(&d["after"], cases)?;
    if new.rows.len() != old.rows.len() {
        return Err("unpaired repetitions".into());
    }
    let mut scores = Vec::new();
    for b in budgets {
        scores.push(score(&old, &new, unsigned(b)?));
    }
    let beta: Vec<_> = (0..old.rows.len()).map(|i| permanent(&old, &new, i)).collect();
    Ok(json!({"verdict":"replayed", "permanent_thresholds":beta, "scores":scores}))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_last_missed_interval_on_all_budget_prefixes() {
        for mask in 0u32..256 {
            let trace = |start: usize, times: Vec<u64>| Trace {
                solved: (0..4).map(|j| mask & (1u32 << (start + j)) != 0).collect(),
                rows: vec![times],
            };
            let old = trace(0, vec![2, 2, 4, 10]);
            let new = trace(4, vec![5, 7, 9, 9]);
            let expected = (0..=10).find(|b| {
                (*b..=10).all(|c| {
                    (1..=3).all(|i| !old.solved[i] || old.rows[0][i] > c || (new.solved[i] && new.rows[0][i] <= c))
                })
            });
            assert_eq!(permanent(&old, &new, 0), expected);
        }
    }
}
