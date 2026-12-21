//! Bound the optimal information rate for diagonal switching under action and checking budgets.
use super::{
    binary::{fields, tuple},
    local_repair::approx,
};
use crate::{
    api::q,
    lp::{self, Engine, Form, LpProblem, Status},
};
use rug::Rational as Q;
use serde_json::{json, Value};

// The LP has one row per mode and two columns beyond the plant dimension.
const MAX_MODES: usize = 256;
const MAX_AXES: usize = 128;
const MAX_DIGITS: usize = 128;
fn number(v: &Value) -> Result<Q, String> {
    if v.as_str().is_some_and(|s| s.len() > MAX_DIGITS) {
        return Err("coefficient too long".into());
    }
    q(v)
}
fn vector(v: &Value, size: usize) -> Result<Vec<Q>, String> {
    tuple(v, size)?.iter().map(number).collect()
}
fn dot(a: &[Q], b: &[Q]) -> Q {
    a.iter().zip(b).map(|(x, y)| x.clone() * y).sum()
}
fn strings(x: &[Q]) -> Vec<String> {
    x.iter().map(ToString::to_string).collect()
}

struct Problem {
    // One row [log gains, output entropy minus checking rate] per mode.
    rows: Vec<Vec<Q>>,
    costs: Vec<Q>,
    budget: Q,
    free: usize,
}
struct Witness {
    weights: Vec<Q>,
    prices: Vec<Q>,
    lambda: Q,
}

impl Problem {
    fn read(d: &Value) -> Result<Self, String> {
        let modes = d["modes"].as_array().filter(|v| !v.is_empty() && v.len() <= MAX_MODES).ok_or("invalid modes")?;
        let dim =
            modes[0]["gains"].as_array().filter(|a| !a.is_empty() && a.len() <= MAX_AXES).ok_or("invalid gains")?.len();
        let budget = number(&d["budget"])?;
        let checks = number(&d["checking_rate"])?;
        if budget < 0 || checks < 0 {
            return Err("negative budget".into());
        }
        let mut rows = Vec::new();
        let mut costs = Vec::new();
        for m in modes {
            fields(m, &["gains", "entropy", "cost"])?;
            let mut row = vector(&m["gains"], dim)?;
            let p = number(&m["entropy"])?;
            let cost = number(&m["cost"])?;
            if p < 0 || cost < 0 {
                return Err("negative entropy or cost".into());
            }
            row.push(p - &checks);
            rows.push(row);
            costs.push(cost);
        }
        let free = costs.iter().position(|v| *v == 0).ok_or("missing zero-cost mode")?;
        Ok(Self { rows, costs, budget, free })
    }

    fn verify(&self, c: &Value) -> Result<Witness, String> {
        fields(c, &["weights", "prices", "lambda"])?;
        Ok(Witness {
            weights: vector(&c["weights"], self.rows.len())?,
            prices: vector(&c["prices"], self.rows[0].len())?,
            lambda: number(&c["lambda"])?,
        })
    }

    fn judge(&self, w: &Witness) -> Result<(Q, Q), String> {
        if w.weights.iter().any(|a| *a < 0)
            || w.weights.iter().cloned().sum::<Q>() != 1
            || dot(&w.weights, &self.costs) > self.budget
            || w.lambda < 0
            || w.prices.iter().any(|a| !(0..=1).contains(a))
        {
            return Err("infeasible weights or prices".into());
        }
        let upper = (0..self.rows[0].len())
            .map(|i| self.rows.iter().zip(&w.weights).map(|(r, t)| r[i].clone() * t).sum::<Q>().max(Q::new()))
            .sum::<Q>();
        let lower = self
            .rows
            .iter()
            .zip(&self.costs)
            .map(|(r, c)| dot(r, &w.prices) + w.lambda.clone() * (c.clone() - &self.budget))
            .min()
            .ok_or("missing mode")?
            .max(Q::new());
        if lower > upper {
            return Err("inconsistent bounds".into());
        }
        Ok((lower, upper))
    }

    fn search(&self) -> Witness {
        let n = self.rows.len();
        let dim = self.rows[0].len();
        let mut best = Witness { weights: vec![Q::new(); n], prices: vec![Q::new(); dim], lambda: Q::new() };
        best.weights[self.free] = Q::from(1);
        let mut gap = self.judge(&best).expect("free mode").1;
        if gap == 0 {
            return best;
        }
        // With prices in the unit cube all unpenalized scores have
        // magnitude <= radius. Beyond cap no paid mode beats a free one.
        let radius = self.rows.iter().map(|r| r.iter().map(|x| x.clone().abs()).sum::<Q>()).max().unwrap();
        let cap = self.costs.iter().filter(|x| **x > 0).min().map_or_else(|| Q::from(1), |x| radius * 2u32 / x);
        let mut a = self.rows.clone();
        for (r, c) in a.iter_mut().zip(&self.costs) {
            r.push(cap.clone() * (c.clone() - &self.budget))
        }
        let scale = a.iter().flatten().map(|x| x.clone().abs()).max().unwrap();
        if scale == 0 {
            return best;
        }
        let mut lp = LpProblem { n_rows: n, n_base: dim + 1, l: vec![], psi: vec![0.; n], c: 0., form: Form::Margin };
        for (i, r) in a.iter().enumerate() {
            for (j, x) in r.iter().enumerate() {
                let t = (x.clone() / &scale).to_f64() / 2.;
                lp.psi[i] += t;
                if t != 0. {
                    lp.l.push((i, j, t))
                }
            }
        }
        let rules = lp::Rules { max_doublings: 0, ..lp::Rules::standard() };
        let sol = lp::solve_with(&lp, Engine::Auto, &rules);
        if sol.status != Status::Optimal || sol.primal.len() != dim + 1 || sol.dual.len() != n {
            return best;
        }
        for eps in [1e-8, 1e-11, 0.] {
            let Some(mut prices) =
                sol.primal.iter().map(|x| approx(((x + 1.) / 2.).clamp(0., 1.), eps)).collect::<Option<Vec<_>>>()
            else {
                continue;
            };
            let lambda = prices.pop().unwrap() * &cap;
            let Some(mut weights) = sol.dual.iter().map(|x| approx(x.clamp(0., 1.), eps)).collect::<Option<Vec<_>>>()
            else {
                continue;
            };
            let total = weights.iter().cloned().sum::<Q>();
            if total <= 0 {
                continue;
            }
            for w in &mut weights {
                *w /= &total
            }
            let cost = dot(&weights, &self.costs);
            if cost > self.budget {
                let factor = self.budget.clone() / cost;
                for w in &mut weights {
                    *w *= &factor
                }
                weights[self.free] += Q::from(1) - factor;
            }
            let w = Witness { weights, prices, lambda };
            if w.weights.iter().chain(&w.prices).chain([&w.lambda]).any(|x| x.to_string().len() > MAX_DIGITS) {
                continue;
            }
            if let Ok((lo, hi)) = self.judge(&w) {
                let diff = hi - lo;
                if diff < gap {
                    best = w;
                    gap = diff
                }
                if gap == 0 {
                    break;
                }
            }
        }
        best
    }
}
pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys = ["task", "modes", "budget", "checking_rate", "certificate"];
    let p = Problem::read(d)?;
    let w = match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys[..4])?;
            p.search()
        }
        Some("verify") => {
            fields(d, &keys)?;
            p.verify(&d["certificate"])?
        }
        _ => return Err("expected search or verify".into()),
    };
    let (lower, upper) = p.judge(&w)?;
    Ok(json!({"verdict":if lower==upper{"exact"}else{"bounded"},
        "lower":lower.to_string(),"upper":upper.to_string(),
        "certificate":{"weights":strings(&w.weights),"prices":strings(&w.prices),"lambda":w.lambda.to_string()}}))
}
