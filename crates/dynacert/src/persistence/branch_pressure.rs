//! Uniform information and action budgets on finite adversarial branching tables.
//! Exact dynamic programming generates potentials; replay checks only one-step inequalities.
//! See BRANCH_PRESSURE.md for the two different guarantees.
use super::binary::{fields, index, tuple};
use crate::api::q;
use rug::{ops::Pow, Rational as Q};
use serde_json::{json, Value};

// Limits on accepted encodings and exact arithmetic, not comparison tolerances.
const MAX_ROWS: usize = 16384;
const MAX_STATES: usize = 512;
const MAX_GRID: usize = 4096;
const MAX_POWER: usize = 65536;
const MAX_DIGITS: usize = 128;
const MAX_BITS: u32 = 131072;

struct Rules {
    steps: usize,
}
impl Rules {
    // Limit for a single price. Exhaustion is inconclusive, never a proof.
    fn standard() -> Self {
        Self { steps: 8192 }
    }
}

struct Edge {
    dest: usize,
    count: Q,
    cost: u32,
}
type Table<T> = Vec<Vec<Vec<Vec<T>>>>;
struct Problem {
    states: Table<Edge>,
    base: Q,
    target: Q,
    budget: u32,
    last: usize,
}

fn positive(v: &Value, limit: usize) -> Result<Q, String> {
    if v.as_str().is_some_and(|s| s.len() > limit) {
        return Err("rational too long".into());
    }
    let x = q(v)?;
    if x <= 0 {
        return Err("expected positive rational".into());
    }
    Ok(x)
}
fn menu(v: &Value) -> Result<&Vec<Value>, String> {
    v.as_array().filter(|a| !a.is_empty()).ok_or_else(|| "empty or invalid menu".into())
}
fn strings(x: &[Q]) -> Vec<String> {
    x.iter().map(ToString::to_string).collect()
}
fn large(x: &Q) -> bool {
    x.numer().significant_bits() > MAX_BITS || x.denom().significant_bits() > MAX_BITS
}
struct Map(Table<(usize, Q)>);
impl Map {
    fn apply(&self, x: &[Q]) -> Vec<Q> {
        self.0
            .iter()
            .map(|state| {
                state
                    .iter()
                    .map(|action| {
                        action.iter().map(|row| row.iter().map(|(i, w)| x[*i].clone() * w).sum::<Q>()).max().unwrap()
                    })
                    .min()
                    .unwrap()
            })
            .collect()
    }
    fn lower(&self, v: &[Q]) -> bool {
        v.iter().any(|x| *x > 0) && self.apply(v).iter().zip(v).all(|(a, x)| *x == 0 || a > x)
    }
    fn upper(&self, u: &[Q], b: &Q) -> bool {
        u.iter().all(|x| *x > 0) && self.apply(u).iter().zip(u).all(|(a, x)| *a <= x.clone() * b)
    }
    fn propose(&self, b: &Q, rules: &Rules) -> Option<(bool, Vec<Q>)> {
        let mut x = vec![Q::from(1); self.0.len()];
        let mut peak = x.clone();
        let mut u = x.clone();
        let s: Q = (b.clone() + Q::from(1)) / 2;
        let mut decay = Q::from(1);
        for _ in 0..rules.steps {
            if self.lower(&peak) {
                return Some((true, peak));
            }
            if self.upper(&u, b) {
                return Some((false, u));
            }
            // A fast component may be separated from slower states. Try every
            // nonempty threshold support, without assuming irreducibility.
            let mut levels: Vec<_> = peak.iter().filter(|p| **p > 1).collect();
            levels.sort_unstable();
            levels.dedup();
            for level in levels {
                let v: Vec<_> = peak.iter().map(|p| if p >= level { p.clone() } else { Q::new() }).collect();
                if self.lower(&v) {
                    return Some((true, v));
                }
            }
            x = self.apply(&x);
            decay *= &s;
            decay /= b;
            for i in 0..x.len() {
                x[i] /= &s;
                let candidate = x[i].clone() * &decay;
                if large(&candidate) || large(&x[i]) {
                    return None;
                }
                if x[i] > peak[i] {
                    peak[i] = x[i].clone();
                }
                if candidate < u[i] {
                    u[i] = candidate;
                }
            }
        }
        None
    }
}
impl Problem {
    fn read(v: &Value) -> Result<Self, String> {
        let input = menu(&v["states"])?;
        let d = input.len();
        if d > MAX_STATES {
            return Err("too many states".into());
        }
        let base = positive(&v["base"], MAX_DIGITS)?;
        let target = positive(&v["messages"], MAX_DIGITS)?;
        let last = index(&v["last"], MAX_GRID + 1)?;
        if base <= 1 || target < 1 || last == 0 {
            return Err("invalid grid or message factor".into());
        }
        let limit = MAX_POWER / last + 1;
        let budget = index(&v["budget"], limit)? as u32;
        let mut states = Vec::new();
        let mut size = 0;
        for i in input {
            let mut actions = Vec::new();
            for a in menu(i)? {
                let mut responses = Vec::new();
                for z in menu(a)? {
                    let mut row = Vec::new();
                    for entry in menu(z)? {
                        size += 1;
                        if size > MAX_ROWS {
                            return Err("too many entries".into());
                        }
                        let e = tuple(entry, 3)?;
                        let count = positive(&e[1], MAX_DIGITS)?;
                        if count.denom() != &1 {
                            return Err("nonintegral multiplicity".into());
                        }
                        row.push(Edge { dest: index(&e[0], d)?, count, cost: index(&e[2], limit)? as u32 });
                    }
                    responses.push(row);
                }
                actions.push(responses);
            }
            states.push(actions);
        }
        Ok(Self { states, base, target, budget, last })
    }
    fn map(&self, j: usize) -> Map {
        let price = self.base.clone().pow(j as u32);
        Map(self
            .states
            .iter()
            .map(|s| {
                s.iter()
                    .map(|a| {
                        a.iter()
                            .map(|row| {
                                row.iter()
                                    .map(|e| {
                                        let exponent = e.cost as i32 - self.budget as i32;
                                        (e.dest, price.clone().pow(exponent) * &e.count / &self.target)
                                    })
                                    .collect()
                            })
                            .collect()
                    })
                    .collect()
            })
            .collect())
    }
    fn propose(&self) -> Option<Value> {
        let mut upper = Vec::new();
        for j in 0..=self.last {
            let (negative, v) = self.map(j).propose(&self.base, &Rules::standard())?;
            if negative {
                return Some(json!({"index":j,"lower":strings(&v)}));
            }
            upper.push(strings(&v));
        }
        Some(json!({"upper":upper}))
    }
    fn read_vector(&self, v: &Value) -> Result<Vec<Q>, String> {
        tuple(v, self.states.len())?
            .iter()
            .map(|item| {
                if item.as_str().is_some_and(|s| s.len() > MAX_BITS as usize) {
                    return Err("potential too long".into());
                }
                let x = q(item)?;
                if x < 0 || large(&x) {
                    return Err("invalid potential".into());
                }
                Ok(x)
            })
            .collect()
    }
    fn judge(&self, c: &Value) -> Result<Value, String> {
        if let Some(v) = c.get("lower") {
            fields(c, &["index", "lower"])?;
            let j = index(&c["index"], self.last + 1)?;
            let vec = self.read_vector(v)?;
            if !self.map(j).lower(&vec) {
                return Err("invalid strict obstruction".into());
            }
            return Ok(json!({"verdict":"excluded","certificate":c}));
        }
        fields(c, &["upper"])?;
        for (j, v) in tuple(&c["upper"], self.last + 1)?.iter().enumerate() {
            let u = self.read_vector(v)?;
            if !self.map(j).upper(&u, &self.base) {
                return Err("invalid upper potential".into());
            }
        }
        Ok(json!({"verdict":"relaxed","certificate":c}))
    }
}
pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys = ["task", "states", "messages", "budget", "base", "last", "certificate"];
    let game = Problem::read(d)?;
    match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys[..6])?;
            match game.propose() {
                Some(c) => game.judge(&c),
                None => Ok(json!({"verdict":"inconclusive"})),
            }
        }
        Some("verify") => {
            fields(d, &keys)?;
            game.judge(&d["certificate"])
        }
        _ => Err("expected search or verify".into()),
    }
}
