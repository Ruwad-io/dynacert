//! Symbolic safety on supports. A law can be very small without being zero.
//! The operator depends only on positive edges, never on a probability cutoff.
use super::{fields, index, list, support, tuple, Matrix, Model, Row, Rules};
use rug::Rational as Q;
use serde_json::{json, Value};

type Mask = u64;
fn mask(row: &Row) -> Mask {
    row.iter().enumerate().fold(0, |m, (i, p)| m | (u64::from(p > &0) << i))
}
fn subset(x: Mask, y: Mask) -> bool {
    x & !y == 0
}
fn indices(x: Mask, n: usize) -> Vec<usize> {
    (0..n).filter(|&i| x & (1 << i) != 0).collect()
}
fn indicator(x: Mask, n: usize) -> Row {
    (0..n).map(|i| Q::from((x >> i) & 1)).collect()
}

pub(super) struct Graph {
    n: usize,
    safe: Mask,
    // act -> signal -> source -> set of targets
    edges: Vec<Vec<Vec<Mask>>>,
}

#[derive(Default)]
pub(super) struct Counter {
    candidates: usize,
    comparisons: usize,
    pub rank: usize,
}

impl Counter {
    pub fn json(&self) -> Value {
        json!({"stabilization":self.rank,"candidates":self.candidates,"comparisons":self.comparisons})
    }
    fn insert(&mut self, chain: &mut Vec<Mask>, s: Mask) -> Result<(), String> {
        self.candidates += 1;
        self.comparisons += 2 * chain.len();
        if self.candidates > Rules::CANDIDATES || self.comparisons > Rules::COMPARISONS {
            return Err("support work limit".into());
        }
        if chain.iter().any(|&r| subset(s, r)) {
            return Ok(());
        }
        chain.retain(|&r| !subset(r, s));
        if chain.len() >= Rules::WIDTH {
            return Err("support width limit".into());
        }
        chain.push(s);
        Ok(())
    }
}

impl Graph {
    pub fn new(model: &Model, safe: &Row) -> Self {
        let edges =
            model.actions.iter().map(|a| a.signals.iter().map(|m| m.iter().map(mask).collect()).collect()).collect();
        Self { n: model.n, safe: mask(safe), edges }
    }

    fn step(&self, goals: &[Mask], cost: &mut Counter) -> Result<Vec<Mask>, String> {
        let mut next = Vec::new();
        for action in &self.edges {
            let mut candidates = vec![self.safe];
            for obs in action {
                let mut partial = Vec::new();
                for &goal in goals {
                    let pre = obs.iter().enumerate().fold(0, |m, (i, &post)| m | (u64::from(subset(post, goal)) << i));
                    for &s in &candidates {
                        cost.insert(&mut partial, s & pre)?;
                    }
                }
                candidates = partial;
            }
            for s in candidates {
                cost.insert(&mut next, s)?;
            }
        }
        next.sort_unstable();
        Ok(next)
    }

    pub fn complete(&self, cost: &mut Counter) -> Result<Vec<Mask>, String> {
        let mut chain = vec![self.safe];
        while cost.rank < Rules::LAYERS {
            let next = self.step(&chain, cost)?;
            if chain == next {
                return Ok(chain);
            }
            cost.rank += 1;
            chain = next;
        }
        Err("support horizon limit".into())
    }

    fn choose(&self, s: Mask, chain: &[Mask]) -> Option<Value> {
        let states = indices(s, self.n);
        for (i, act) in self.edges.iter().enumerate() {
            let branches = act
                .iter()
                .map(|o| {
                    let post = states.iter().fold(0, |m, &q| m | o[q]);
                    chain.iter().position(|&r| subset(post, r))
                })
                .collect::<Option<Vec<_>>>();
            if let Some(then) = branches {
                return Some(json!({"support":states,"action":i,"then":then}));
            }
        }
        None
    }
    pub fn discover(&self, chain: &[Mask]) -> Result<Value, String> {
        let rules = chain
            .iter()
            .map(|&s| self.choose(s, chain).ok_or("no preserving action"))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Value::Array(rules))
    }

    // Local verification of arbitrary finite controllers, independent of
    // the predecessor iteration. Check every possible transition directly.
    pub fn verify(&self, lib: &Value) -> Result<Vec<Mask>, String> {
        let rules = list(lib, Rules::WIDTH)?;
        if rules.is_empty() {
            return Err("empty rule table".into());
        }
        let mut sets = Vec::new();
        for rule in rules {
            fields(rule, &["support", "action", "then"])?;
            let s = mask(&support(&rule["support"], self.n)?);
            if !subset(s, self.safe) {
                return Err("rule contains unsafe state".into());
            }
            sets.push(s);
        }
        for (r, &s) in rules.iter().zip(&sets) {
            let action = &self.edges[index(&r["action"], self.edges.len())?];
            let states = indices(s, self.n);
            for (id, o) in tuple(&r["then"], action.len())?.iter().zip(action) {
                let target = sets[index(id, sets.len())?];
                for &q in &states {
                    if !subset(o[q], target) {
                        return Err("uncovered successor in safety rule".into());
                    }
                }
            }
        }
        Ok(sets)
    }

    pub fn terminal(&self, chain: &[Mask]) -> Matrix {
        chain.iter().map(|&s| indicator(s, self.n)).collect()
    }
}
