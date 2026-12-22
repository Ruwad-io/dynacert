//! Exact incremental cross-sums, with statewise domination only.
//! The value of every subtree is a vector over hidden starting states.
use super::{dot, Action, Arm, Model, Row, Rules};
use rug::Rational as Q;
use serde_json::{json, Value};
use std::collections::BTreeMap;

#[derive(Clone)]
enum Root {
    Stop,
    Action(usize, Vec<usize>),
}

#[derive(Clone)]
pub(super) struct Plan {
    pub score: Row,
    root: Root,
}

#[derive(Default)]
pub(super) struct Effort {
    candidates: usize,
    comparisons: usize,
}

impl Effort {
    pub fn json(&self) -> Value {
        json!({"candidates":self.candidates,"comparisons":self.comparisons})
    }
}

fn dominates(a: &Row, b: &Row) -> bool {
    a.iter().zip(b).all(|(x, y)| x >= y)
}

fn insert(v: &mut Vec<Plan>, p: Plan, effort: &mut Effort) -> Result<(), String> {
    effort.candidates += 1;
    effort.comparisons += 2 * v.len();
    if effort.candidates > Rules::CANDIDATES || effort.comparisons > Rules::COMPARISONS {
        return Err("frontier work limit".into());
    }
    if v.iter().any(|q| dominates(&q.score, &p.score)) {
        return Ok(());
    }
    v.retain(|q| !dominates(&p.score, &q.score));
    if v.len() >= Rules::WIDTH {
        return Err("frontier width limit".into());
    }
    v.push(p);
    Ok(())
}

impl Action {
    fn extend(&self, i: usize, base: &[Plan], effort: &mut Effort) -> Result<Vec<Plan>, String> {
        let mut partial = vec![Plan { score: vec![Q::new(); base[0].score.len()], root: Root::Action(i, vec![]) }];
        for signal in &self.signals {
            let mut next = Vec::new();
            for (child, plan) in base.iter().enumerate() {
                let delta = signal.iter().map(|line| dot(line, &plan.score)).collect::<Row>();
                for p in &partial {
                    let mut q = p.clone();
                    for (x, y) in q.score.iter_mut().zip(&delta) {
                        *x += y
                    }
                    if let Root::Action(_, indices) = &mut q.root {
                        indices.push(child);
                    }
                    insert(&mut next, q, effort)?;
                }
            }
            partial = next;
        }
        Ok(partial)
    }
}

pub(super) struct Front {
    layers: Vec<Vec<Plan>>,
}

impl Front {
    pub fn build(model: &Model, arm: &Arm, effort: &mut Effort) -> Result<Self, String> {
        Self::compute(model, arm, effort, false)
    }

    // Only the upper safety bound forces every branch to run for
    // exactly h steps. Early stopping there would give the vacuous U_0.
    pub fn survival(model: &Model, arm: &Arm, effort: &mut Effort) -> Result<Self, String> {
        if model.actions.is_empty() || model.actions.iter().any(|a| a.cost != 1) {
            return Err("survival requires unit steps".into());
        }
        Self::compute(model, arm, effort, true)
    }

    fn compute(model: &Model, arm: &Arm, effort: &mut Effort, fixed: bool) -> Result<Self, String> {
        let mut base = Vec::new();
        insert(&mut base, Plan { score: vec![Q::new(); model.n], root: Root::Stop }, effort)?;
        for v in &arm.terminal {
            insert(&mut base, Plan { score: v.clone(), root: Root::Stop }, effort)?;
        }
        let mut layers = vec![base.clone()];
        for h in 1..=arm.budget {
            let mut now = if fixed { vec![] } else { base.clone() };
            for (i, a) in model.actions.iter().enumerate() {
                if h < a.cost {
                    continue;
                }
                for p in a.extend(i, &layers[h - a.cost], effort)? {
                    insert(&mut now, p, effort)?;
                }
            }
            layers.push(now);
        }
        Ok(Self { layers })
    }
    pub fn top(&self) -> &[Plan] {
        self.layers.last().unwrap()
    }
    pub fn best(&self, mu: &Row) -> (usize, Q) {
        self.top().iter().enumerate().map(|(i, p)| (i, dot(mu, &p.score))).max_by(|a, b| a.1.cmp(&b.1)).unwrap()
    }
    // Return a shared DAG of just the selected plan. IDs in 'then'
    // are indexed by the visible signal. No hidden state is consulted.
    pub fn policy(&self, model: &Model, at: usize) -> Value {
        let mut ids = BTreeMap::new();
        let mut queue = vec![(self.layers.len() - 1, at)];
        ids.insert(queue[0], 0);
        let mut out = Vec::new();
        while out.len() < queue.len() {
            let (h, j) = queue[out.len()];
            let p = &self.layers[h][j];
            out.push(match &p.root {
                Root::Stop => json!({"stop":p.score.iter().enumerate().filter(|(_,x)|**x==1)
                        .map(|(i,_)|i).collect::<Vec<_>>()}),
                Root::Action(i, branches) => {
                    let next_h = h - model.actions[*i].cost;
                    let to = branches
                        .iter()
                        .map(|&k| {
                            let key = (next_h, k);
                            *ids.entry(key).or_insert_with(|| {
                                queue.push(key);
                                queue.len() - 1
                            })
                        })
                        .collect::<Vec<usize>>();
                    json!({"action":i,"then":to})
                }
            });
        }
        json!(out)
    }
}
