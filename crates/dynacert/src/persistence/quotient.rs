//! An exact stochastic quotient. The projection is checked on every
//! physical row, including rows not reached from the training prior.
use super::binary::{index, tuple};
use super::probability::{distribution_limit, Matrix, Row};
use rug::{Integer, Rational};
use serde_json::Value;

pub(super) struct System {
    pub prior: Row,
    pub letters: Vec<Matrix>,
    pub marked: Vec<bool>,
}

pub(super) struct Limits {
    pub states: usize,
    pub actions: usize,
    pub bytes: usize,
    pub scale_bits: u32,
}

fn list(v: &Value, max: usize) -> Result<&[Value], String> {
    v.as_array().filter(|x| x.len() <= max).map(Vec::as_slice).ok_or("list length out of range".into())
}

pub(super) fn aggregate(row: &Row, labels: &[usize], n: usize) -> Row {
    let mut total = vec![Rational::new(); n];
    for (&i, mass) in labels.iter().zip(row) {
        total[i] += mass;
    }
    total
}

fn scale<'a>(values: impl Iterator<Item = &'a Rational>, limit: u32) -> Result<(), String> {
    let mut s = Integer::from(1);
    for v in values {
        s.lcm_mut(v.denom());
        if s.significant_bits() > limit {
            return Err("denominator scale too large".into());
        }
    }
    Ok(())
}

pub(super) struct Projection {
    pub prior: Row,
    pub letters: Vec<Matrix>,
}

impl System {
    pub fn parse(d: &Value, rules: &Limits) -> Result<Self, String> {
        let n = list(&d["prior"], rules.states)?.len();
        let row = |r: &Value| distribution_limit(r, n, rules.bytes);
        let prior = row(&d["prior"])?;
        scale(prior.iter(), rules.scale_bits)?;
        let mut marked = vec![false; n];
        for i in list(&d["accepting"], n)? {
            let j = index(i, n)?;
            if std::mem::replace(&mut marked[j], true) {
                return Err("duplicate accepting state".into());
            }
        }
        let mut letters = vec![];
        for v in list(&d["letters"], rules.actions)? {
            let m = tuple(v, n)?.iter().map(row).collect::<Result<Matrix, _>>()?;
            scale(m.iter().flatten(), rules.scale_bits)?;
            letters.push(m);
        }
        Ok(Self { prior, letters, marked })
    }

    /// The coarsest stable partition refining the observed outcome.
    /// No consistent deterministic projection into at most `limit`
    /// classes exists if any intermediate refinement has more blocks.
    pub fn partition(&self, limit: usize) -> Option<(Vec<usize>, usize)> {
        let n = self.prior.len();
        let mut labels: Vec<_> = self.marked.iter().map(|&b| usize::from(!b)).collect();
        if !self.marked.contains(&true) || !self.marked.contains(&false) || limit < 2 {
            return None;
        }
        let mut size = 2;
        loop {
            let mut signatures: Vec<(usize, Matrix)> = Vec::new();
            let mut next = Vec::with_capacity(n);
            for (i, &old) in labels.iter().enumerate() {
                let obs = self.letters.iter().map(|m| aggregate(&m[i], &labels, size)).collect();
                let key = (old, obs);
                if let Some(j) = signatures.iter().position(|s| s == &key) {
                    next.push(j);
                } else {
                    if signatures.len() == limit {
                        return None;
                    }
                    next.push(signatures.len());
                    signatures.push(key);
                }
            }
            if signatures.len() == size {
                return Some((labels, size));
            }
            labels = next;
            size = signatures.len();
        }
    }

    pub fn project(&self, labels: &[usize], n: usize) -> Result<Projection, String> {
        if labels.len() != self.prior.len()
            || labels.iter().zip(&self.marked).any(|(&j, &marked)| j >= n || marked != (j == 0))
        {
            return Err("invalid or unobservable projection".into());
        }
        let representatives: Vec<usize> = (0..n)
            .map(|j| labels.iter().position(|&i| i == j))
            .collect::<Option<_>>()
            .ok_or("projection is not onto")?;
        let mut letters = Vec::with_capacity(self.letters.len());
        for m in &self.letters {
            let rows: Matrix = representatives.iter().map(|&i| aggregate(&m[i], labels, n)).collect();
            for (r, &j) in m.iter().zip(labels) {
                if aggregate(r, labels, n) != rows[j] {
                    return Err("rows in one class disagree".into());
                }
            }
            letters.push(rows);
        }
        Ok(Projection { prior: aggregate(&self.prior, labels, n), letters })
    }
}
