//! Capacity of integer lexicographic scores with prescribed supports.
//!
//! The last coordinate is priced at one. A positive first digit must
//! cover the worst negative suffix allowed in the same score. Conversely
//! a unit at position i can be exchanged against a full allowed suffix
//! via a lexicographically positive vector. The upper and lower bounds
//! are checked separately, without expanding repeated exchanges.
//!
//! The capacity refers to one use of a failed hypothesis, with unrestricted
//! intermediate exchanges. It says nothing about succinctness of a whole proof.
use super::binary::{fields, index, natural, tuple};
use rug::Integer as Z;
use serde_json::{json, Value};

enum Family {
    // All supports up to this cardinality. The optimal suffix is consecutive.
    Width(usize),
    // Arbitrary subsets of each listed support, indexed by coordinate.
    Listed { at: Vec<Vec<usize>>, count: usize },
}

struct Model {
    bounds: Vec<Z>,
    family: Family,
}

struct Certificate {
    prices: Vec<Z>,
    // Only for the listed family: index of an initial support and
    // of one support for each exchange at a nonterminal priority.
    choices: Option<(usize, Vec<usize>)>,
}

fn strings(values: &[Z]) -> Vec<String> {
    values.iter().map(ToString::to_string).collect()
}

impl Certificate {
    fn json(&self) -> Value {
        let mut v = json!({"prices":strings(&self.prices)});
        if let Some((start, steps)) = &self.choices {
            v["initial"] = json!(start);
            v["steps"] = json!(steps);
        }
        v
    }
}

impl Model {
    fn read(d: &Value) -> Result<Self, String> {
        fields(d, &["bounds", "width", "supports", "certificate"])?;
        let bounds = d["bounds"]
            .as_array()
            .ok_or("expected digit bounds")?
            .iter()
            .map(natural)
            .collect::<Result<Vec<_>, _>>()?;
        let n = bounds.len();
        if n == 0 || bounds.iter().any(|b| *b == 0) {
            return Err("positive bounds required".into());
        }
        let family = match (d.get("width"), d.get("supports")) {
            (Some(w), None) => {
                let k = w.as_u64().filter(|x| *x != 0).ok_or("expected positive support width")?;
                Family::Width(usize::try_from(k).unwrap_or(n).min(n))
            }
            (None, Some(lists)) => {
                let mut at = vec![Vec::new(); n];
                let supports = lists.as_array().ok_or("expected an array of supports")?;
                for (j, s) in supports.iter().enumerate() {
                    for a in s.as_array().filter(|s| !s.is_empty()).ok_or("empty or invalid support")? {
                        let x = index(a, n)?;
                        if at[x].last() == Some(&j) {
                            return Err("duplicate priority in support".into());
                        }
                        at[x].push(j);
                    }
                }
                if at.iter().any(Vec::is_empty) {
                    return Err("supports must cover every priority".into());
                }
                Family::Listed { at, count: supports.len() }
            }
            _ => return Err("expected exactly one of width or supports".into()),
        };
        Ok(Self { bounds, family })
    }

    fn certificate(&self, v: &Value) -> Result<Certificate, String> {
        let n = self.bounds.len();
        let prices = tuple(&v["prices"], n)?.iter().map(natural).collect::<Result<_, _>>()?;
        let choices = match &self.family {
            Family::Width(_) => {
                fields(v, &["prices"])?;
                None
            }
            Family::Listed { count, .. } => {
                fields(v, &["prices", "initial", "steps"])?;
                let first = index(&v["initial"], *count)?;
                let steps = tuple(&v["steps"], n - 1)?.iter().map(|x| index(x, *count)).collect::<Result<_, _>>()?;
                Some((first, steps))
            }
        };
        Ok(Certificate { prices, choices })
    }

    fn discover(&self) -> Certificate {
        let n = self.bounds.len();
        let mut prices = vec![Z::new(); n];
        prices[n - 1] = Z::from(1);
        let choices = match &self.family {
            Family::Width(k) => {
                // Maintain the sum of the next k-1 weighted digits.
                let mut tail = Z::new();
                for i in (0..n - 1).rev() {
                    tail += Z::from(&prices[i + 1] * &self.bounds[i + 1]);
                    if i + *k < n {
                        tail -= Z::from(&prices[i + k] * &self.bounds[i + k]);
                    }
                    prices[i].clone_from(&tail);
                }
                None
            }
            Family::Listed { at, count } => {
                let mut sums = vec![Z::new(); *count];
                let mut steps = vec![0; n - 1];
                for i in (0..n).rev() {
                    if i < n - 1 {
                        let j = *at[i].iter().max_by_key(|&&s| &sums[s]).unwrap();
                        steps[i] = j;
                        prices[i].clone_from(&sums[j]);
                    }
                    let value = Z::from(&prices[i] * &self.bounds[i]);
                    for &j in &at[i] {
                        sums[j] += &value;
                    }
                }
                let first = (0..*count).max_by_key(|&j| &sums[j]).unwrap();
                Some((first, steps))
            }
        };
        Certificate { prices, choices }
    }

    fn upper(&self, prices: &[Z]) -> Result<Z, String> {
        let n = self.bounds.len();
        if prices.len() != n || prices[n - 1] != 1 || prices.iter().any(|a| *a < 0) {
            return Err("invalid terminal price or sign".into());
        }
        let cost: Vec<_> = prices.iter().zip(&self.bounds).map(|(p, b)| Z::from(p * b)).collect();
        match &self.family {
            Family::Width(1) => Ok(cost.into_iter().max().unwrap()),
            Family::Width(k) => {
                // With k>=2 the next digit by itself is admissible.
                // Therefore all digit costs must be nonincreasing.
                if cost.windows(2).any(|p| p[0] < p[1]) {
                    return Err("digit costs out of order".into());
                }
                let mut prefix = vec![Z::new()];
                for (i, c) in cost.iter().enumerate() {
                    prefix.push(Z::from(&prefix[i] + c));
                }
                for (i, p) in prices.iter().enumerate() {
                    if p < &Z::from(&prefix[(i + k).min(n)] - &prefix[i + 1]) {
                        return Err("price does not cover a suffix".into());
                    }
                }
                Ok(prefix[*k].clone())
            }
            Family::Listed { at, count } => {
                let mut totals = vec![Z::new(); *count];
                for (i, row) in at.iter().enumerate() {
                    for &j in row {
                        totals[j] += &cost[i];
                    }
                }
                let upper = totals.iter().max().unwrap().clone();
                for (i, row) in at.iter().enumerate() {
                    for &j in row {
                        totals[j] -= &cost[i];
                        if totals[j] > prices[i] {
                            return Err("price fails on a listed support".into());
                        }
                    }
                }
                Ok(upper)
            }
        }
    }

    // Pay the negative initial digits, then cancel each negative entry
    // using that many positive exchanges with the indicated suffix.
    fn conversions(&self, c: &Certificate) -> Result<Vec<Z>, String> {
        let n = self.bounds.len();
        let mut uses = vec![Z::new(); n];
        match (&self.family, &c.choices) {
            (Family::Width(1), None) => uses[n - 1].clone_from(&self.bounds[n - 1]),
            (Family::Width(k), None) => {
                let mut active = Z::new();
                for i in 0..n {
                    if i >= *k {
                        active -= &uses[i - k];
                    }
                    // The initial support is the first k positions.
                    uses[i] = Z::from(&active * &self.bounds[i]);
                    if i < *k {
                        uses[i] += &self.bounds[i];
                    }
                    active += &uses[i];
                }
            }
            (Family::Listed { at, count }, Some((first, steps))) => {
                let mut active = vec![Z::new(); *count];
                active[*first] = Z::from(1);
                for (i, row) in at.iter().enumerate() {
                    let multiplicity = row.iter().fold(Z::new(), |sum, &j| sum + &active[j]);
                    uses[i] = multiplicity * &self.bounds[i];
                    if i < n - 1 {
                        let j = steps[i];
                        if !row.contains(&j) {
                            return Err("exchange outside its support".into());
                        }
                        active[j] += &uses[i];
                    }
                }
            }
            _ => return Err("wrong conversion plan".into()),
        }
        Ok(uses)
    }

    fn check(&self, c: &Certificate) -> Result<(Z, Vec<Z>), String> {
        let upper = self.upper(&c.prices)?;
        let mut uses = self.conversions(c)?;
        if uses.pop().unwrap() != upper {
            return Err("upper price and conversion count differ".into());
        }
        Ok((upper, uses))
    }
}

fn evaluate(d: &Value) -> Result<(Z, Vec<Z>, Certificate), String> {
    let model = Model::read(d)?;
    let c = match d.get("certificate") {
        Some(v) => model.certificate(v)?,
        None => model.discover(),
    };
    let (value, uses) = model.check(&c)?;
    Ok((value, uses, c))
}

pub(super) fn capacity(d: &Value) -> Result<Z, String> {
    Ok(evaluate(d)?.0)
}

/// Input: positive integer bounds, most important first. Either a positive
/// width, or a family of supports (lists of distinct zero-based indices)
/// covering every coordinate. Any subset of an allowed support is allowed.
/// Returned exchanges count multiplicities at all nonterminal positions.
/// Supplying the certificate replays an upper bound and a realization.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let (value, uses, c) = evaluate(d)?;
    Ok(json!({"verdict":"proved","capacity":value.to_string(),"exchanges":strings(&uses),"certificate":c.json()}))
}
