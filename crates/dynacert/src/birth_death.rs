//! Exact first passage for a finite, irreducible discrete-time birth-death chain.
//!
//! On edge i, forward[i] is P(i,i+1) and backward[i] is P(i+1,i).
//! Unused row mass stays in place. No assumption of aperiodicity is needed.
//! The caller is responsible for justifying any projection onto this chain.
//! See Chen & Saloff-Coste, arXiv:1502.00361, Lemma A.1.
use rug::Rational;
use serde_json::{json, Value};

#[derive(Debug, PartialEq, Eq)]
pub struct Passage {
    pub mean_from_left: Rational,
    pub mean_from_right: Rational,
    pub mass_left: Rational,
    pub mass_right: Rational,
    pub monotone: bool,
}

// Traverse a chain from one end. v = (sum of weights through i) / weight(i).
// First-step analysis gives the mean time from i to i+1 as v / p.
// Detailed balance gives v' = 1 + v*q/p, where q starts at i+1.
fn traverse<'a>(edges: impl Iterator<Item = (&'a Rational, &'a Rational)>) -> (Rational, Rational) {
    let mut v = Rational::from(1);
    let mut mean = Rational::from(0);
    for (p, q) in edges {
        v /= p;
        mean += &v;
        v *= q;
        v += 1;
    }
    (mean, v.recip())
}

/// Compute both endpoint masses and both directed first passage means exactly.
/// Monotonicity means stochastic order of adjacent transition rows.
pub fn endpoints(forward: &[Rational], backward: &[Rational]) -> Result<Passage, String> {
    if forward.is_empty() || forward.len() != backward.len() {
        return Err("expected two nonempty arrays of equal length".into());
    }
    let mut monotone = true;
    for (i, (p, q)) in forward.iter().zip(backward).enumerate() {
        if p <= &0 || q <= &0 || p > &1 || q > &1 {
            return Err(format!("edge {i}: expected probabilities in (0,1]"));
        }
        if i > 0 && Rational::from(p + &backward[i - 1]) > 1 {
            return Err(format!("row {i}: outgoing probabilities exceed one"));
        }
        monotone &= Rational::from(p + q) <= 1;
    }
    let (mean_from_left, mass_right) = traverse(forward.iter().zip(backward));
    let (mean_from_right, mass_left) = traverse(backward.iter().zip(forward).rev());
    Ok(Passage { mean_from_left, mean_from_right, mass_left, mass_right, monotone })
}

pub(crate) fn call_json(d: &Value) -> Result<Value, String> {
    let parse = |name: &str| {
        d[name]
            .as_array()
            .ok_or_else(|| format!("{name}: array required"))?
            .iter()
            .map(crate::api::q)
            .collect::<Result<Vec<_>, _>>()
    };
    let a = endpoints(&parse("forward")?, &parse("backward")?)?;
    Ok(json!({
        "mean_from_left":a.mean_from_left.to_string(), "mean_from_right":a.mean_from_right.to_string(),
        "mass_left":a.mass_left.to_string(), "mass_right":a.mass_right.to_string(),
        "monotone":a.monotone,
    }))
}

/// A one-dimensional threshold crossed in either direction only on the indicated signal.
/// The caller proves the conditional bounds given every past at the respective end of the edge.
#[derive(Clone, Debug)]
pub struct Offer {
    pub signal: u64,
    pub rise_min: Rational,
    pub fall_max: Rational,
}

/// Lower bounds on P(level >= i), i=1..=number of edges, after a FIXED sequence of signals.
/// A step changes the level by at most one. Edges with the same signal must be disjoint.
/// No independence is assumed between the level changes. This is not a bound for a word
/// chosen in response to the process. Use a stopped process for a first passage interpretation.
pub fn ordered_passage(edges: &[Offer], signals: &[u64]) -> Result<Vec<Rational>, String> {
    use std::collections::BTreeMap;
    if edges.is_empty() {
        return Err("at least one edge required".into());
    }
    let mut groups = BTreeMap::<u64, Vec<usize>>::new();
    for (i, edge) in edges.iter().enumerate() {
        if edge.rise_min < 0 || edge.fall_max < 0 || Rational::from(&edge.rise_min + &edge.fall_max) > 1 {
            return Err(format!("edge {i}: expected nonnegative bounds with sum at most one"));
        }
        if i > 0 && edges[i - 1].signal == edge.signal {
            return Err(format!("edge {i}: adjacent edges must have different signals"));
        }
        groups.entry(edge.signal).or_default().push(i);
    }
    // A lower bound starting at zero is valid for any initial distribution.
    let mut tails = vec![Rational::from(0); edges.len() + 1];
    tails[0] = Rational::from(1);
    for signal in signals {
        if let Some(indices) = groups.get(signal) {
            for &i in indices {
                let edge = &edges[i];
                // P(level=i) is the difference of two actual tails, not two lower bounds.
                // Expand first to keep both coefficients nonnegative.
                let mut next = Rational::from(1);
                next -= &edge.rise_min;
                next -= &edge.fall_max;
                next *= &tails[i + 1];
                next += Rational::from(&edge.rise_min * &tails[i]);
                tails[i + 1] = next;
            }
        }
    }
    Ok(tails.into_iter().skip(1).collect())
}

pub(crate) fn ordered_json(d: &Value) -> Result<Value, String> {
    let code = |v: &Value| v.as_u64().ok_or("unsigned signal required");
    let mut edges = Vec::new();
    for e in d["edges"].as_array().ok_or("edges: array required")? {
        edges.push(Offer {
            signal: code(&e["signal"])?,
            rise_min: crate::api::q(&e["rise_min"])?,
            fall_max: crate::api::q(&e["fall_max"])?,
        });
    }
    let signals =
        d["signals"].as_array().ok_or("signals: array required")?.iter().map(code).collect::<Result<Vec<_>, _>>()?;
    let tails = ordered_passage(&edges, &signals)?;
    Ok(json!({"tail_lower_bounds":tails.iter().map(|x|x.to_string()).collect::<Vec<_>>()}))
}

/// Block minorants for a line with alternating downward signals.
/// The current block's word and the next word must be independent of fresh
/// physical draws in the current block, conditional on its initial history.
/// At each level j>0, the next word has at least one downward letter for j
/// with conditional probability at least next_nonempty, given the current word.
/// A retained block either waits (probability at least wait), or descends
/// once on one of w favorable letters (at least w * isolated * accept[j-1]).
/// Other trajectories contribute zero to the bound. The caller must justify
/// these conditional bounds, including after any retained transition.
#[derive(Clone, Debug)]
pub struct DelayedLine {
    pub width: u32,
    pub wait: Rational,
    pub isolated: Rational,
    pub next_nonempty: Rational,
    pub accept: Vec<Rational>,
}

impl DelayedLine {
    /// Lower bound on first reaching zero in at most 'blocks' blocks.
    /// Each row stores the values at 0, 1, width-1 and width downward offers,
    /// in that order. Row zero represents a target already reached.
    pub fn bounds(&self, blocks: u32) -> Result<Vec<[Rational; 4]>, String> {
        let b = self.width;
        if b == 0 || self.accept.is_empty() {
            return Err("positive width and at least one level required".into());
        }
        let rates = [&self.wait, &self.isolated, &self.next_nonempty];
        if rates.into_iter().chain(self.accept.iter()).any(|x| !(0..=1).contains(x)) {
            return Err("all probability bounds must be in [0,1]".into());
        }
        let mut total = self.isolated.clone();
        total *= b;
        total += &self.wait;
        if total > 1 {
            return Err("wait plus width times isolated exceeds one".into());
        }
        let unit = Rational::from(1);
        let mut v = vec![std::array::from_fn(|_| Rational::from(0)); self.accept.len() + 1];
        v[0] = std::array::from_fn(|_| unit.clone());
        let positions = [0, 1, b - 1, b];
        let inactive = Rational::from(&unit - &self.next_nonempty);
        for _ in 0..blocks {
            // Descending order keeps both rows on the previous time layer.
            for j in (1..v.len()).rev() {
                let step = Rational::from(&self.isolated * &self.accept[j - 1]);
                v[j] = positions.map(|w| {
                    let mut down = step.clone();
                    down *= w;
                    // As a function of the next word count z, the continuation
                    // is concave. The minima on [0,b] and [1,b] use endpoints.
                    let cost = |same: usize, flipped: usize| {
                        let mut x = Rational::from(&self.wait * &v[j][same]);
                        x += Rational::from(&down * &v[j - 1][flipped]);
                        x
                    };
                    let at_b = cost(3, 0);
                    let low = std::cmp::min(cost(0, 3), at_b.clone());
                    let high = std::cmp::min(cost(1, 2), at_b);
                    let mut result = &inactive * low;
                    result += &self.next_nonempty * high;
                    result
                });
            }
        }
        Ok(v)
    }
}

pub(crate) fn delayed_json(d: &Value) -> Result<Value, String> {
    let count = |key: &str| {
        d[key]
            .as_u64()
            .and_then(|v| u32::try_from(v).ok())
            .ok_or_else(|| format!("{key}: unsigned 32-bit integer required"))
    };
    let line = DelayedLine {
        width: count("width")?,
        wait: crate::api::q(&d["wait"])?,
        isolated: crate::api::q(&d["isolated"])?,
        next_nonempty: crate::api::q(&d["next_nonempty"])?,
        accept: d["accept"]
            .as_array()
            .ok_or("accept: array required")?
            .iter()
            .map(crate::api::q)
            .collect::<Result<Vec<_>, _>>()?,
    };
    let v = line.bounds(count("blocks")?)?;
    let rows: Vec<_> = v.into_iter().map(|row| row.map(|v| v.to_string())).collect();
    Ok(json!({"offers":[0,1,line.width-1,line.width],"lower_bounds":rows}))
}
