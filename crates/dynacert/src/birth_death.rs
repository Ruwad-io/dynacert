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
