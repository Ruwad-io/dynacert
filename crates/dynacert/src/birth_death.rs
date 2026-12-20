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
