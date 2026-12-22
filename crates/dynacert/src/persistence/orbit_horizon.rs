//! Compressed word certificates for three-state stochastic products.
//! The table depends on the letters and target, never on a readout or prior.
//! The proof and error accounting are in ORBIT_HORIZON.md.
use super::{
    binary::{fields, index, natural, tuple},
    probability::{distribution, dot, multiply, Matrix, Row},
};
use crate::api::q;
use plan::Plan;
use rug::{Integer, Rational as Q};
use serde_json::{json, Value};

mod plan;
mod table;

struct Rules;
impl Rules {
    // All limits apply to proposed and submitted certificates.
    const LETTERS: usize = 24;
    const QUERIES: usize = 32;
    const COEFFICIENT_BYTES: usize = 64;
    const HORIZON_DIGITS: usize = 512;
    // A replay checks every pair. Cap both pair count and the product
    // of that count by the maximum bit scale of the grid.
    const PRODUCTS: usize = 65_536;
    const PRODUCT_BITS: usize = 16_777_216;
    // A request for exactness still has a finite fallback.
    const FALLBACK_BITS: u32 = 64;
    // Dyadic constants from the three-state horizon and rounding lemmas.
    const HORIZON_FACTOR: u32 = 8192;
    const OVERLAP_POWER: u32 = 8;
    const REPEAT_MARGIN: u32 = 7; // 64 times the reciprocal of half the tolerance.
    const MANTISSA_MARGIN: u32 = 12;
    const CUTOFF_MARGIN: u32 = 8;
    const ERROR_DIVISOR: u32 = 16;

    fn standard() -> Value {
        json!({"letters":Self::LETTERS,"readouts":Self::QUERIES,
            "coefficient_bytes":Self::COEFFICIENT_BYTES,"horizon_digits":Self::HORIZON_DIGITS,
            "max_products":Self::PRODUCTS,"product_bits":Self::PRODUCT_BITS,
            "fallback_bits":Self::FALLBACK_BITS})
    }
}

struct Input {
    prior: Row,
    letters: Vec<Matrix>,
    readouts: Matrix,
    tolerance: Q,
    horizon: Option<Integer>,
    budget: usize,
}

fn coefficient(v: &Value) -> Result<Q, String> {
    if v.as_str().is_some_and(|s| s.len() > Rules::COEFFICIENT_BYTES) {
        return Err("coefficient too long".into());
    }
    q(v)
}

fn list(v: &Value, limit: usize) -> Result<&[Value], String> {
    v.as_array().filter(|a| a.len() <= limit).map(Vec::as_slice).ok_or("list length out of range".into())
}

impl Input {
    fn read(d: &Value) -> Result<Self, String> {
        fields(d, &["prior", "letters", "readouts", "horizon", "tolerance", "max_products", "certificate"])?;
        let prior = distribution(&d["prior"], 3)?;
        let mut letters = vec![];
        for a in list(&d["letters"], Rules::LETTERS)? {
            letters.push(tuple(a, 3)?.iter().map(|r| distribution(r, 3)).collect::<Result<Matrix, _>>()?);
        }
        let mut readouts = vec![];
        if let Some(v) = d.get("readouts") {
            for f in list(v, Rules::QUERIES)? {
                readouts.push(tuple(f, 3)?.iter().map(coefficient).collect::<Result<Row, _>>()?);
            }
        }
        let tolerance = coefficient(&d["tolerance"])?;
        if !(0..=1).contains(&tolerance) {
            return Err("expected tolerance in [0,1]".into());
        }
        let horizon = d
            .get("horizon")
            .map(|v| {
                if v.as_str().is_some_and(|s| s.len() > Rules::HORIZON_DIGITS) {
                    return Err("horizon too long".to_string());
                }
                natural(v)
            })
            .transpose()?;
        let budget = match d.get("max_products") {
            Some(v) => v
                .as_u64()
                .and_then(|k| usize::try_from(k).ok())
                .filter(|&k| k <= Rules::PRODUCTS)
                .ok_or("product budget out of range")?,
            None => Rules::PRODUCTS,
        };
        Ok(Self { prior, letters, readouts, tolerance, horizon, budget })
    }
}

/// A verified lower bound is realized by a compressed word, with the
/// rounding allowance already subtracted from the computed score.
fn answers(input: &Input, root: &table::Block, error: &Q, tail: &Q, complete: bool) -> Vec<Value> {
    if input.readouts.is_empty() {
        return vec![];
    }
    let prior = vec![input.prior.clone()];
    let laws = root
        .entries
        .iter()
        .map(|e| {
            let row = multiply(&prior, &e.matrix);
            row.into_iter().next().unwrap()
        })
        .collect::<Vec<_>>();
    input
        .readouts
        .iter()
        .map(|f| {
            let high = f.iter().max().unwrap();
            let osc = Q::from(high - f.iter().min().unwrap());
            let empty = dot(&input.prior, f);
            let (i, score) = laws.iter().enumerate().map(|(i, x)| (i, dot(x, f))).max_by(|a, b| a.1.cmp(&b.1)).unwrap();
            let mut lower = score.clone() - Q::from(error * &osc);
            let (entry, length) = if lower <= empty {
                lower = empty;
                (Value::Null, "0".to_string())
            } else {
                (json!(i), root.entries[i].length.to_string())
            };
            let upper = if complete { (score + Q::from(error + tail) * osc).min(high.clone()) } else { high.clone() };
            json!({"lower":lower.to_string(),"upper":upper.to_string(),"width":Q::from(&upper-&lower).to_string(),
           "entry":entry,"length":length})
        })
        .collect()
}

fn check(input: &Input, plan: &Plan, certificate: &Value) -> Result<Value, String> {
    let proof = table::verify(input, plan, certificate)?;
    let complete = proof.closed || proof.root.size == plan.target;
    let error = if proof.rounded { plan.unit.clone() / Rules::ERROR_DIVISOR } else { Q::new() };
    let exact_closure = proof.closed && !proof.rounded;
    let tail = if !complete || exact_closure { Q::new() } else { plan.tail.clone() };
    let gap = if complete { (error.clone() * 2u32 + &tail).min(Q::from(1)) } else { Q::from(1) };
    let verdict = if gap == 0 {
        "exact"
    } else if gap <= input.tolerance {
        "within_tolerance"
    } else {
        "bounded"
    };
    let reason = if exact_closure {
        "exact_closure"
    } else if proof.closed {
        "rounded_closure"
    } else if !complete {
        "product_budget"
    } else {
        "target_reached"
    };
    Ok(json!({
        "verdict":verdict,"gap":gap.to_string(),"reason":reason,
        "certificate":certificate,"plan":plan.summary(input),
        "answers":answers(input,&proof.root,&error,&tail,complete),
        "verification":{"covered_length":proof.root.size.to_string(),"products":proof.products,
            "entries":proof.root.entries.len(),"rounded":proof.rounded,
            "rounding_allowance":error.to_string(),"tail_allowance":if complete {json!(tail.to_string())} else {Value::Null}},
        "limits":Rules::standard()
    }))
}

/// Discover or replay the complete table on the submitted model.
/// A partial table provides only lower witnesses and the simplex bound.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let input = Input::read(d)?;
    let plan = Plan::new(&input);
    if let Some(certificate) = d.get("certificate") {
        return check(&input, &plan, certificate);
    }
    let (certificate, products) = table::discover(&input, &plan);
    let mut result = check(&input, &plan, &certificate)?;
    result["search"] = json!({"products":products});
    Ok(result)
}
