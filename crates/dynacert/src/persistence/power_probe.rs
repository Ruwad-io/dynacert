//! Synthesize and independently check a binary experiment at many hidden rates.
//! Reuse the same directed product kernel for any two stochastic actions.
//! See POWER_PROBE.md for the mathematical contract and encoding.
use super::{
    binary::{fields, natural, tuple},
    dyadic_product::Grid,
    mechanical::{Product, Schedule, Stage},
    quotient::{Limits, System},
};
use rug::{Integer, Rational as Q};
use serde_json::{json, Value};

mod survey;

// Input quotas for exact integer arithmetic on user-supplied descriptions.
// These do not serve as sign tests.
const MAX_STAGES: usize = 1024;
const MAX_BITS: u32 = 4096;
const MAX_MODULUS: u32 = 1_000_000_000;
const TABLE: Limits = Limits { states: 12, actions: 2, bytes: 512, scale_bits: 8192 };
const PRODUCT_GUARD: u32 = 64;

struct Rules {
    generic_cost: u64,
    probe_cost: u64,
}

impl Rules {
    fn standard() -> Self {
        // Limit the sum of input bit lengths, weighted by table size
        // or the number of requested evaluations, before entering a loop.
        Self { generic_cost: 16_000_000, probe_cost: 8_000_000 }
    }
}

fn small(v: &Value, hi: u32) -> Result<u32, String> {
    v.as_u64().and_then(|x| u32::try_from(x).ok()).filter(|&x| x <= hi).ok_or("integer field out of range".into())
}

fn stages(v: &Value, q: u32) -> Result<Vec<Stage>, String> {
    let list = v.as_array().filter(|a| a.len() <= MAX_STAGES).ok_or("invalid stage list")?;
    list.iter()
        .map(|v| {
            let p = tuple(v, 2)?;
            let increment = small(&p[0], q)?;
            if p[1].as_str().is_some_and(|s| s.len() > MAX_BITS as usize) {
                return Err("stage count too long".to_string());
            }
            let length = natural(&p[1])?;
            if length.significant_bits() > MAX_BITS {
                return Err("stage count exceeds bit limit".into());
            }
            Ok(Stage { increment, length })
        })
        .collect()
}

fn weight(s: &Schedule) -> u64 {
    let bits = u32::BITS - s.modulus.leading_zeros();
    s.stages.iter().map(|p| u64::from(1 + bits * bits + p.length.significant_bits())).sum()
}

fn interval(bounds: &(Q, Q)) -> Value {
    json!({"lower":bounds.0.to_string(),"upper":bounds.1.to_string()})
}

/// Standalone replay for any pair of rational row-stochastic matrices.
/// Rounding after each multiplication preserves a lower matrix entrywise.
fn product(d: &Value, rules: &Rules) -> Result<Value, String> {
    fields(d, &["task", "prior", "letters", "accepting", "modulus", "start", "stages"])?;
    let system = System::parse(d, &TABLE)?;
    if system.letters.len() != 2 {
        return Err("two stochastic actions required".into());
    }
    let modulus = small(&d["modulus"], MAX_MODULUS)?;
    if modulus == 0 {
        return Err("zero modulus".into());
    }
    let start = small(&d["start"], modulus - 1)?;
    let schedule = Schedule { modulus, start, stages: stages(&d["stages"], modulus)? };
    let n = system.prior.len() as u64;
    if n * n * n * weight(&schedule) > rules.generic_cost {
        return Err("product replay budget exceeded".into());
    }
    let ([z, o], end) = schedule.counts();
    let length = Integer::from(&z + &o);
    // d(2l-1)2^(-p) < 2^(-64) for a nonempty product of length l.
    let bits = PRODUCT_GUARD + 1 + (u64::BITS - n.leading_zeros()) + length.significant_bits();
    let letters = system.letters.iter().map(|a| Grid::from_matrix(a, bits)).collect::<Vec<_>>();
    let result = schedule.run(&letters[0], &letters[1]).read(&system.prior, &system.marked);
    Ok(json!({"verdict":"enclosed","bits":bits,"end":end,"length":length.to_string(),
        "counts":[z.to_string(),o.to_string()],"probability":interval(&result)}))
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard();
    match d["task"].as_str() {
        Some("product") => product(d, &rules),
        Some("plan" | "learn" | "check" | "value") => survey::run(d, &rules),
        _ => Err("expected product, plan, learn, check or value".into()),
    }
}
