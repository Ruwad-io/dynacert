//! Minimum acquisition price for a periodic library. Treat the i-th bit
//! as activity at time i modulo the common period. See LEMMA_COVER.md.
//! The proposal uses HiGHS. Replay depends only on masks and integers.
use super::binary::{fields, label, tuple};
use crate::lp::cover::Limits;
use serde_json::{json, Value};

mod count;
mod propose;
mod replay;

struct Rules {
    period: usize,
    candidates: usize,
    cells: usize,
    price: u64,
    weight: u64,
    ticks: u64,
    count_bits: usize,
    count_budget: usize,
    count_work: usize,
    solve: Limits,
}

impl Rules {
    fn standard() -> Self {
        Self {
            // Bound the rectangular input and the replay work. At most one
            // packed weight per position, so all sums are at most 2^60.
            period: 4096,
            candidates: 2048,
            cells: 1 << 20,
            price: 1_000_000,
            weight: 1 << 48,
            // Twenty fractional bits, leaving headroom for a maximum price.
            ticks: 1 << 20,
            // At most (2048+1)^64 words per subset. Limit both the
            // candidate zeta table and the number of large-integer additions.
            count_bits: 16,
            count_budget: 64,
            count_work: 1 << 23,
            // Stop the two proposal runs independently. No limit in replay.
            solve: Limits { nodes: 4096, seconds: 5.0 },
        }
    }

    fn data(&self) -> Value {
        json!({"max_period":self.period,"max_candidates":self.candidates,"max_cells":self.cells,
            "max_price":self.price,"max_weight":self.weight,"ticks":self.ticks,
            "max_count_positions":self.count_bits, "max_count_budget":self.count_budget,
            "max_count_work":self.count_work, "mip_nodes":self.solve.nodes,"seconds_per_run":self.solve.seconds})
    }
}

struct Catalog<'a> {
    target: &'a [u8],
    masks: Vec<&'a [u8]>,
    costs: Vec<u64>,
}

fn mask(v: &Value) -> Result<&[u8], String> {
    let b = v.as_str().ok_or("expected a bit string")?.as_bytes();
    if b.is_empty() || b.iter().any(|&a| !matches!(a, b'0' | b'1')) {
        return Err("expected a nonempty string of zeros and ones".into());
    }
    Ok(b)
}

impl<'a> Catalog<'a> {
    fn read(d: &'a Value, rules: &Rules) -> Result<Self, String> {
        let target = mask(&d["target"])?;
        let choices = d["library"].as_array().ok_or("expected a library of masks")?;
        if target.len() > rules.period || choices.len() > rules.candidates || target.len() * choices.len() > rules.cells
        {
            return Err("catalog exceeds the fixed size limits".into());
        }
        let masks = choices
            .iter()
            .map(|v| {
                let b = mask(v)?;
                if b.len() != target.len() {
                    return Err("all masks must have the target period".into());
                }
                Ok(b)
            })
            .collect::<Result<Vec<_>, String>>()?;
        let costs = match d.get("costs") {
            None => vec![1; masks.len()],
            Some(v) => tuple(v, masks.len())?
                .iter()
                .map(|x| {
                    let c = label(x)?;
                    if c > rules.price {
                        return Err("acquisition price too large".into());
                    }
                    Ok(c)
                })
                .collect::<Result<Vec<_>, String>>()?,
        };
        Ok(Self { target, masks, costs })
    }

    fn first_missing(&self, selected: &[usize]) -> Option<usize> {
        self.target
            .iter()
            .enumerate()
            .find_map(|(i, &v)| (v == b'1' && selected.iter().all(|&j| self.masks[j][i] == b'0')).then_some(i))
    }
}

/// 'plan' proposes an artifact, 'check' verifies an externally supplied one.
/// The default runs both steps. No floating point value enters the verifier.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let task = d.get("task").map_or(Some("solve"), Value::as_str).ok_or("invalid task")?;
    let rules = Rules::standard();
    let catalog = Catalog::read(d, &rules)?;
    let cert = match task {
        "solve" | "plan" => {
            fields(d, &["task", "target", "library", "costs"])?;
            propose::plan(&catalog, &rules)
        }
        "check" => {
            fields(d, &["task", "target", "library", "costs", "certificate"])?;
            d.get("certificate").ok_or("missing certificate")?.clone()
        }
        _ => return Err("expected solve, plan or check".into()),
    };
    let mut result =
        if task == "plan" { json!({"verdict":"planned"}) } else { replay::check(&catalog, &rules, &cert)? };
    result["certificate"] = cert;
    result["period"] = json!(catalog.target.len());
    result["rules"] = rules.data();
    Ok(result)
}
