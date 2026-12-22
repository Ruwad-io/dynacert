//! Finite packing witnesses and linear response certificates. See QUERY_MEMORY.md.
use super::{
    binary::{fields, index, label, tuple},
    probability::dot,
    transition::vector,
};
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};

struct Rules {
    rows: usize,
    dimension: usize,
    digits: usize,
}

impl Rules {
    fn standard() -> Self {
        // Bound quadratic replay work and the size of exact input fractions.
        Self { rows: 256, dimension: 128, digits: 96 }
    }

    fn bounded(&self, x: &Value) -> Result<(), String> {
        if x.as_str().is_some_and(|s| s.len() > self.digits) {
            return Err("coefficient too long".into());
        }
        Ok(())
    }

    fn row(&self, raw: &Value, size: usize) -> Result<Vec<Q>, String> {
        for x in tuple(raw, size)? {
            self.bounded(x)?;
        }
        vector(raw)
    }

    fn directions(&self, raw: &Value) -> Result<Vec<Vec<Q>>, String> {
        let rows = raw.as_array().filter(|a| !a.is_empty() && a.len() <= self.rows).ok_or("invalid directions")?;
        let n =
            rows[0].as_array().filter(|a| !a.is_empty() && a.len() <= self.dimension).ok_or("invalid dimension")?.len();
        rows.iter()
            .map(|x| {
                let v = self.row(x, n)?;
                if dot(&v, &v) != 1 {
                    return Err("expected a unit direction".into());
                }
                Ok(v)
            })
            .collect()
    }
}

fn distance_sq(a: &[Q], b: &[Q]) -> Q {
    Q::from(2) - dot(a, b).abs() * 2
}

// An ordered subsequence is enough. Never claim maximum cardinality.
fn propose(rows: &[Vec<Q>], limit: &Q) -> Vec<usize> {
    let mut ids = Vec::new();
    for (i, row) in rows.iter().enumerate() {
        if ids.iter().copied().all(|j: usize| distance_sq(row, &rows[j]) > *limit) {
            ids.push(i);
        }
    }
    ids
}

fn replay(rows: &[Vec<Q>], ids: &[usize], limit: &Q) -> Result<(), String> {
    for (pos, &i) in ids.iter().enumerate() {
        for &j in &ids[..pos] {
            if distance_sq(&rows[i], &rows[j]) <= *limit {
                return Err("packing is not strictly separated".into());
            }
        }
    }
    Ok(())
}

fn estimate(d: &Value, rules: &Rules, rows: &[Vec<Q>], noise: Q, error: Q) -> Result<Value, String> {
    fields(d, &["task", "noise", "excess", "directions", "weights", "target"])?;
    let mut residual = rules.row(&d["target"], rows[0].len())?;
    if dot(&residual, &residual) != 1 {
        return Err("expected a unit target".into());
    }
    let weights = rules.row(&d["weights"], rows.len())?;
    let mut norm = Q::new();
    for (a, w) in rows.iter().zip(weights) {
        for (r, x) in residual.iter_mut().zip(a) {
            *r -= Q::from(x * &w);
        }
        norm += w.abs();
    }
    let charge = noise * norm;
    let left = error - &charge;
    let squared = dot(&residual, &residual);
    let valid = left >= 0 && squared <= left.square();
    Ok(json!({"verdict":if valid {"proved"} else {"not_concluded"},
        "noise_charge":charge.to_string(),"residual_squared":squared.to_string()}))
}

/// Check finite witnesses for unit queries on a Euclidean ball with bounded sensor errors.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard();
    rules.bounded(&d["noise"])?;
    rules.bounded(&d["excess"])?;
    let noise = q(&d["noise"])?;
    let delta = q(&d["excess"])?;
    let error = Q::from(&noise + &delta);
    if noise <= 0 || delta <= 0 || error >= 1 {
        return Err("require positive noise and excess with sum below one".into());
    }
    let rows = rules.directions(&d["directions"])?;
    let check = match d["task"].as_str() {
        Some("estimate") => return estimate(d, &rules, &rows, noise, error),
        Some("search") => false,
        Some("check") => true,
        _ => return Err("expected search, check or estimate".into()),
    };
    fields(d, &["task", "noise", "excess", "directions", "symbols", "certificate"])?;
    let k = label(&d["symbols"])?;
    if k == 0 {
        return Err("empty alphabet".into());
    }
    let names = ["measurements", "continuous", "digital"];
    if check {
        fields(&d["certificate"], &names)?;
    } else if d.get("certificate").is_some() {
        return Err("search takes no certificate".into());
    }
    let ratio = delta / (Q::from(1) - &noise);
    let limits: [Q; 3] = [
        (Q::from(1) - (noise / error).square()) * 4,
        ratio.clone().square() * 4,
        (ratio.clone().square() * k).square() * 8,
    ];
    let mut cert = json!({});
    let mut bounds = json!({});
    for (name, limit) in names.into_iter().zip(limits) {
        let ids = if check {
            let supplied = d["certificate"][name]
                .as_array()
                .filter(|a| !a.is_empty() && a.len() <= rows.len())
                .ok_or("invalid packing size")?;
            supplied.iter().map(|v| index(v, rows.len())).collect::<Result<Vec<_>, _>>()?
        } else {
            propose(&rows, &limit)
        };
        replay(&rows, &ids, &limit)?;
        cert[name] = json!(ids);
        bounds[name] = json!(ids.len());
    }
    Ok(json!({"verdict":"proved","lower":bounds,"certificate":cert,
        "digital_impossible":ratio * k < 1}))
}
