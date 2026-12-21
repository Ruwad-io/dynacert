//! Exact replay of a weighted list of closed words for a shared Hilbert control.
//! The list certifies an upper bound on the achievable common lower level.
use super::transition::{vector, weight, Sample};
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};

fn list(v: &Value) -> Result<&Vec<Value>, String> {
    v.as_array().filter(|a| !a.is_empty()).ok_or_else(|| "expected a nonempty array".into())
}

/// Each row is [start, end, offset, sensitivity]. A word closes to its own first row.
/// Endpoint distances use the maximum norm. Sensitivities use the Euclidean norm.
pub fn call_json(d: &Value) -> Result<Value, String> {
    if d["task"] != "verify" {
        return Err("only verify is supported".into());
    }
    let slope = q(&d["slope"])?;
    let radius = q(&d["radius"])?;
    let target = q(&d["target"])?;
    if slope < 0 || radius < 0 {
        return Err("nonnegative slope and radius required".into());
    }
    let mut samples: Vec<Sample> = Vec::new();
    let mut gradients: Vec<Vec<Q>> = Vec::new();
    for row in list(&d["samples"])? {
        if list(row)?.len() != 4 {
            return Err("expected [start, end, offset, sensitivity]".into());
        }
        let item = Sample { start: vector(&row[0])?, end: vector(&row[1])?, cost: q(&row[2])? };
        let g = vector(&row[3])?;
        if item.start.len() != item.end.len()
            || samples.first().is_some_and(|s| s.start.len() != item.start.len())
            || gradients.first().is_some_and(|v| v.len() != g.len())
        {
            return Err("dimension mismatch".into());
        }
        samples.push(item);
        gradients.push(g);
    }
    let mut mean = vec![Q::new(); gradients[0].len()];
    let mut mass = Q::new();
    let mut base = Q::new();
    let mut length = 0usize;
    for word in list(&d["certificate"])? {
        let p = q(&word["mass"])?;
        if p <= 0 {
            return Err("positive mass required".into());
        }
        mass += &p;
        let ids = list(&word["indices"])?
            .iter()
            .map(|v| {
                v.as_u64().and_then(|i| usize::try_from(i).ok()).filter(|&i| i < samples.len()).ok_or("invalid index")
            })
            .collect::<Result<Vec<_>, _>>()?;
        length = length.checked_add(ids.len()).ok_or("length overflow")?;
        let scale = p / ids.len();
        for (j, &idx) in ids.iter().enumerate() {
            let next = ids[(j + 1) % ids.len()];
            base += weight(&samples[idx], &samples[next], &slope) * &scale;
            for (m, g) in mean.iter_mut().zip(&gradients[idx]) {
                *m += Q::from(g * &scale);
            }
        }
    }
    if mass != 1 {
        return Err("masses must sum to one".into());
    }
    let square = mean.into_iter().fold(Q::new(), |s, g| s + g.square()) * radius.square();
    let slack = target - &base;
    let verdict = if slack >= 0 && slack.square() > square { "refuted" } else { "inconclusive" };
    Ok(json!({"scope":"supplied_transitions", "verdict":verdict, "length":length,
        "base":base.to_string(), "radius_term_squared":square.to_string(), "certificate":d["certificate"]}))
}
