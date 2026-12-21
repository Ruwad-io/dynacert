//! Exact Lipschitz bound on a finite list of transitions (G-K).
//! The graph joins the end of one observation to the start of another.
//! A cycle need not be a physical trajectory. Coverage of the original dynamics is external.
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};

pub(super) struct Sample {
    pub(super) start: Vec<Q>,
    pub(super) end: Vec<Q>,
    pub(super) cost: Q,
}

pub(super) fn vector(v: &Value) -> Result<Vec<Q>, String> {
    v.as_array().ok_or("expected an array of rationals")?.iter().map(q).collect()
}

pub(super) fn weight(a: &Sample, b: &Sample, slope: &Q) -> Q {
    edge_weight(a, b, slope, None)
}

fn edge_weight(a: &Sample, b: &Sample, slope: &Q, oscillation: Option<&Q>) -> Q {
    let d = a.end.iter().zip(&b.start).map(|(x, y)| Q::from(x - y).abs()).max().unwrap_or_default();
    let jump = slope * d;
    let charge = oscillation.map_or(&jump, |cap| cap.min(&jump));
    Q::from(charge + &a.cost)
}

// Karp's table for negated costs yields shortest reduced path labels.
// A minimizing vertex at length n has a tight path of length n ending there.
// The first repetition along that path gives an optimal cycle.
fn search(samples: &[Sample], slope: &Q, cap: Option<&Q>) -> Result<Value, String> {
    let n = samples.len();
    let mut edges = Vec::new();
    edges.try_reserve_exact(n.checked_mul(n).ok_or("too many transitions")?).map_err(|_| "graph allocation failed")?;
    for (i, a) in samples.iter().enumerate() {
        for (j, b) in samples.iter().enumerate() {
            edges.push((i, j, -edge_weight(a, b, slope, cap)));
        }
    }
    cycle_certificate(n, &edges)
}

// Shared by the complete Lipschitz graph and sparse absorbing covers.
// Edges carry NEGATED costs, in deterministic row-major order.
pub(super) fn cycle_certificate(n: usize, edges: &[(usize, usize, Q)]) -> Result<Value, String> {
    let (neg, d) = super::karp(n, edges).ok_or("graph missing cycle")?;
    let reduced = |k: usize, j: usize| d[k][j].as_ref().map(|x| Q::from(&neg * k) - x);
    let p: Vec<Q> = (0..n).map(|j| (0..n).filter_map(|k| reduced(k, j)).min().expect("nonempty")).collect();
    let mut j = (0..n).find(|&j| reduced(n, j).as_ref() == Some(&p[j])).ok_or("missing tight vertex")?;
    let mut seen = vec![None; n];
    let mut path = vec![];
    for k in (0..=n).rev() {
        if let Some(first) = seen[j] {
            let mut cycle = path.split_off(first);
            cycle.reverse();
            return Ok(
                json!({"value": (-neg).to_string(), "potential":p.iter().map(ToString::to_string).collect::<Vec<_>>(), "cycle":cycle}),
            );
        }
        seen[j] = Some(path.len());
        path.push(j);
        if k == 0 {
            break;
        }
        j = edges
            .iter()
            .find_map(|(i, end, w)| {
                if *end != j {
                    return None;
                }
                (reduced(k - 1, *i)? - w + &neg == p[j]).then_some(*i)
            })
            .ok_or("missing tight predecessor")?;
    }
    Err("missing tight cycle".into())
}

fn check(samples: &[Sample], slope: &Q, cap: Option<&Q>, cert: &Value) -> Result<Q, String> {
    check_graph(samples.len(), cert, |i, j| Some(edge_weight(&samples[i], &samples[j], slope, cap)))
}

pub(super) fn check_graph(n: usize, cert: &Value, edge: impl Fn(usize, usize) -> Option<Q>) -> Result<Q, String> {
    let value = q(&cert["value"])?;
    let p = vector(&cert["potential"])?;
    if p.len() != n {
        return Err("potential dimension mismatch".into());
    }
    let cycle = cert["cycle"].as_array().ok_or("cycle required")?;
    if cycle.is_empty() || cycle.len() > n {
        return Err("invalid cycle length".into());
    }
    let cycle: Vec<_> = cycle
        .iter()
        .map(|x| x.as_u64().and_then(|i| usize::try_from(i).ok()).filter(|&i| i < n).ok_or("invalid cycle index"))
        .collect::<Result<_, _>>()?;
    let mut seen = vec![false; n];
    let mut sum = Q::new();
    for (k, &i) in cycle.iter().enumerate() {
        if std::mem::replace(&mut seen[i], true) {
            return Err("cycle must be simple".into());
        }
        sum += edge(i, cycle[(k + 1) % cycle.len()]).ok_or("missing cycle edge")?;
    }
    if sum != Q::from(&value * cycle.len()) {
        return Err("cycle mean disagrees with value".into());
    }
    for i in 0..n {
        for j in 0..n {
            if edge(i, j).is_some_and(|w| w + &p[i] - &p[j] < value) {
                return Err(format!("potential fails on {i}->{j}"));
            }
        }
    }
    Ok(value)
}

/// Without rate, rows are [start, end, cost]. With rate, append a positive duration.
/// The optional oscillation caps jump charges. All distances use the maximum norm.
/// A zero value is an attained contact at this slope on the supplied data.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let slope = q(&d["slope"])?;
    if slope < 0 {
        return Err("negative Lipschitz slope".into());
    }
    let rate = d.get("rate").map(q).transpose()?;
    let cap = d.get("oscillation").map(q).transpose()?;
    if cap.as_ref().is_some_and(|b| b < &0) {
        return Err("negative oscillation".into());
    }
    let rows = d["samples"].as_array().filter(|x| !x.is_empty()).ok_or("nonempty samples required")?;
    let mut samples = Vec::new();
    for row in rows {
        let width = if rate.is_some() { 4 } else { 3 };
        if row.as_array().map(Vec::len) != Some(width) {
            return Err(
                "expected [start, end, cost], with a fourth duration field exactly when rate is supplied".into()
            );
        }
        let mut cost = q(&row[2])?;
        if let Some(beta) = &rate {
            let time = q(&row[3])?;
            if time <= 0 {
                return Err("positive duration required".into());
            }
            cost -= beta * time;
        }
        let a = Sample { start: vector(&row[0])?, end: vector(&row[1])?, cost };
        if a.start.len() != a.end.len() || samples.first().is_some_and(|b: &Sample| b.start.len() != a.start.len()) {
            return Err("dimension mismatch".into());
        }
        samples.push(a);
    }
    let cert = match d["task"].as_str() {
        Some("search") => search(&samples, &slope, cap.as_ref())?,
        Some("verify") => d["certificate"].clone(),
        _ => return Err("task must be search or verify".into()),
    };
    let value = check(&samples, &slope, cap.as_ref(), &cert)?;
    let sign = if value > 0 {
        "strict"
    } else if value == 0 {
        "contact"
    } else {
        "negative"
    };
    let mut out = json!({"scope":"finite_transitions","sign":sign,"certificate":cert});
    if let Some(rate) = rate {
        out["rate"] = json!(rate.to_string());
        out["value_unit"] = json!("surplus_per_row");
    }
    if let Some(cap) = cap {
        out["oscillation"] = json!(cap.to_string());
    }
    Ok(out)
}
