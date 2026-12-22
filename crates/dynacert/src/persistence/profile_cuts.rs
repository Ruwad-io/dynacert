//! Exact number of disjoint equal-label pairs straddling each cut.
//!
//! The actual labels may be an arbitrary relabelling of any one supplied
//! row with at most its error allowance changed. For every row, pairing
//! occurrences of each label in reverse order works at all cuts at once.
//! Replay checks an involution and the ordering within each label class.

use super::binary::{fields, label, natural, tuple};
use serde_json::{json, Value};
use std::collections::BTreeMap;

struct Row {
    labels: Vec<u64>,
    errors: usize,
}

struct Problem {
    positions: usize,
    target: usize,
    rows: Vec<Row>,
}

type Proof = Vec<Vec<usize>>;

// Scores are bounded by the length of an input array. Clipping a larger
// allowance or target to usize::MAX cannot change the comparison.
fn limit(v: &Value) -> Result<usize, String> {
    Ok(natural(v)?.to_usize().unwrap_or(usize::MAX))
}

impl Problem {
    fn read(value: &Value) -> Result<Self, String> {
        fields(value, &["profiles", "min_pairs", "certificate"])?;
        let target = limit(&value["min_pairs"])?;
        if target == 0 {
            return Err("min_pairs must be positive".into());
        }
        let profiles = value["profiles"].as_array().filter(|v| !v.is_empty()).ok_or("expected profiles")?;
        let mut positions = 0;
        let mut rows = Vec::with_capacity(profiles.len());
        for v in profiles {
            fields(v, &["labels", "errors"])?;
            let input = v["labels"].as_array().filter(|v| !v.is_empty()).ok_or("expected nonempty labels")?;
            if !rows.is_empty() && input.len() != positions {
                return Err("unequal profile lengths".into());
            }
            positions = input.len();
            let labels = input.iter().map(label).collect::<Result<_, _>>()?;
            let errors = limit(&v["errors"])?;
            rows.push(Row { labels, errors });
        }
        Ok(Self { positions, target, rows })
    }

    fn search(&self) -> Proof {
        self.rows
            .iter()
            .map(|row| {
                let mut blocks: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
                for (i, &c) in row.labels.iter().enumerate() {
                    blocks.entry(c).or_default().push(i);
                }
                let mut mates = vec![0; self.positions];
                for group in blocks.values() {
                    for (&i, &j) in group.iter().zip(group.iter().rev()) {
                        mates[i] = j;
                    }
                }
                mates
            })
            .collect()
    }

    fn read_proof(&self, v: &Value) -> Result<Proof, String> {
        fields(v, &["partners"])?;
        tuple(&v["partners"], self.rows.len())?
            .iter()
            .map(|entry| {
                tuple(entry, self.positions)?
                    .iter()
                    .map(|x| {
                        x.as_u64().and_then(|u| usize::try_from(u).ok()).ok_or_else(|| "invalid partner".to_string())
                    })
                    .collect()
            })
            .collect()
    }

    fn check(&self, proof: &Proof) -> Result<Report, String> {
        // At an internal cut j the first j entries are on the left.
        let mut guaranteed = vec![self.positions; self.positions - 1];
        let mut edge_radius = 0;
        let mut interior = 0usize;
        for (row, mates) in self.rows.iter().zip(proof) {
            let classes = verify(&row.labels, mates)?;
            let mut open = 0usize;
            for (i, score) in guaranteed.iter_mut().enumerate() {
                if mates[i] > i {
                    open += 1;
                } else if mates[i] < i {
                    open -= 1;
                }
                *score = (*score).min(open.saturating_sub(row.errors));
            }
            // A majority table has at most classes-1 interior centres.
            // Endpoints 0 and n are shared across all rows.
            let radius = row.errors.saturating_add(self.target - 1);
            edge_radius = edge_radius.max(radius);
            let diameter = radius.saturating_mul(2).saturating_add(1);
            interior = interior.saturating_add((classes - 1).saturating_mul(diameter));
        }
        let bound = (self.positions - 1).saturating_sub(interior).saturating_sub(edge_radius.saturating_mul(2));
        let cuts: Vec<_> =
            guaranteed.iter().enumerate().filter_map(|(i, &v)| (v >= self.target).then_some(i + 1)).collect();
        if cuts.len() < bound {
            return Err("cut count violates the majority bound".into());
        }
        Ok(Report { guaranteed, cuts, bound })
    }
}

// A decreasing bijection of a finite ordered class with itself pairs
// rank j with rank size-1-j, fixing the middle occurrence in odd classes.
fn verify(labels: &[u64], mates: &[usize]) -> Result<usize, String> {
    if labels.len() != mates.len() {
        return Err("wrong number of partners".into());
    }
    let mut previous = BTreeMap::new();
    for (i, &j) in mates.iter().enumerate() {
        if mates.get(j) != Some(&i) || labels[i] != labels[j] {
            return Err("partners must be a label-preserving involution".into());
        }
        if previous.insert(labels[i], j).is_some_and(|last| j >= last) {
            return Err("partners do not decrease within their label class".into());
        }
    }
    Ok(previous.len())
}

struct Report {
    guaranteed: Vec<usize>,
    cuts: Vec<usize>,
    bound: usize,
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let problem = Problem::read(d)?;
    let proof = match d.get("certificate") {
        Some(cert) => problem.read_proof(cert)?,
        None => problem.search(),
    };
    let report = problem.check(&proof)?;
    Ok(json!({
        "verdict": if report.cuts.is_empty() { "false" } else { "proved" },
        "guaranteed": report.guaranteed,
        "cuts": report.cuts,
        "lower_bound": report.bound,
        "certificate": {"partners": proof},
    }))
}
