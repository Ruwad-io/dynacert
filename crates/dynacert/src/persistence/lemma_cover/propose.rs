//! Search is dispensable. A poor suggestion can weaken the certificate,
//! but never changes the acceptance test in replay.rs.
use super::{Catalog, Rules};
use crate::lp::cover::Problem;
use serde_json::{json, Value};

fn weights(problem: &Problem, rules: &Rules) -> Vec<u64> {
    let prices = problem.prices(&rules.solve);
    let mut w = vec![1; problem.rows];
    if let Some(y) = prices.filter(|v| v.len() == problem.rows) {
        for (t, a) in w.iter_mut().zip(y) {
            if a.is_finite() {
                *t = ((a.max(0.0) * rules.ticks as f64).round() as u64).min(rules.weight);
            }
        }
    }
    // A free law cannot pay any positive charge, even a rounding artifact.
    for (col, &cost) in problem.columns.iter().zip(problem.costs) {
        if cost == 0 {
            for &i in col {
                w[i] = 0;
            }
        }
    }
    w
}

fn components(problem: &Problem, rows: &[usize], w: &[u64]) -> Vec<Value> {
    // Connect two weighted residues if they can share a payment.
    // Different components allow independent integer rounding.
    let mut adj = vec![Vec::new(); problem.rows];
    for (j, col) in problem.columns.iter().enumerate() {
        for &a in col {
            if w[a] > 0 {
                adj[a].push(j);
            }
        }
    }
    let mut used = vec![false; problem.columns.len()];
    let mut seen = vec![false; problem.rows];
    let mut groups = Vec::new();
    for root in 0..problem.rows {
        if seen[root] || w[root] == 0 {
            continue;
        }
        let mut stack = vec![root];
        seen[root] = true;
        let mut packed = Vec::new();
        let mut unit = 1u64;
        while let Some(a) = stack.pop() {
            packed.push([rows[a] as u64, w[a]]);
            for &j in &adj[a] {
                if used[j] {
                    continue;
                }
                used[j] = true;
                let mut load = 0u64;
                for &i in &problem.columns[j] {
                    load += w[i];
                    if w[i] != 0 && !seen[i] {
                        seen[i] = true;
                        stack.push(i);
                    }
                }
                // The exact denominator is recomputed from integer loads.
                // Every column seen here has at least one paid position.
                unit = unit.max(load.div_ceil(problem.costs[j]));
            }
        }
        packed.sort_unstable();
        groups.push(json!({"unit":unit,"weights":packed}));
    }
    groups
}

pub(super) fn plan(cat: &Catalog, rules: &Rules) -> Value {
    let all: Vec<_> = (0..cat.masks.len()).collect();
    if let Some(a) = cat.first_missing(&all) {
        return json!({"missing":a});
    }
    let rows: Vec<_> = (0..cat.target.len()).filter(|&i| cat.target[i] == b'1').collect();
    if rows.is_empty() {
        return json!({"selected":[], "packing":[]});
    }
    let columns: Vec<Vec<_>> =
        cat.masks.iter().map(|m| (0..rows.len()).filter(|&i| m[rows[i]] == b'1').collect()).collect();
    let problem = Problem { rows: rows.len(), columns: &columns, costs: &cat.costs };
    let w = weights(&problem, rules);
    let groups = components(&problem, &rows, &w);
    let chosen = problem.selected(&rules.solve).filter(|s| cat.first_missing(s).is_none()).unwrap_or(all);
    let mut cert = json!({"selected":chosen,"packing":groups});
    let upper: u64 = chosen.iter().map(|&i| cat.costs[i]).sum();
    if super::replay::packing(cat, rules, &cert["packing"]).is_ok_and(|low| low < upper) {
        if let Some(test) = super::count::propose(cat, rules, upper) {
            cert["count"] = test;
        }
    }
    cert
}
