//! Strict diagonal contraction on the whole retained grid. A positive
//! solution and a nonnegative dependence of the rows are mutually exclusive.
//! The numerical LP alone is never evidence for either conclusion.
use super::super::linearize;
use super::{array, contraction, strings, vector, Cell, Term, Q};
use crate::lp::{self, Engine, Form, LpProblem, Rules, Status};
use serde_json::{json, Value};
use std::collections::BTreeMap;

type Row = Vec<(usize, Q)>;

fn normalize(entries: Row) -> Row {
    let mut row = BTreeMap::<usize, Q>::new();
    for (col, v) in entries {
        *row.entry(col).or_default() += v;
    }
    let scale = row.values().fold(Q::new(), |s, x| s.max(x.clone().abs()));
    row.into_iter().filter(|(_, x)| *x != 0).map(|(i, x)| (i, x / &scale)).collect()
}

// The first n*d rows enforce positivity. The other rows are in edge-major,
// coordinate-minor order. Variables are the actual weights, not the radii.
fn inequalities(cells: &[Cell], polys: &[Vec<Term>], edges: &[[usize; 2]]) -> Vec<Row> {
    let dim = polys.len();
    let mut rows: Vec<Row> = (0..cells.len() * dim).map(|i| vec![(i, Q::from(1))]).collect();
    let mut previous = None;
    let mut source = Vec::<Row>::new();
    for &[i, j] in edges {
        let c = &cells[i];
        if previous != Some(i) {
            previous = Some(i);
            source.clear();
            for (a, poly) in polys.iter().enumerate() {
                let (_, mut jac) = linearize(poly, c);
                let back = c.backward.get(a);
                if back.is_some() {
                    jac.entry(a).or_default();
                }
                let row = jac
                    .into_iter()
                    .map(|(b, (mid, width))| {
                        let magnitude = if let Some(t) = back {
                            (Q::from(i32::from(a == b)) - Q::from(t * &mid)).abs() + t.clone().abs() * width
                        } else {
                            mid.abs() + width
                        };
                        (i * dim + b, -magnitude)
                    })
                    .collect();
                source.push(row);
            }
        }
        for (a, v) in source.iter().enumerate() {
            let mut row = v.clone();
            if let Some(t) = c.backward.get(a) {
                row.push((i * dim + a, Q::from(1)));
                row.push((j * dim + a, -t.clone().abs()));
            } else {
                row.push((j * dim + a, Q::from(1)));
            }
            rows.push(normalize(row));
        }
    }
    rows
}

fn dual_valid(rows: &[Row], size: usize, y: &[Q]) -> bool {
    if y.len() != rows.len() || y.iter().any(|v| *v < 0) || !y.iter().any(|v| *v > 0) {
        return false;
    }
    let mut sums = vec![Q::new(); size];
    for (row, w) in rows.iter().zip(y) {
        for (i, c) in row {
            sums[*i] += Q::from(c * w);
        }
    }
    sums.iter().all(|v| *v == 0)
}

fn reconstruct(values: &[f64], dyadic: bool) -> Option<Vec<Q>> {
    values
        .iter()
        .map(|&x| {
            if !x.is_finite() {
                return None;
            }
            if dyadic {
                Q::from_f64(x)
            } else {
                Some(Q::from(((x * 1_000_000_000.).round() as i64, 1_000_000_000)))
            }
        })
        .collect()
}

fn check(cells: &mut [Cell], polys: &[Vec<Term>], edges: &[[usize; 2]], values: &[Q]) -> Option<Q> {
    if values.len() != cells.len() * polys.len() || values.iter().any(|v| *v <= 0) {
        return None;
    }
    for (cell, row) in cells.iter_mut().zip(values.chunks_exact(polys.len())) {
        cell.error.clone_from_slice(row);
    }
    // Independent rational judge: enclose() on the full grid cells.
    Some(contraction(cells, polys, edges))
}

pub(super) enum ResultMetric {
    Weights(Q, Value),
    Obstruction(Value),
    Unknown,
}

pub(super) fn evaluate(
    input: &Value,
    cells: &mut [Cell],
    polys: &[Vec<Term>],
    edges: &[[usize; 2]],
) -> Result<ResultMetric, String> {
    let dim = polys.len();
    let size = cells.len() * dim;
    let weights = |q: Q, v: &[Q]| ResultMetric::Weights(q, json!(v.chunks_exact(dim).map(strings).collect::<Vec<_>>()));
    if input.is_array() {
        let table = array(input)?;
        if table.len() != cells.len() {
            return Err("one metric row per retained cell required".into());
        }
        let mut values = Vec::new();
        for row in table {
            values.extend(vector(row, dim)?);
        }
        let q = check(cells, polys, edges, &values).ok_or("strictly positive metric weights required")?;
        return Ok(weights(q, &values));
    }
    let rows = inequalities(cells, polys, edges);
    let obstruction = |y: &[Q]| ResultMetric::Obstruction(json!({"dual":strings(y)}));
    if let Some(obj) = input.as_object() {
        if obj.len() != 1 || !obj.contains_key("dual") {
            return Err("expected only a metric dual".into());
        }
        let y = vector(&input["dual"], rows.len())?;
        if !dual_valid(&rows, size, &y) {
            return Err("invalid metric dual".into());
        }
        return Ok(obstruction(&y));
    }
    if input != "search" {
        return Err("expected search, a metric table or a metric dual".into());
    }
    let mut pb =
        LpProblem { n_base: size, n_rows: rows.len(), psi: vec![0.; rows.len()], c: 0., l: vec![], form: Form::Margin };
    for (i, row) in rows.iter().enumerate() {
        for (j, c) in row {
            pb.l.push((i, *j, c.to_f64()));
        }
    }
    let solution = lp::solve_with(&pb, Engine::Auto, &Rules { max_doublings: 0, ..Rules::standard() });
    if solution.status != Status::Optimal {
        return Ok(ResultMetric::Unknown);
    }
    for dyadic in [false, true] {
        if let Some(v) = reconstruct(&solution.primal, dyadic) {
            if let Some(q) = check(cells, polys, edges, &v) {
                if q < 1 {
                    return Ok(weights(q, &v));
                }
            }
        }
        if let Some(y) = reconstruct(&solution.dual, dyadic) {
            if dual_valid(&rows, size, &y) {
                return Ok(obstruction(&y));
            }
        }
    }
    Ok(ResultMetric::Unknown)
}
