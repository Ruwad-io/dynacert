//! Compare arbitrary orbits in the retained cells with their already proved
//! local lifts. A quadratic map has exact secants at the arithmetic midpoint.
//! Radius bounds are propagated by the orbit equations, with no subdivision.
use super::{enclose, strings, Cell, Term, Q};
use crate::api::q;
use serde_json::{json, Value};

const GRID: u32 = 1_000_000_000;
type Table = Vec<Vec<Q>>;

pub(super) struct Options {
    steps: usize,
    noise: Q,
}

impl Options {
    pub(super) fn parse(d: &Value) -> Result<Option<Self>, String> {
        let Some(raw) = d.get("outer_steps") else {
            if d.get("outer_noise").is_some() {
                return Err("outer_noise requires outer_steps".into());
            }
            return Ok(None);
        };
        let steps = raw.as_u64().filter(|k| *k <= 64).ok_or("outer_steps must be an integer from 0 to 64")?;
        let noise = d.get("outer_noise").map(q).transpose()?.unwrap_or_default();
        if noise < 0 {
            return Err("nonnegative outer_noise required".into());
        }
        Ok(Some(Self { steps: steps as usize, noise }))
    }

    // One table for arbitrary orbits, a separate one for the local lift.
    // The local lift satisfies its equations exactly, even for noisy data.
    pub(super) fn prepare(
        &self,
        cells: &mut [Cell],
        polys: &[Vec<Term>],
        edges: &[[usize; 2]],
        mut inner: Table,
        rounds: usize,
    ) -> Value {
        let mut outer: Table = cells.iter().map(|c| c.radius.clone()).collect();
        for _ in 0..self.steps {
            let outer_changed = propagate(cells, polys, edges, &mut outer, &self.noise);
            let inner_changed = propagate(cells, polys, edges, &mut inner, &Q::new());
            if !outer_changed && !inner_changed {
                break;
            }
        }
        // Only now replace the derivative widths used by metric::evaluate.
        // Cell centres, backward factors, graph and witness are unchanged.
        for ((cell, s), t) in cells.iter_mut().zip(&outer).zip(&inner) {
            for ((width, a), b) in cell.radius.iter_mut().zip(s).zip(t) {
                *width = Q::from(a + b) / 2;
            }
        }
        json!({"steps":self.steps,"noise":self.noise.to_string(),"trim":rounds+self.steps,"grid":GRID,
            "outer":outer.iter().map(|s|strings(s)).collect::<Vec<_>>(),
            "inner":inner.iter().map(|t|strings(t)).collect::<Vec<_>>(),
            "midpoint":cells.iter().map(|c|strings(&c.radius)).collect::<Vec<_>>()})
    }
}

// For radius s, enclose at s/2 with input weight s gives the variation from
// the centre (exact Taylor factor 1/2 for the quadratic terms). Keep the max
// over every compatible edge BEFORE intersecting with the previous bound.
fn propagate(cells: &[Cell], polys: &[Vec<Term>], edges: &[[usize; 2]], table: &mut Table, noise: &Q) -> bool {
    let rows: Vec<_> = cells
        .iter()
        .zip(&*table)
        .map(|(c, s)| {
            let half = Cell {
                center: c.center.clone(),
                radius: s.iter().map(|r| r.clone() / 2).collect(),
                backward: c.backward.clone(),
                error: s.clone(),
            };
            polys.iter().enumerate().map(|(a, p)| enclose(p, &half, a)).collect::<Vec<_>>()
        })
        .collect();
    let mut next = vec![vec![Q::new(); polys.len()]; cells.len()];
    for &[i, j] in edges {
        for (a, row) in rows[i].iter().enumerate() {
            let offset = Q::from(&row.value - &cells[j].center[a]).abs() + noise;
            let (v, value) = match cells[i].backward.get(a) {
                Some(t) => (i, t.clone().abs() * (offset + &table[j][a]) + &row.error),
                None => (j, offset + &row.error),
            };
            if value > next[v][a] {
                next[v][a] = value;
            }
        }
    }
    let mut changed = false;
    for ((s, values), c) in table.iter_mut().zip(next).zip(cells) {
        for ((old, value), radius) in s.iter_mut().zip(values).zip(&c.radius) {
            // Fixed outward rounding avoids exponential denominator growth.
            // Zero is a valid orbital radius, never a metric denominator.
            let rounded = (value * GRID / radius).ceil() * radius / GRID;
            if rounded < *old {
                *old = rounded;
                changed = true;
            }
        }
    }
    changed
}

// The metric judge has installed the checked positive weights in error.
// The two orbit bounds sum to twice the current (midpoint) radius.
pub(super) fn finite_constants(cells: &[Cell], weights: &[Q], ratio: &Q) -> Value {
    let (mut width, mut diameter, mut factor) = (Q::new(), Q::new(), Q::new());
    for cell in cells {
        width = width.max(weights.iter().zip(&cell.error).map(|(w, r)| Q::from(w * r)).sum::<Q>());
        for (a, w) in cell.error.iter().enumerate() {
            let tau = cell.backward.get(a).cloned().unwrap_or_else(|| Q::from(1));
            factor = factor.max(tau.abs() / w);
            diameter = diameter.max(Q::from(&cell.radius[a] * 2u32) / w);
        }
    }
    let gap = Q::from(1) - ratio;
    let boundary = width.clone() * &diameter * 2u32 / &gap;
    let defect_cost = width.clone() * &factor * 2u32 / &gap / &gap;
    json!({"weighted_norm":width.to_string(),"diameter":diameter.to_string(),"factor":factor.to_string(),
        "boundary":boundary.to_string(),"defect_cost":defect_cost.to_string()})
}
