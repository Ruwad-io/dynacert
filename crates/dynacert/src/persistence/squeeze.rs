//! GR compression on [-1,1]^d. Each coordinate of the map is an affine
//! function clipped to [-1,1]. Costs are affine without clipping.
//! Input rows are [bias, [[zero_based_index, coefficient], ...]].
//! At each level enclose every cell image with disturbance in the cube,
//! then cover that enclosure by smaller cubes. No sampled coverage premise.
pub mod lift;
use super::transition::{check_graph, cycle_certificate};
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};
use std::collections::BTreeSet;

type Point = Vec<Q>;
type Interval = (Q, Q);

struct Rules {
    max_cells: usize,
    max_entries: usize,
    max_depth: usize,
}
impl Rules {
    fn standard() -> Self {
        // Bound the quadratic Karp table, coordinates in one cover and depth separately.
        Self { max_cells: 1024, max_entries: 1_048_576, max_depth: 64 }
    }
}
struct Row {
    bias: Q,
    terms: Vec<(usize, Q)>,
    lip: Q,
}
impl Row {
    fn parse(v: &Value, n: usize) -> Result<Self, String> {
        let row = v.as_array().filter(|x| x.len() == 2).ok_or("expected [bias, terms]")?;
        let mut terms = Vec::new();
        let mut lip = Q::new();
        for term in row[1].as_array().ok_or("expected sparse terms")? {
            let kv = term.as_array().filter(|x| x.len() == 2).ok_or("invalid sparse term")?;
            let i =
                kv[0].as_u64().and_then(|i| usize::try_from(i).ok()).filter(|&i| i < n).ok_or("invalid coordinate")?;
            let a = q(&kv[1])?;
            lip += a.clone().abs();
            terms.push((i, a));
        }
        Ok(Self { bias: q(&row[0])?, terms, lip })
    }
    fn eval(&self, x: &Point) -> Q {
        let mut y = self.bias.clone();
        for (i, c) in &self.terms {
            y += Q::from(c * &x[*i]);
        }
        y
    }
    fn interval(&self, x: &Point, h: &Q, noise: &Q) -> Interval {
        let v = self.eval(x);
        let width = Q::from(&self.lip * h);
        let clip = |v: Q| v.max(Q::from(-1)).min(Q::from(1));
        (clip(clip(Q::from(&v - &width)) - noise), clip(clip(v + width) + noise))
    }
}
fn cover(rows: &[Row], noise: &Q, resolution: &Q, rules: &Rules) -> Result<(Vec<Point>, Q, Vec<usize>, usize), String> {
    let d = rows.len();
    let limit = rules.max_cells.min(rules.max_entries / d);
    let mut centers = vec![vec![Q::new(); d]];
    let mut h = Q::from(1);
    let mut counts = vec![1];
    let mut max_split = 0;
    while &h > resolution {
        if counts.len() > rules.max_depth {
            return Err("resolution exceeds depth budget".into());
        }
        let mut next = BTreeSet::new();
        for x in &centers {
            let mut size = 1usize;
            let mut split = 0;
            let mut grid = Vec::with_capacity(d);
            for row in rows {
                let (lo, hi) = row.interval(x, &h, noise);
                let width = hi - &lo;
                // Child diameter is h. Equal subdivisions place every center in the cube.
                let count = (Q::from(&width / &h)).ceil().numer().to_usize().ok_or("cover too large")?.max(1);
                size = size.checked_mul(count).filter(|&s| s <= limit).ok_or("local cover exceeds budget")?;
                if count > 1 {
                    split += 1;
                }
                grid.push((lo, width / count, count));
            }
            max_split = max_split.max(split);
            for mut j in 0..size {
                let mut point = Vec::with_capacity(d);
                for (lo, step, count) in &grid {
                    let k = j % count;
                    j /= count;
                    point.push(Q::from(step * (2 * k + 1)) / 2 + lo);
                }
                next.insert(point);
                if next.len() > limit {
                    return Err("global cover exceeds budget".into());
                }
            }
        }
        centers = next.into_iter().collect();
        counts.push(centers.len());
        h /= 2;
    }
    Ok((centers, h, counts, max_split))
}

/// Search and verification share exact outer enclosures. Verification rebuilds
/// the cover and all edges and checks the supplied dual and primal witnesses.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard();
    let map =
        d["map"].as_array().filter(|x| !x.is_empty() && x.len() <= rules.max_entries).ok_or("invalid map dimension")?;
    let dim = map.len();
    let rows = map.iter().map(|v| Row::parse(v, dim)).collect::<Result<Vec<_>, _>>()?;
    let cost = Row::parse(&d["cost"], dim)?;
    let noise = q(&d["noise"])?;
    let eps = q(&d["resolution"])?;
    if noise < 0 || eps <= 0 || eps > 1 {
        return Err("require noise >= 0 and 0 < resolution <= 1".into());
    }
    let task = d["task"].as_str().ok_or("missing task")?;
    if !matches!(task, "search" | "verify") {
        return Err("task must be search or verify".into());
    }
    let (centers, h, counts, split) = cover(&rows, &noise, &eps, &rules)?;
    let n = centers.len();
    let loss = Q::from(&cost.lip * &h);
    let weights: Vec<_> = centers.iter().map(|x| cost.eval(x) - &loss).collect();
    let mut adj = vec![vec![false; n]; n];
    let mut edges = Vec::new();
    let mut edge_count = 0usize;
    for (i, x) in centers.iter().enumerate() {
        let image: Vec<_> = rows
            .iter()
            .map(|row| {
                let (lo, hi) = row.interval(x, &h, &noise);
                (lo - &h, hi + &h)
            })
            .collect();
        for (j, y) in centers.iter().enumerate() {
            if image.iter().zip(y).all(|((lo, hi), z)| lo <= z && z <= hi) {
                adj[i][j] = true;
                edge_count += 1;
                if task == "search" {
                    edges.push((i, j, Q::from(-&weights[i])));
                }
            }
        }
    }
    let cert = if task == "search" { cycle_certificate(n, &edges)? } else { d["certificate"].clone() };
    let alpha = check_graph(n, &cert, |i, j| adj[i][j].then(|| weights[i].clone()))?;
    let lip = rows.iter().map(|r| &r.lip).max().ok_or("empty map")?;
    let radius = (Q::from(lip + 1) * &h) + &noise;
    let upper = Q::from(&alpha + &loss);
    let outcome = if alpha >= 0 { "proved" } else { "not_concluded" };
    Ok(json!({
        "scope":"clipped_affine_cube_liminf_nonnegative","outcome":outcome,
        "dimension":dim,"cover_sizes":counts,"max_split_coordinates":split,
        "cell_radius":h.to_string(),"edges":edge_count,
        "noise":noise.to_string(),"lower":alpha.to_string(),
        "periodic_radius":radius.to_string(),"periodic_upper":upper.to_string(),
        "certificate":cert,
        "limits":{"cells":rules.max_cells,"coordinates":rules.max_entries,"depth":rules.max_depth}
    }))
}
