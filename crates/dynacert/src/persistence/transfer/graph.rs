//! Infer a transfer graph for a whole rectangle. The fixed grid is supplied
//! before discovery. Its cells are closed: contact is always a possible jump.
//! Once a small witness is found, contract differences on the ORIGINAL cells
//! to exclude trajectories outside the witness. No inclusion on the grid
//! and no disjointness of closed grid cells are assumed.
use super::{array, call, discover, enclose, polynomial, vector, Cell, Term, Q};
use serde_json::{json, Value};

#[path = "graph/metric.rs"]
mod metric;
#[path = "graph/secant.rs"]
mod secant;

fn grid(d: &Value, dim: usize, active: usize) -> Result<Vec<Cell>, String> {
    let domain = array(&d["domain"])?;
    let shape = array(&d["shape"])?;
    if domain.len() != dim || shape.len() != active {
        return Err("domain in full dimension and shape in active dimension required".into());
    }
    let mut count = 1;
    let mut axes = Vec::new();
    for (a, pair) in domain.iter().enumerate() {
        let v = vector(pair, 2)?;
        if v[0] >= v[1] || (a >= active && Q::from(&v[0] + &v[1]) != 0) {
            return Err("strict intervals required, symmetric about zero on omitted coordinates".into());
        }
        let size = if a < active {
            shape[a]
                .as_u64()
                .and_then(|v| usize::try_from(v).ok())
                .filter(|&k| k > 0 && k <= 1024 / count)
                .ok_or("expected 1 to 1024 grid cells")?
        } else {
            1
        };
        count *= size;
        axes.push((v[0].clone(), Q::from(&v[1] - &v[0]) / (2 * size), size));
    }
    let mut cells = Vec::with_capacity(count);
    for id in 0..count {
        let mut center = Vec::new();
        let mut radius = Vec::new();
        let mut stride = count;
        for (lo, r, size) in &axes {
            stride /= *size;
            center.push(Q::from(r * (2 * ((id / stride) % size) + 1)) + lo);
            radius.push(r.clone());
        }
        cells.push(Cell { center, radius, backward: vec![], error: vec![Q::new(); dim] });
    }
    Ok(cells)
}

// Positive separation in ONE active coordinate excludes the jump for both
// maps. Keep the minimum positive gap, if any, for approximate paths.
fn envelope(cells: &[Cell], polys: &[Vec<Term>], active: usize) -> (Vec<Vec<bool>>, Option<Q>) {
    let mut adj = vec![vec![false; cells.len()]; cells.len()];
    let mut gap = None::<Q>;
    for (i, src) in cells.iter().enumerate() {
        let rows: Vec<_> = (0..active).map(|a| enclose(&polys[a], src, a)).collect();
        for (j, dst) in cells.iter().enumerate() {
            let sep = rows.iter().enumerate().fold(Q::new(), |v, (a, row)| {
                v.max(Q::from(&row.value - &dst.center[a]).abs() - &row.span - &dst.radius[a])
            });
            if sep > 0 {
                gap = Some(match gap {
                    Some(prev) => prev.min(sep),
                    None => sep,
                });
            } else {
                adj[i][j] = true;
            }
        }
    }
    (adj, gap)
}

// Simultaneous pruning, including chains between cycles in the retained
// graph. A finite path can only lose at most 'rounds' symbols at each end.
fn prune(adj: &[Vec<bool>]) -> (Vec<usize>, usize) {
    let n = adj.len();
    let mut incoming = vec![0usize; n];
    let mut outgoing = vec![0usize; n];
    for (i, row) in adj.iter().enumerate() {
        for (j, &edge) in row.iter().enumerate() {
            if edge {
                incoming[j] += 1;
                outgoing[i] += 1;
            }
        }
    }
    let mut present = vec![true; n];
    let mut rounds = 0;
    loop {
        let removed: Vec<_> = (0..n).filter(|&i| present[i] && (incoming[i] == 0 || outgoing[i] == 0)).collect();
        if removed.is_empty() {
            break;
        }
        rounds += 1;
        for i in removed {
            present[i] = false;
            for j in 0..n {
                if adj[i][j] {
                    incoming[j] -= 1;
                }
                if adj[j][i] {
                    outgoing[j] -= 1;
                }
            }
        }
    }
    ((0..n).filter(|&i| present[i]).collect(), rounds)
}

// enclose uses radius for derivative widths, error for the input weights of
// the Lipschitz estimate. Use all coordinates even for the projected map.
fn contraction(cells: &[Cell], polys: &[Vec<Term>], edges: &[[usize; 2]]) -> Q {
    let mut q = Q::new();
    let mut outgoing = vec![vec![]; cells.len()];
    for &[i, j] in edges {
        outgoing[i].push(j);
    }
    for (i, src) in cells.iter().enumerate() {
        for (a, poly) in polys.iter().enumerate() {
            let lip = enclose(poly, src, a).error;
            for &j in &outgoing[i] {
                let w = &cells[j].error[a];
                let ratio = if let Some(t) = src.backward.get(a) {
                    (lip.clone() + t.clone().abs() * w) / &src.error[a]
                } else {
                    Q::from(&lip / w)
                };
                q = q.max(ratio);
            }
        }
    }
    q
}

fn strings(v: &[Q]) -> Vec<String> {
    v.iter().map(ToString::to_string).collect()
}

pub(super) fn run(d: &Value) -> Result<Value, String> {
    if d.as_object().ok_or("object expected")?.keys().any(|k| {
        !matches!(
            k.as_str(),
            "active"
                | "weights"
                | "map"
                | "domain"
                | "shape"
                | "witness"
                | "inner_caps"
                | "outer_metric"
                | "outer_steps"
                | "outer_noise"
        )
    }) {
        return Err("unsupported transfer_graph field".into());
    }
    let map = array(&d["map"])?;
    let dim = map.len();
    let active = d["active"]
        .as_u64()
        .and_then(|v| usize::try_from(v).ok())
        .filter(|&v| v > 0 && v <= dim)
        .ok_or("invalid active dimension")?;
    let weights = vector(&d["weights"], dim)?;
    if weights.iter().any(|w| *w < 0) {
        return Err("nonnegative coordinate weights required".into());
    }
    let refinement = secant::Options::parse(d)?;
    let polys = map.iter().map(|p| polynomial(p, dim)).collect::<Result<Vec<_>, _>>()?;
    let cells = grid(d, dim, active)?;
    // One optional vector of local caps chosen before the LP, on the same
    // centres. The envelope and outer Jacobians always use the whole grid.
    let inner = d.get("inner_caps").map(|v| vector(v, dim)).transpose()?;
    if inner.as_ref().is_some_and(|r| r.iter().zip(&cells[0].radius).any(|(x, y)| *x <= 0 || x > y)) {
        return Err("inner caps must be positive and within grid radii".into());
    }
    let (adj, gap) = envelope(&cells, &polys, active);
    let (ids, rounds) = prune(&adj);
    let mut edges = vec![];
    for (s, &i) in ids.iter().enumerate() {
        for (t, &j) in ids.iter().enumerate() {
            if adj[i][j] {
                edges.push([s, t]);
            }
        }
    }
    let mut out = json!({"scope":"two_sided_orbits_in_domain","outcome":"not_concluded",
        "grid_cells":cells.len(),"retained":ids,"edges":edges,"pruning_rounds":rounds,
        "exclusion_gap":gap.map(|v| v.to_string()),"subdivisions":0});
    if ids.is_empty() {
        if d.get("witness").is_some() || d.get("outer_metric").is_some() || refinement.is_some() {
            return Err("empty graph needs no local witness, refinement or metric".into());
        }
        out["outcome"] = json!("proved");
        out["empty"] = json!(true);
        out["exit_steps_upper"] = json!(cells.len());
        return Ok(out);
    }
    let centers: Vec<_> = ids.iter().map(|&i| strings(&cells[i].center)).collect();
    let caps: Vec<_> = ids.iter().map(|&i| strings(inner.as_ref().unwrap_or(&cells[i].radius))).collect();
    let request = json!({"active":active,"map":d["map"],"weights":d["weights"],
        "centers":centers,"caps":caps,"edges":edges});
    let witness = if let Some(w) = d.get("witness") {
        w.clone()
    } else {
        let proposal = discover(&request)?;
        if proposal["outcome"] != "proved" {
            out["reason"] = json!("no local certificate");
            out["discovery"] = proposal;
            return Ok(out);
        }
        proposal["witness"].clone()
    };
    if witness
        .as_object()
        .ok_or("expected a transfer witness")?
        .keys()
        .any(|k| !matches!(k.as_str(), "active" | "weights" | "map" | "edges" | "boxes" | "certificate"))
        || ["active", "weights", "map", "edges"].iter().any(|&k| witness[k] != request[k])
        || !witness["certificate"].is_object()
    {
        return Err(
            "witness must match map, weights, active dimension and inferred edges and include a certificate".into()
        );
    }
    let boxes = array(&witness["boxes"])?;
    if boxes.len() != ids.len() {
        return Err("witness must use all retained cells".into());
    }
    let report = call(&witness)?;
    if report["outcome"] != "proved" {
        out["reason"] = json!("local witness refused");
        out["refusal"] = report;
        return Ok(out);
    }
    let mut outer = Vec::new();
    for (&id, b) in ids.iter().zip(boxes) {
        let cap = &cells[id];
        let r = vector(&b["radius"], dim)?;
        if vector(&b["center"], dim)? != cap.center
            || r.iter().zip(inner.as_ref().unwrap_or(&cap.radius)).any(|(x, y)| x > y)
        {
            return Err("witness must use retained centers and radii within local caps".into());
        }
        let u = array(&b["backward"])?.len();
        outer.push(Cell {
            center: cap.center.clone(),
            radius: cap.radius.clone(),
            backward: vector(&b["backward"], u)?,
            error: r,
        });
    }
    let small = contraction(&outer, &polys, &edges);
    let local_radii = refinement.as_ref().map(|_| outer.iter().map(|c| c.error.clone()).collect::<Vec<_>>());
    for cell in &mut outer {
        cell.error.clone_from(&cell.radius);
    }
    let large = contraction(&outer, &polys, &edges);
    let default_metric = json!("search");
    let mut metric_input = d.get("outer_metric");
    if let (Some(opts), Some(local)) = (&refinement, local_radii) {
        out["secant"] = opts.prepare(&mut outer, &polys, &edges, local, rounds);
        metric_input.get_or_insert(&default_metric);
    }
    let (ratio, metric) = if let Some(input) = metric_input {
        out["witness_ratio"] = json!(small.to_string());
        out["grid_ratio"] = json!(large.to_string());
        out["witness"] = witness.clone();
        match metric::evaluate(input, &mut outer, &polys, &edges)? {
            metric::ResultMetric::Weights(q, table) => {
                out["outer_metric"] = table;
                (q, "independent")
            }
            metric::ResultMetric::Obstruction(dual) => {
                out["outer_metric"] = dual;
                out["reason"] = json!("no strict diagonal metric for these rows");
                return Ok(out);
            }
            metric::ResultMetric::Unknown => {
                out["reason"] = json!("no verified metric proposal");
                return Ok(out);
            }
        }
    } else if small <= large {
        (small, "witness")
    } else {
        (large, "grid")
    };
    out["outer_ratio"] = json!(ratio.to_string());
    out["metric"] = json!(metric);
    if ratio >= 1 {
        out["reason"] = if refinement.is_some() {
            json!("no strict secant contraction")
        } else {
            json!("no strict contraction on retained grid cells")
        };
        return Ok(out);
    }
    if refinement.is_some() {
        out["outer_finite_constants"] = secant::finite_constants(&outer, &weights, &ratio);
    }
    out["outcome"] = json!("proved");
    out["empty"] = json!(false);
    out["witness"] = witness;
    out["report"] = report;
    Ok(out)
}
