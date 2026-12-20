//! Compare complete trajectories of a quadratic map and its coordinate projection.
//! A forward/backward contraction produces a unique lift for each two-sided path.
//! Disjoint projected boxes and exclusion of all missing edges give the converse.
//! The transfer is local to these boxes, for the supplied map itself.
use super::transition::{check_graph, cycle_certificate};
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};
use std::collections::BTreeMap;

mod discover;
#[path = "transfer/graph.rs"]
mod inference;

pub(crate) fn discover(d: &Value) -> Result<Value, String> {
    discover::run(d)
}

pub(crate) fn infer_graph(d: &Value) -> Result<Value, String> {
    inference::run(d)
}

const SCOPE: &str = "two_sided_orbits_in_boxes";
type Term = (Q, Vec<usize>);

fn array(v: &Value) -> Result<&[Value], String> {
    v.as_array().map(Vec::as_slice).ok_or_else(|| "expected an array".into())
}

fn vector(v: &Value, size: usize) -> Result<Vec<Q>, String> {
    let a = array(v)?;
    if a.len() != size {
        return Err("dimension mismatch".into());
    }
    a.iter().map(q).collect()
}

fn index(x: &Value, n: usize) -> Result<usize, String> {
    x.as_u64().and_then(|i| usize::try_from(i).ok()).filter(|&i| i < n).ok_or_else(|| "invalid index".into())
}

fn polynomial(v: &Value, d: usize) -> Result<Vec<Term>, String> {
    let mut terms = Vec::new();
    for term in array(v)? {
        let [a, variables] = array(term)? else {
            return Err("expected [coefficient, indices]".into());
        };
        let vars = array(variables)?;
        if vars.len() > 2 {
            return Err("degree above two".into());
        }
        let indices = vars.iter().map(|x| index(x, d)).collect::<Result<_, _>>()?;
        terms.push((q(a)?, indices));
    }
    Ok(terms)
}

struct Cell {
    center: Vec<Q>,
    radius: Vec<Q>,
    backward: Vec<Q>,
    error: Vec<Q>,
}

impl Cell {
    fn parse(v: &Value, d: usize, active: usize, u: usize) -> Result<Self, String> {
        let center = vector(&v["center"], d)?;
        let radius = vector(&v["radius"], d)?;
        let backward = vector(&v["backward"], u)?;
        let mut error = vector(&v["error"], active)?;
        if center[active..].iter().any(|x| *x != 0) {
            return Err("omitted coordinates must be centered at zero".into());
        }
        if radius.iter().any(|x| *x <= 0) || backward.iter().any(|x| *x == 0) || error.iter().any(|x| *x < 0) {
            return Err("positive radii, nonzero backward factors and nonnegative errors required".into());
        }
        // On omitted modes the reduced trajectory is zero.
        error.extend_from_slice(&radius[active..]);
        Ok(Self { center, radius, backward, error })
    }
}

struct Row {
    value: Q,     // F_a(center)
    span: Q,      // radius of an enclosure of F_a on the source cell
    variation: Q, // derivative bound for the forward or backward update, at the source only
    error: Q,     // same linear bound applied to the proposed trajectory errors
}

// Derivatives are affine. Keep the signed midpoint until after subtracting the
// preconditioned Jacobian from the identity. Repeated indices contribute twice.
fn linearize(terms: &[Term], cell: &Cell) -> (Q, BTreeMap<usize, (Q, Q)>) {
    let mut value = Q::new();
    let mut derivative = BTreeMap::<usize, (Q, Q)>::new();
    for (c, vars) in terms {
        let mut term = c.clone();
        for &i in vars {
            term *= &cell.center[i];
        }
        value += term;
        for (k, &i) in vars.iter().enumerate() {
            let (mid, width) = derivative.entry(i).or_default();
            if vars.len() == 1 {
                *mid += c;
            } else {
                let j = vars[1 - k];
                *mid += Q::from(c * &cell.center[j]);
                *width += c.clone().abs() * &cell.radius[j];
            }
        }
    }
    (value, derivative)
}

fn enclose(terms: &[Term], cell: &Cell, a: usize) -> Row {
    let (value, mut derivative) = linearize(terms, cell);
    let factor = cell.backward.get(a);
    if factor.is_some() {
        derivative.entry(a).or_default();
    }
    let (mut span, mut variation, mut error) = (Q::new(), Q::new(), Q::new());
    for (i, (mid, width)) in derivative {
        let lip = mid.clone().abs() + &width;
        span += Q::from(&lip * &cell.radius[i]);
        let adj = if let Some(t) = factor {
            (Q::from(i32::from(i == a)) - Q::from(t * &mid)).abs() + t.clone().abs() * width
        } else {
            lip
        };
        variation += Q::from(&adj * &cell.radius[i]);
        error += adj * &cell.error[i];
    }
    Row { value, span, variation, error }
}

fn graph(d: &Value, n: usize) -> Result<Vec<Vec<bool>>, String> {
    let mut adj = vec![vec![false; n]; n];
    let mut incoming = vec![false; n];
    for edge in array(&d["edges"])? {
        let [source, target] = array(edge)? else {
            return Err("expected an edge pair".into());
        };
        let (i, j) = (index(source, n)?, index(target, n)?);
        if std::mem::replace(&mut adj[i][j], true) {
            return Err("duplicate edge".into());
        }
        incoming[j] = true;
    }
    if incoming.contains(&false) || adj.iter().any(|row| !row.contains(&true)) {
        return Err("every vertex needs a predecessor and a successor".into());
    }
    Ok(adj)
}

fn refusal(reason: &str, i: usize, j: usize, row: Option<usize>) -> Value {
    json!({"scope":SCOPE,"outcome":"not_concluded","reason":reason,"source":i,"target":j,"row":row})
}

// Use the existing exact cycle routine on the NEGATIVE of the error.
// Its dual potential gives e_i <= mean_error + p_i - p_j on every edge.
fn average(adj: &[Vec<bool>], costs: &[Q], certificate: Option<&Value>) -> Result<Value, String> {
    let n = costs.len();
    let cert = if let Some(c) = certificate {
        c.clone()
    } else {
        let mut edges = Vec::new();
        for (i, row) in adj.iter().enumerate() {
            for (j, &edge) in row.iter().enumerate() {
                if edge {
                    edges.push((i, j, costs[i].clone()));
                }
            }
        }
        cycle_certificate(n, &edges)?
    };
    let mean = -check_graph(n, &cert, |i, j| adj[i][j].then(|| -costs[i].clone()))?;
    let p = vector(&cert["potential"], n)?;
    let span = Q::from(p.iter().max().ok_or("empty graph")? - p.iter().min().ok_or("empty graph")?);
    Ok(json!({"scope":SCOPE,"outcome":"proved","certificate":cert,"mean_error":mean.to_string(),
        "potential_span":span.to_string(),"point_error":costs.iter().max().ok_or("empty costs")?.to_string(),
        "vertex_errors":costs.iter().map(ToString::to_string).collect::<Vec<_>>()}))
}

pub(crate) fn call(d: &Value) -> Result<Value, String> {
    let map = array(&d["map"])?;
    let dim = map.len();
    let active = d["active"]
        .as_u64()
        .and_then(|n| usize::try_from(n).ok())
        .filter(|&n| n > 0 && n <= dim)
        .ok_or("invalid active dimension")?;
    let weights = vector(&d["weights"], dim)?;
    if weights.iter().any(|w| *w < 0) {
        return Err("nonnegative coordinate weights required".into());
    }
    let boxes = array(&d["boxes"])?;
    if boxes.is_empty() || boxes.len() > 1024 {
        return Err("expected 1 to 1024 boxes".into());
    }
    let u = array(&boxes[0]["backward"])?.len();
    if u > active {
        return Err("backward coordinates must be active".into());
    }
    let cells = boxes.iter().map(|b| Cell::parse(b, dim, active, u)).collect::<Result<Vec<_>, _>>()?;
    let polys = map.iter().map(|p| polynomial(p, dim)).collect::<Result<Vec<_>, _>>()?;
    let adj = graph(d, cells.len())?;
    let mut contraction = Q::new();
    let mut costs = Vec::new();
    for (i, src) in cells.iter().enumerate() {
        let rows: Vec<_> = polys.iter().enumerate().map(|(a, p)| enclose(p, src, a)).collect();
        costs.push(weights.iter().zip(&src.error).map(|(w, e)| Q::from(w * e)).sum::<Q>());
        for (j, dst) in cells.iter().enumerate() {
            if i < j
                && !(0..active)
                    .any(|a| Q::from(&src.center[a] - &dst.center[a]).abs() > Q::from(&src.radius[a] + &dst.radius[a]))
            {
                return Ok(refusal("overlapping projections", i, j, None));
            }
            if !adj[i][j] {
                // Active coordinates alone must exclude a jump for both maps.
                if !(0..active)
                    .any(|a| Q::from(&rows[a].value - &dst.center[a]).abs() > Q::from(&rows[a].span + &dst.radius[a]))
                {
                    return Ok(refusal("missing edge not excluded", i, j, None));
                }
                continue;
            }
            for (a, row) in rows.iter().enumerate() {
                let mut offset = Q::from(&row.value - &dst.center[a]).abs();
                let mut variation = row.variation.clone();
                let mut error = row.error.clone();
                let target = if let Some(t) = src.backward.get(a) {
                    let step = t.clone().abs();
                    offset *= &step;
                    variation += Q::from(&step * &dst.radius[a]);
                    error += step * &dst.error[a];
                    src
                } else {
                    dst
                };
                let radius = &target.radius[a];
                if variation >= *radius {
                    return Ok(refusal("no strict contraction", i, j, Some(a)));
                }
                if offset + &variation > *radius {
                    return Ok(refusal("outside box", i, j, Some(a)));
                }
                if a < active && error > target.error[a] {
                    return Ok(refusal("projection error too small", i, j, Some(a)));
                }
                contraction = contraction.max(variation / radius);
            }
        }
    }
    let mut out = average(&adj, &costs, d.get("certificate"))?;
    let mut radius = Q::new();
    let mut factor = Q::new();
    for cell in &cells {
        radius = radius.max(weights.iter().zip(&cell.radius).map(|(w, r)| Q::from(w * r)).sum());
        for (a, r) in cell.radius.iter().enumerate() {
            let t = cell.backward.get(a).cloned().unwrap_or_else(|| Q::from(1));
            factor = factor.max(t.abs() / r);
        }
    }
    let gap = Q::from(1) - &contraction;
    let boundary = radius.clone() * 4u32 / &gap;
    let penalty = radius.clone() * &factor * 2u32 / &gap / &gap;
    out["finite_constants"] = json!({"weighted_radius":radius.to_string(),"factor":factor.to_string(),
        "boundary":boundary.to_string(),"defect_cost":penalty.to_string()});
    if let Some(path) = d.get("path") {
        let points = array(path)?.iter().map(|p| vector(p, dim)).collect::<Result<Vec<_>, _>>()?;
        if points.len() < 2 {
            return Err("at least two points required".into());
        }
        let mut code = Vec::<usize>::new();
        for point in &points {
            let i = cells
                .iter()
                .position(|c| (0..dim).all(|a| Q::from(&point[a] - &c.center[a]).abs() <= c.radius[a]))
                .ok_or("point outside certified boxes")?;
            if code.last().is_some_and(|&j| !adj[j][i]) {
                return Err("inadmissible finite path".into());
            }
            code.push(i);
        }
        let mut total = Q::new();
        let mut maximum = Q::new();
        for step in points.windows(2) {
            let mut defect = Q::new();
            for (a, terms) in polys.iter().enumerate() {
                let val: Q = terms.iter().map(|(c, vars)| vars.iter().fold(c.clone(), |v, &i| v * &step[0][i])).sum();
                defect = defect.max((val - &step[1][a]).abs());
            }
            maximum = maximum.max(defect.clone());
            total += defect;
        }
        let n = points.len() - 1;
        let mean = total / n;
        let periodic = points[0] == points[n];
        let loss = if periodic {
            // The periodic extension has no boundary defect. Apply the
            // sup norm contraction to it and take the better mean bound.
            (radius.clone() * factor * maximum / &gap).min(penalty * &mean)
        } else {
            boundary / n + penalty * &mean
        };
        let projection = q(&out["mean_error"])? + if periodic { Q::new() } else { q(&out["potential_span"])? / n };
        let cost = (loss + projection).min(radius * 2u32);
        out["path"] = json!({"steps":n,"code":code,"periodic_extension":periodic,
             "mean_defect":mean.to_string(),"mean_distance_upper":cost.to_string()});
    }
    out["contraction"] = json!(contraction.to_string());
    out["active"] = json!(active);
    out["dimension"] = json!(dim);
    Ok(out)
}
