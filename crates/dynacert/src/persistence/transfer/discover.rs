//! Discover a transfer witness at supplied centres, with individual radius caps.
//! One cycle forces the forward/backward split. The LP is only a proposal:
//! every accepted witness can be checked by transfer_bound without an LP.
use super::{array, call, enclose, graph, linearize, polynomial, vector, Cell, Term, Q, SCOPE};
use crate::lp::{self, Engine, Form, LpProblem, Rules, Status};
use serde_json::{json, Value};
use std::collections::BTreeMap;

const GRID: u32 = 1_000_000_000;
const STEPS: usize = 12;

fn strings(v: &[Q]) -> Vec<String> {
    v.iter().map(ToString::to_string).collect()
}

fn cycle(adj: &[Vec<bool>]) -> Result<Vec<usize>, String> {
    let n = adj.len();
    let mut seen = vec![n; n];
    let mut walk = Vec::new();
    let mut i = 0;
    while seen[i] == n {
        seen[i] = walk.len();
        walk.push(i);
        i = adj[i].iter().position(|&e| e).ok_or("missing successor")?;
    }
    Ok(walk[seen[i]..].to_vec())
}

struct Jet {
    value: Q,
    diagonal: Q,
    // At the supplied cap, absolute derivative upper bounds, one per variable.
    lip: BTreeMap<usize, Q>,
}

impl Jet {
    fn new(poly: &[Term], cell: &Cell, a: usize) -> Self {
        let (value, jac) = linearize(poly, cell);
        let diagonal = jac.get(&a).map(|p| p.0.clone()).unwrap_or_default();
        let lip = jac.into_iter().map(|(b, (m, w))| (b, m.abs() + w)).collect();
        Self { value, diagonal, lip }
    }
}

// One row in the variables z_ia = radius_ia / cap_ia. Merge repeated
// columns before calling HiGHS (including cancellations on self loops).
fn add_row(pb: &mut LpProblem, constant: Q, entries: Vec<(usize, Q)>) {
    let mut terms = BTreeMap::<usize, Q>::new();
    for (col, value) in entries {
        *terms.entry(col).or_default() += value;
    }
    let scale = terms.values().fold(constant.clone().abs(), |s, x| s.max(x.clone().abs()));
    let scale = if scale == 0 { Q::from(1) } else { scale };
    pb.psi.push((constant / &scale).to_f64());
    for (col, value) in terms {
        if value != 0 {
            pb.l.push((pb.n_rows, col, (value / &scale).to_f64()));
        }
    }
    pb.n_rows += 1;
}

// For separation choose the active coordinate maximising distance / full width
// at the caps. This choice is sufficient only. None means zero gap at centres.
fn separate(pb: &mut LpProblem, i: usize, j: usize, cells: &[Cell], images: Option<&[Jet]>, active: usize) -> bool {
    let dim = cells[i].radius.len();
    let mut best = Q::new();
    let mut row = None;
    for a in 0..active {
        let mut terms = vec![(j * dim + a, -cells[j].radius[a].clone())];
        let value = if let Some(jets) = images {
            for (&b, v) in &jets[a].lip {
                terms.push((i * dim + b, -Q::from(v * &cells[i].radius[b])));
            }
            &jets[a].value
        } else {
            terms.push((i * dim + a, -cells[i].radius[a].clone()));
            &cells[i].center[a]
        };
        let gap = Q::from(value - &cells[j].center[a]).abs();
        let width: Q = terms.iter().map(|(_, v)| -v.clone()).sum();
        let score = Q::from(&gap / &width);
        if score > best {
            best = score;
            row = Some((gap, terms));
        }
    }
    if let Some((gap, terms)) = row {
        add_row(pb, gap, terms);
        true
    } else {
        false
    }
}

fn program(cells: &[Cell], jets: &[Vec<Jet>], adj: &[Vec<bool>], active: usize, u: usize) -> Option<LpProblem> {
    let dim = jets[0].len();
    let size = cells.len() * dim;
    let mut pb = LpProblem { n_base: size, n_rows: 0, l: vec![], psi: vec![], c: 0., form: Form::Margin };
    for k in 0..size {
        add_row(&mut pb, Q::new(), vec![(k, Q::from(1))]);
        add_row(&mut pb, Q::from(1), vec![(k, Q::from(-1))]);
    }
    for (i, src) in cells.iter().enumerate() {
        for (j, dst) in cells.iter().enumerate() {
            if i < j && !separate(&mut pb, i, j, cells, None, active) {
                return None;
            }
            if !adj[i][j] {
                if !separate(&mut pb, i, j, cells, Some(&jets[i]), active) {
                    return None;
                }
                continue;
            }
            for (a, jet) in jets[i].iter().enumerate() {
                let mut terms = Vec::new();
                // For backward rows multiply by |diagonal| and remove the
                // diagonal midpoint from the absolute derivative enclosure.
                for (&b, v) in &jet.lip {
                    let mut lip = v.clone();
                    if a < u && a == b {
                        lip -= jet.diagonal.clone().abs();
                    }
                    terms.push((i * dim + b, -lip * &src.radius[b]));
                }
                if a < u {
                    terms.push((i * dim + a, jet.diagonal.clone().abs() * &src.radius[a]));
                    terms.push((j * dim + a, -dst.radius[a].clone()));
                } else {
                    terms.push((j * dim + a, dst.radius[a].clone()));
                }
                add_row(&mut pb, -Q::from(&jet.value - &dst.center[a]).abs(), terms);
            }
        }
    }
    Some(pb)
}

// The radius vector is a supersolution whenever the inclusions hold. Iterate
// the monotone error map from above, rounding up relative to each radius.
// The final exact judge checks the resulting error bounds independently.
fn improve(cells: &mut [Cell], polys: &[Vec<Term>], adj: &[Vec<bool>], active: usize) {
    // Omitted modes can only affect coordinates downstream of them in the
    // dependency graph. Set all other errors to zero before iterating.
    let mut effects = vec![vec![]; polys.len()];
    for (a, poly) in polys[..active].iter().enumerate() {
        for (c, vars) in poly {
            if *c != 0 {
                for &b in vars {
                    effects[b].push(a);
                }
            }
        }
    }
    let mut pending: Vec<_> = (active..polys.len()).collect();
    let mut affected = vec![false; active];
    while let Some(b) = pending.pop() {
        for &a in &effects[b] {
            if !std::mem::replace(&mut affected[a], true) {
                pending.push(a);
            }
        }
    }
    for cell in cells.iter_mut() {
        for (a, &needed) in affected.iter().enumerate() {
            if !needed {
                cell.error[a] = Q::new();
            }
        }
    }
    for _ in 0..STEPS {
        let mut next = vec![vec![Q::new(); active]; cells.len()];
        for (i, src) in cells.iter().enumerate() {
            for a in 0..active {
                let source = enclose(&polys[a], src, a).error;
                for (j, dst) in cells.iter().enumerate() {
                    if !adj[i][j] {
                        continue;
                    }
                    let (v, err) = if let Some(t) = src.backward.get(a) {
                        (i, source.clone() + t.clone().abs() * &dst.error[a])
                    } else {
                        (j, source.clone())
                    };
                    if err > next[v][a] {
                        next[v][a] = err;
                    }
                }
            }
        }
        for (cell, row) in cells.iter_mut().zip(next) {
            for (a, val) in row.into_iter().enumerate() {
                let r = &cell.radius[a];
                cell.error[a] = (val * GRID / r).ceil() * r / GRID;
            }
        }
    }
}

// A tiny coordinate can disappear both in the LP and during rounding.
// Propagate necessary upper bounds on radii, using only the nonnegative
// centre-derivative terms of the inclusion rows. For backward rows the
// diagonal cancels, and the next radius has coefficient one. This is a
// simultaneous change of units, not a subdivision or an orbit enclosure.
fn tighten(cells: &mut [Cell], polys: &[Vec<Term>], adj: &[Vec<bool>]) -> bool {
    let mid: Vec<Vec<_>> = cells.iter().map(|src| polys.iter().map(|p| linearize(p, src)).collect()).collect();
    let mut changed = false;
    for _ in 0..STEPS.min(cells.len() * polys.len()) {
        let mut next: Vec<_> = cells.iter().map(|c| c.radius.clone()).collect();
        for (i, src) in cells.iter().enumerate() {
            for (j, dst) in cells.iter().enumerate().filter(|(j, _)| adj[i][*j]) {
                for (a, (value, jac)) in mid[i].iter().enumerate() {
                    let back = src.backward.get(a);
                    let cap = match back {
                        Some(t) => src.radius[a].clone() / t.clone().abs(),
                        None => dst.radius[a].clone(),
                    };
                    let budget = cap - Q::from(value - &dst.center[a]).abs();
                    if budget <= 0 {
                        // Never impose a zero cap. The exact judge decides.
                        continue;
                    }
                    if back.is_some() && budget < next[j][a] {
                        next[j][a] = budget.clone();
                    }
                    for (&b, (m, _)) in jac {
                        if *m == 0 || (back.is_some() && a == b) {
                            continue;
                        }
                        let upper = budget.clone() / m.clone().abs();
                        if upper < next[i][b] {
                            next[i][b] = upper;
                        }
                    }
                }
            }
        }
        if cells.iter().zip(&next).all(|(c, r)| &c.radius == r) {
            break;
        }
        changed = true;
        for (cell, row) in cells.iter_mut().zip(next) {
            cell.radius = row;
        }
    }
    changed
}

fn reconstruct(cells: &[Cell], primal: &[f64], dyadic: bool) -> Option<Vec<Cell>> {
    cells
        .iter()
        .zip(primal.chunks_exact(cells[0].radius.len()))
        .map(|(src, values)| {
            let mut radius = src.radius.clone();
            for (r, &v) in radius.iter_mut().zip(values) {
                let z = if dyadic {
                    Q::from_f64(v)?
                } else {
                    let rounded = (v * f64::from(GRID)).round();
                    if !(1.0..=f64::from(GRID)).contains(&rounded) {
                        return None;
                    }
                    Q::from((rounded as u32, GRID))
                };
                if z <= 0 || z > 1 {
                    return None;
                }
                *r *= z;
            }
            Some(Cell { center: src.center.clone(), backward: src.backward.clone(), error: radius.clone(), radius })
        })
        .collect()
}

pub(super) fn run(d: &Value) -> Result<Value, String> {
    let keys = ["map", "active", "weights", "centers", "caps", "edges"];
    if d.as_object().ok_or("expected an object")?.keys().any(|k| !keys.contains(&k.as_str())) {
        return Err("unsupported discovery option".into());
    }
    let map = array(&d["map"])?;
    let dim = map.len();
    let active = d["active"]
        .as_u64()
        .and_then(|n| usize::try_from(n).ok())
        .filter(|&n| n > 0 && n <= dim)
        .ok_or("invalid active dimension")?;
    if vector(&d["weights"], dim)?.iter().any(|w| *w < 0) {
        return Err("nonnegative coordinate weights required".into());
    }
    let polys = map.iter().map(|p| polynomial(p, dim)).collect::<Result<Vec<_>, _>>()?;
    let centers = array(&d["centers"])?;
    let caps = array(&d["caps"])?;
    let n = centers.len();
    if !(1..=1024).contains(&n) || n != caps.len() {
        return Err("expected 1 to 1024 centers with matching caps".into());
    }
    let adj = graph(d, n)?;
    let mut cells = Vec::with_capacity(n);
    for (c, cap) in centers.iter().zip(caps) {
        let center = vector(c, dim)?;
        let radius = vector(cap, dim)?;
        if center[active..].iter().any(|v| *v != 0) || radius.iter().any(|v| *v <= 0) {
            return Err("expected zero omitted centers and strictly positive caps".into());
        }
        cells.push(Cell { center, radius, backward: vec![], error: vec![] });
    }
    let jets = cells
        .iter()
        .map(|c| polys.iter().enumerate().map(|(a, p)| Jet::new(p, c, a)).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let loop_vertices = cycle(&adj)?;
    let products: Vec<Q> = (0..dim)
        .map(|a| loop_vertices.iter().fold(Q::from(1), |p, &i| p * jets[i][a].diagonal.clone().abs()))
        .collect();
    let mut out = json!({"scope":SCOPE,"outcome":"not_concluded","subdivisions":0,
        "cycle":loop_vertices,"diagonal_products":strings(&products)});
    if products.iter().any(|x| *x == 1) {
        out["reason"] = json!("unit diagonal product");
        return Ok(out);
    }
    let u = products.iter().take_while(|x| **x > 1).count();
    if u > active || products[u..].iter().any(|x| *x > 1) {
        out["reason"] = json!("incompatible backward prefix");
        return Ok(out);
    }
    out["backward_count"] = json!(u);
    for (cell, rows) in cells.iter_mut().zip(&jets) {
        for row in &rows[..u] {
            if row.diagonal == 0 {
                out["reason"] = json!("zero backward diagonal");
                return Ok(out);
            }
            cell.backward.push(Q::from(1) / &row.diagonal);
        }
    }
    let initial = attempt(d, &cells, &jets, &polys, &adj, active, u, out.clone(), false)?;
    if initial["outcome"] == "proved" || !tighten(&mut cells, &polys, &adj) {
        return Ok(initial);
    }
    // Recompute the derivative widths at the new caps; centres, diagonals,
    // backward factors and all original problem data are unchanged.
    let jets = cells
        .iter()
        .map(|c| polys.iter().enumerate().map(|(a, p)| Jet::new(p, c, a)).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    out["initial_reason"] = initial["reason"].clone();
    out["effective_caps"] = json!(cells.iter().map(|c| strings(&c.radius)).collect::<Vec<_>>());
    attempt(d, &cells, &jets, &polys, &adj, active, u, out, true)
}

fn attempt(
    d: &Value,
    cells: &[Cell],
    jets: &[Vec<Jet>],
    polys: &[Vec<Term>],
    adj: &[Vec<bool>],
    active: usize,
    u: usize,
    mut out: Value,
    rescaled: bool,
) -> Result<Value, String> {
    let Some(pb) = program(cells, jets, adj, active, u) else {
        out["reason"] = json!("no separating coordinate at centers");
        return Ok(out);
    };
    let rules = Rules { max_doublings: 0, ..Rules::standard() };
    let sol = lp::solve_with(&pb, Engine::Auto, &rules);
    out["lp"] = json!({"engine":sol.engine,"fallback":sol.fallback,"rows":pb.n_rows,"variables":pb.n_base,
        "status":format!("{:?}",sol.status)});
    if sol.status != Status::Optimal || sol.primal.len() != pb.n_base {
        out["reason"] = json!("no LP proposal");
        return Ok(out);
    }
    let mut refusal = None;
    for dyadic in [false, true] {
        let Some(mut proposal) = reconstruct(cells, &sol.primal, dyadic) else {
            continue;
        };
        improve(&mut proposal, polys, adj, active);
        let boxes = proposal
            .iter()
            .map(|c| {
                json!({"center":strings(&c.center),"radius":strings(&c.radius),
        "backward":strings(&c.backward),"error":strings(&c.error[..active])})
            })
            .collect::<Vec<_>>();
        let mut witness =
            json!({"active":active,"map":d["map"],"edges":d["edges"],"weights":d["weights"],"boxes":boxes});
        let report = call(&witness)?;
        if report["outcome"] != "proved" {
            refusal = Some(report);
            continue;
        }
        if dyadic || rescaled {
            out["reconstruction"] = json!({"rescaled":rescaled,"rounding":if dyadic {"dyadic"} else {"grid"}});
        }
        witness["certificate"] = report["certificate"].clone();
        out["outcome"] = json!("proved");
        out["witness"] = witness;
        out["report"] = report;
        return Ok(out);
    }
    if let Some(report) = refusal {
        out["reason"] = json!("exact judge refused proposal");
        out["refusal"] = report;
    } else {
        out["reason"] = json!("radius proposal outside caps");
    }
    Ok(out)
}
