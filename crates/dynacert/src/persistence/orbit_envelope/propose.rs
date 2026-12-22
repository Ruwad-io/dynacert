//! Offline proposals only. The finite inequalities are certified again
//! with exact rational arithmetic after serialization.
use super::{grid::Constraint, inner, Envelope, Grid, Model, Row, Rules, Q};
use crate::lp::{
    conic::{self, Cone, ConicProblem},
    Status,
};
use crate::persistence::local_repair::approx;
use std::collections::BTreeSet;

fn candidate(n: usize, rows: &[Constraint]) -> Option<Vec<f64>> {
    let mut a = vec![];
    let mut b = vec![];
    for Constraint { source, edge: e } in rows {
        // Nonnegative cone convention is b-Ah >= 0. Coefficients at
        // repeated columns are aggregated by the shared sparse builder.
        let i = b.len();
        a.push((i, *source, -1.));
        if e.a != 0 {
            a.push((i, e.left, e.a.to_f64()))
        }
        if e.b != 0 {
            a.push((i, e.right, e.b.to_f64()))
        }
        b.push(-e.floor.to_f64());
    }
    // The prior constraints already enforce nonnegativity. A constant
    // table of ones is feasible and all heights can be capped there.
    for j in 0..n {
        a.push((b.len(), j, 1.));
        b.push(1.);
    }
    let cones = vec![Cone::Nonnegative(b.len())];
    let lp = ConicProblem { n_vars: n, q: vec![1.; n], a, b, cones };
    let rules = crate::lp::Rules::standard();
    let answer = conic::solve(&lp, rules.tolerance, rules.max_iterations);
    (answer.status == Status::Optimal && answer.x.len() == n && answer.x.iter().all(|x| x.is_finite()))
        .then_some(answer.x)
}

// A uniform shift changes each inequality by shift*(1-osc(image)).
// No shift can repair an expansive or oscillation-preserving defect.
fn shift(mut y: Row, rows: &[Constraint]) -> Option<Row> {
    let mut add = Q::new();
    for Constraint { source, edge: e } in rows {
        let d = e.evaluate(&y) - &y[*source];
        if d <= 0 {
            continue;
        }
        let loss = Q::from(1) - &e.a - &e.b;
        if loss <= 0 {
            return None;
        }
        add = add.max(d / loss);
    }
    for value in &mut y {
        *value += &add;
        if *value > 1 {
            *value = Q::from(1)
        }
        if value.to_string().len() > Rules::WEIGHT_BYTES {
            return None;
        }
    }
    Some(y)
}

fn trial(g: &Grid, model: &Model, low: &[Envelope], current: &mut Proof) {
    let rows = g.inequalities(model);
    current.programs += 1;
    let Some(c) = candidate(g.dim(), &rows) else { return };
    for tolerance in Rules::ROUND {
        let Some(y) = c.iter().map(|&x| approx(x.clamp(0., 1.), tolerance)).collect::<Option<Row>>() else { continue };
        if let Some(h) = shift(y, &rows) {
            let err = g.gap(low, &h).0;
            if err < current.gap && g.check(model, &h).is_ok() {
                current.gap = err;
                current.grid = Grid { knots: g.knots.clone() };
                current.heights = h;
                if current.gap == 0 {
                    return;
                }
            }
        }
    }
}

pub(super) struct Proof {
    pub grid: Grid,
    pub heights: Row,
    pub gap: Q,
    pub programs: usize,
}

fn proposed_grids(low: &[Envelope], allow_mesh: bool) -> impl Iterator<Item = Grid> {
    // Try all the sampled changes of maximizing word first. Otherwise
    // the two extremal intervals have width delta, interior step delta^3.
    let mut knots = BTreeSet::from([Q::new(), Q::from(1)]);
    for l in low {
        knots.extend(l.knots().filter(|x| x.to_string().len() <= Rules::WEIGHT_BYTES).cloned());
    }
    let from_sample = (knots.len() <= Rules::KNOTS).then(|| Grid { knots: knots.into_iter().collect() });
    from_sample.into_iter().chain(Rules::DYADIC.into_iter().filter(move |_| allow_mesh).map(|size| {
        let n = size * size * size;
        let lo = size * size;
        let mut knots = vec![Q::new()];
        knots.extend((lo..=n - lo).map(|p| Q::from((p, n))));
        knots.push(Q::from(1));
        Grid { knots }
    }))
}

pub(super) fn find(model: &Model, points: &[inner::Point], low: &[Envelope], eps: &Q) -> Proof {
    let grid = Grid { knots: vec![Q::new(), Q::from(1)] };
    let heights = vec![Q::from(1); 6];
    let gap = grid.gap(low, &heights).0;
    let mut current = Proof { grid, heights, gap, programs: 0 };
    // At contact only try the intrinsic normals of the sampled hull.
    for g in proposed_grids(low, *eps > 0) {
        let inner = g.directions().iter().map(|v| inner::best(points, v).1).collect::<Row>();
        if inner.iter().all(|x| x.to_string().len() <= Rules::WEIGHT_BYTES) && g.check(model, &inner).is_ok() {
            let gap = g.gap(low, &inner).0;
            if gap < current.gap {
                current =
                    Proof { grid: Grid { knots: g.knots.clone() }, heights: inner, gap, programs: current.programs };
            }
        }
        if current.gap <= *eps {
            break;
        }
        trial(&g, model, low, &mut current);
        if current.gap <= *eps {
            break;
        }
    }
    current
}
