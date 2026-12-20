//! HiGHS binding (crate `highs`, HiGHS built with cmake) of the LP builder: dual simplex, the default engine
//! according to the benchmark. Same formulation as clarabel_link.
use super::{Form, LpProblem, Rules, SolutionLp, Status};
use highs::{ColProblem, HighsModelStatus, Sense};
use std::time::Instant;

pub(super) fn solve_lp(p: &LpProblem, r: &Rules) -> SolutionLp {
    let (m, nb) = (p.n_rows, p.n_base);
    let mut pb = ColProblem::default();
    // scheme rows, sense ≤: −(L a)_i + t ≤ ψ_i − c   (margin);   −(L a)_i − s_k ≤ ψ_i − c − δ   (elastic)
    let rows: Vec<_> = (0..m)
        .map(|i| {
            let b = match &p.form {
                Form::Margin => p.psi[i] - p.c,
                Form::Elastic { delta, .. } => p.psi[i] - p.c - delta,
            };
            pb.add_row(..=b)
        })
        .collect();
    // columns a_k: entries −L[:, k], box [−bound, bound]
    let mut par_col: Vec<Vec<(usize, f64)>> = vec![vec![]; nb];
    for &(i, j, v) in &p.l {
        par_col[j].push((i, -v));
    }
    let (sense, nx_extra) = match &p.form {
        Form::Margin => (Sense::Maximise, 1),
        Form::Elastic { n_cells, .. } => (Sense::Minimise, *n_cells),
    };
    for col in &par_col {
        let f: Vec<_> = col.iter().map(|&(i, v)| (rows[i], v)).collect();
        pb.add_column(0.0, -r.bound_a..=r.bound_a, f);
    }
    match &p.form {
        Form::Margin => {
            let f: Vec<_> = rows.iter().map(|&l| (l, 1.0)).collect();
            pb.add_column(1.0, f64::NEG_INFINITY..=f64::INFINITY, f);
        }
        Form::Elastic { cell, .. } => {
            let mut par_cell: Vec<Vec<_>> = vec![vec![]; nx_extra];
            for (i, &k) in cell.iter().enumerate() {
                par_cell[k].push((rows[i], -1.0));
            }
            for f in par_cell {
                pb.add_column(1.0, 0.0.., f);
            }
        }
    }
    let mut mo = pb.optimise(sense);
    mo.make_quiet();
    mo.set_option("solver", "simplex");
    mo.set_option("simplex_strategy", 1); // 1 = dual simplex
    mo.set_option("primal_feasibility_tolerance", r.tolerance);
    mo.set_option("dual_feasibility_tolerance", r.tolerance);
    let t0 = Instant::now();
    let res = mo.try_solve();
    let seconds = t0.elapsed().as_secs_f64();
    let empty = |st: Status| SolutionLp {
        status: st,
        primal: vec![],
        margin: f64::NAN,
        dual: vec![],
        box_dual: vec![],
        defect: f64::NAN,
        bound_used: r.bound_a,
        interior_dual: false,
        engine: "highs",
        fallback: None,
        seconds,
        rules: r.clone(),
    };
    let sm = match res {
        Ok(s) => s,
        Err(e) => return empty(Status::Failure(format!("{:?}", e))),
    };
    let status = match sm.status() {
        HighsModelStatus::Optimal => Status::Optimal,
        HighsModelStatus::Infeasible => Status::Infeasible,
        HighsModelStatus::Unbounded | HighsModelStatus::UnboundedOrInfeasible => Status::Unbounded,
        other => return empty(Status::Failure(format!("{:?}", other))),
    };
    let sol = sm.get_solution();
    let x = sol.columns();
    // multipliers: absolute value (HiGHS sign conventions depend on the sense), y ≥ 0 on ≤ rows
    let y: Vec<f64> = sol.dual_rows().iter().map(|v| v.abs()).collect();
    let margin = match &p.form {
        Form::Margin => x[nb],
        Form::Elastic { .. } => x[nb..].iter().sum(),
    };
    // z_k = −(Lᵀy)_k (identity Lᵀy + z = 0); HiGHS returns the reduced cost of the column, up to sign
    let box_dual: Vec<f64> = sol.dual_columns()[..nb].iter().map(|v| -v).collect();
    SolutionLp {
        status,
        primal: x[..nb].to_vec(),
        margin,
        dual: y,
        box_dual,
        defect: f64::NAN,
        bound_used: r.bound_a,
        interior_dual: false,
        engine: "highs",
        fallback: None,
        seconds,
        rules: r.clone(),
    }
}
