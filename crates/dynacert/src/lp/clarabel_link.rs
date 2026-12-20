//! Clarabel binding of the LP builder. Clarabel form: min ½xᵀPx + qᵀx s.t. Ax + s = b, s ∈ cone (here ℝ₊).
use super::{Form, LpProblem, Rules, SolutionLp, Status};
use clarabel::algebra::CscMatrix;
use clarabel::solver::{
    DefaultSettingsBuilder, DefaultSolver, IPSolver, SolverStatus, SupportedConeT::NonnegativeConeT,
};

pub(super) fn solve_lp(p: &LpProblem, r: &Rules) -> SolutionLp {
    let (m, nb) = (p.n_rows, p.n_base);
    // variables: a (nb), then t (margin) or s (one per cell, elastic)
    let (nx, extra) = match &p.form {
        Form::Margin => (nb + 1, 1),
        Form::Elastic { n_cells, .. } => (nb + n_cells, *n_cells),
    };
    let (mut ii, mut jj, mut vv) = (vec![], vec![], vec![]);
    let mut b = vec![];
    // scheme rows: −(L a)_i + t ≤ ψ_i − c   (margin);   −(L a)_i − s_k ≤ ψ_i − c − δ   (elastic)
    for &(i, j, v) in &p.l {
        ii.push(i);
        jj.push(j);
        vv.push(-v);
    }
    match &p.form {
        Form::Margin => {
            for i in 0..m {
                ii.push(i);
                jj.push(nb);
                vv.push(1.0);
                b.push(p.psi[i] - p.c);
            }
        }
        Form::Elastic { delta, cell, .. } => {
            for i in 0..m {
                ii.push(i);
                jj.push(nb + cell[i]);
                vv.push(-1.0);
                b.push(p.psi[i] - p.c - delta);
            }
        }
    }
    let mut row = m;
    // box |a_k| ≤ bound
    for k in 0..nb {
        ii.extend([row, row + 1]);
        jj.extend([k, k]);
        vv.extend([1.0, -1.0]);
        b.extend([r.bound_a, r.bound_a]);
        row += 2;
    }
    // s ≥ 0 (elastic)
    if let Form::Elastic { .. } = &p.form {
        for k in 0..extra {
            ii.push(row);
            jj.push(nb + k);
            vv.push(-1.0);
            b.push(0.0);
            row += 1;
        }
    }
    let a = CscMatrix::new_from_triplets(row, nx, ii, jj, vv);
    let pz = CscMatrix::<f64>::zeros((nx, nx));
    let mut q = vec![0.0; nx];
    match &p.form {
        Form::Margin => q[nb] = -1.0,
        Form::Elastic { .. } => q[nb..].iter_mut().for_each(|x| *x = 1.0),
    }
    let settings = DefaultSettingsBuilder::default()
        .verbose(false)
        .max_iter(r.max_iterations)
        .tol_gap_abs(r.tolerance)
        .tol_gap_rel(r.tolerance)
        .tol_feas(r.tolerance)
        .build()
        .expect("Clarabel settings");
    let cones = [NonnegativeConeT(row)];
    let mut sol = match DefaultSolver::new(&pz, &q, &a, &b, &cones, settings) {
        Ok(s) => s,
        Err(e) => {
            return SolutionLp {
                status: Status::Failure(format!("{:?}", e)),
                primal: vec![],
                margin: f64::NAN,
                dual: vec![],
                box_dual: vec![],
                defect: f64::NAN,
                bound_used: r.bound_a,
                interior_dual: false,
                engine: "clarabel",
                fallback: None,
                seconds: 0.0,
                rules: r.clone(),
            }
        }
    };
    sol.solve();
    let s = &sol.solution;
    let status = match s.status {
        SolverStatus::Solved => Status::Optimal,
        SolverStatus::PrimalInfeasible => Status::Infeasible,
        SolverStatus::DualInfeasible => Status::Unbounded,
        other => Status::Failure(format!("{:?}", other)),
    };
    let margin = match &p.form {
        Form::Margin => s.x[nb],
        Form::Elastic { .. } => s.x[nb..].iter().sum(),
    };
    SolutionLp {
        status,
        primal: s.x[..nb].to_vec(),
        margin,
        dual: s.z[..m].to_vec(),
        // box rows: a_k ≤ bound (z⁺) then −a_k ≤ bound (z⁻); net multiplier z_k = z⁺ − z⁻
        box_dual: (0..nb).map(|k| s.z[m + 2 * k] - s.z[m + 2 * k + 1]).collect(),
        defect: f64::NAN,
        bound_used: r.bound_a,
        interior_dual: true,
        engine: "clarabel",
        fallback: None,
        seconds: s.solve_time,
        rules: r.clone(),
    }
}
