//! Conic programs (zero, nonnegative, Lorentz and exponential cones) solved by Clarabel.
//!
//! Same role as the LP builder: the calling module states the program, this module only passes it to an existing
//! engine (Clarabel, interior point) and returns primal and dual. It **proves nothing**: the caller rounds the
//! primal and gives it to an exact judge. Clarabel form: min qᵀx s.t. Ax + s = b, s ∈ K, with K a product of
//! cones in the order of `cones`.

use clarabel::algebra::CscMatrix;
use clarabel::solver::{DefaultSettingsBuilder, DefaultSolver, IPSolver, SolverStatus, SupportedConeT};

/// One block of rows of the cone constraint s = b − A x ∈ K.
#[derive(Clone, Debug, PartialEq)]
pub enum Cone {
    /// s = 0 (equalities), dimension n
    Zero(usize),
    /// s ≥ 0, dimension n
    Nonnegative(usize),
    /// (u, v, w) with u >= hypot(v,w).
    Lorentz3,
    /// (s₁, s₂, s₃) with s₃ ≥ s₂ exp(s₁/s₂), s₂ > 0 (closure): one block of 3 rows
    Exponential,
}

impl Cone {
    pub fn dim(&self) -> usize {
        match self {
            Cone::Zero(n) | Cone::Nonnegative(n) => *n,
            Cone::Lorentz3 | Cone::Exponential => 3,
        }
    }
}

#[derive(Clone, Debug)]
pub struct ConicProblem {
    pub n_vars: usize,
    /// objective: minimise qᵀx
    pub q: Vec<f64>,
    /// A as triplets (row, column, value)
    pub a: Vec<(usize, usize, f64)>,
    pub b: Vec<f64>,
    pub cones: Vec<Cone>,
}

#[derive(Clone, Debug)]
pub struct ConicSolution {
    pub status: super::Status,
    pub x: Vec<f64>,
    /// dual variables, one per row (Clarabel's z)
    pub z: Vec<f64>,
    pub objective: f64,
    pub seconds: f64,
}

/// Solve with Clarabel. `tolerance` and `max_iterations` come from the caller's `Rules`.
pub fn solve(p: &ConicProblem, tolerance: f64, max_iterations: u32) -> ConicSolution {
    let fail = |msg: String| ConicSolution {
        status: super::Status::Failure(msg),
        x: vec![],
        z: vec![],
        objective: f64::NAN,
        seconds: 0.0,
    };
    let m: usize = p.cones.iter().map(Cone::dim).sum();
    if p.b.len() != m || p.q.len() != p.n_vars {
        return fail(format!(
            "conic: {} rows for b of length {}, {} variables for q of length {}",
            m,
            p.b.len(),
            p.n_vars,
            p.q.len()
        ));
    }
    if p.a.iter().any(|&(i, j, v)| i >= m || j >= p.n_vars || !v.is_finite())
        || p.b.iter().chain(&p.q).any(|v| !v.is_finite())
    {
        return fail("conic: entry out of range or not finite".into());
    }
    let (ii, jj, vv): (Vec<usize>, Vec<usize>, Vec<f64>) = {
        let mut t = (vec![], vec![], vec![]);
        for &(i, j, v) in &p.a {
            t.0.push(i);
            t.1.push(j);
            t.2.push(v);
        }
        t
    };
    let a = CscMatrix::new_from_triplets(m, p.n_vars, ii, jj, vv);
    let pz = CscMatrix::<f64>::zeros((p.n_vars, p.n_vars));
    let cones: Vec<SupportedConeT<f64>> = p
        .cones
        .iter()
        .map(|c| match c {
            Cone::Zero(n) => SupportedConeT::ZeroConeT(*n),
            Cone::Nonnegative(n) => SupportedConeT::NonnegativeConeT(*n),
            Cone::Lorentz3 => SupportedConeT::SecondOrderConeT(3),
            Cone::Exponential => SupportedConeT::ExponentialConeT(),
        })
        .collect();
    let settings = match DefaultSettingsBuilder::default()
        .verbose(false)
        .max_iter(max_iterations)
        .tol_gap_abs(tolerance)
        .tol_gap_rel(tolerance)
        .tol_feas(tolerance)
        .build()
    {
        Ok(s) => s,
        Err(e) => return fail(format!("Clarabel settings: {e:?}")),
    };
    let mut sol = match DefaultSolver::new(&pz, &p.q, &a, &p.b, &cones, settings) {
        Ok(s) => s,
        Err(e) => return fail(format!("{e:?}")),
    };
    sol.solve();
    let s = &sol.solution;
    let status = match s.status {
        SolverStatus::Solved | SolverStatus::AlmostSolved => super::Status::Optimal,
        SolverStatus::PrimalInfeasible | SolverStatus::AlmostPrimalInfeasible => super::Status::Infeasible,
        SolverStatus::DualInfeasible | SolverStatus::AlmostDualInfeasible => super::Status::Unbounded,
        other => super::Status::Failure(format!("{other:?}")),
    };
    ConicSolution { status, x: s.x.clone(), z: s.z.clone(), objective: s.obj_val, seconds: s.solve_time }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// min −y s.t. x = 1, z = e, (x, y, z)... here: maximise y with y·exp(x/y) ≤ z: with x = 0 the bound is y ≤ z.
    #[test]
    fn exponential_cone_toy() {
        // variables (u, v): minimise −v, u = 2, (0, v, u) ∈ K_exp  ⇒ v ≤ u = 2
        let p = ConicProblem {
            n_vars: 2,
            q: vec![0.0, -1.0],
            // row 0: u + s = 2, s = 0; rows 1..3: s = b − A x = (0, v, u)
            a: vec![(0, 0, 1.0), (2, 1, -1.0), (3, 0, -1.0)],
            b: vec![2.0, 0.0, 0.0, 0.0],
            cones: vec![Cone::Zero(1), Cone::Exponential],
        };
        let s = solve(&p, 1e-9, 200);
        assert_eq!(s.status, crate::lp::Status::Optimal);
        assert!((s.x[1] - 2.0).abs() < 1e-6, "{:?}", s.x);
    }
}
