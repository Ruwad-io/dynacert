//! HiGHS binding (crate `highs`, HiGHS built with cmake) of the LP builder: dual simplex, the default engine
//! according to the benchmark. Same formulation as clarabel_lien.
use super::{Forme, ProblemeLp, Regles, SolutionLp, Statut};
use highs::{ColProblem, HighsModelStatus, Sense};
use std::time::Instant;

pub(super) fn resoudre(p: &ProblemeLp, r: &Regles) -> SolutionLp {
    let (m, nb) = (p.n_lignes, p.n_base);
    let mut pb = ColProblem::default();
    // scheme rows, sense ≤: −(L a)_i + t ≤ ψ_i − c   (margin);   −(L a)_i − s_k ≤ ψ_i − c − δ   (elastic)
    let lignes: Vec<_> = (0..m)
        .map(|i| {
            let b = match &p.forme {
                Forme::Marge => p.psi[i] - p.c,
                Forme::Elastique { delta, .. } => p.psi[i] - p.c - delta,
            };
            pb.add_row(..=b)
        })
        .collect();
    // columns a_k: entries −L[:, k], box [−bound, bound]
    let mut par_col: Vec<Vec<(usize, f64)>> = vec![vec![]; nb];
    for &(i, j, v) in &p.l {
        par_col[j].push((i, -v));
    }
    let (sens, nx_extra) = match &p.forme {
        Forme::Marge => (Sense::Maximise, 1),
        Forme::Elastique { n_cellules, .. } => (Sense::Minimise, *n_cellules),
    };
    for col in &par_col {
        let f: Vec<_> = col.iter().map(|&(i, v)| (lignes[i], v)).collect();
        pb.add_column(0.0, -r.borne_a..=r.borne_a, f);
    }
    match &p.forme {
        Forme::Marge => {
            let f: Vec<_> = lignes.iter().map(|&l| (l, 1.0)).collect();
            pb.add_column(1.0, f64::NEG_INFINITY..=f64::INFINITY, f);
        }
        Forme::Elastique { cellule, .. } => {
            let mut par_cell: Vec<Vec<_>> = vec![vec![]; nx_extra];
            for (i, &k) in cellule.iter().enumerate() {
                par_cell[k].push((lignes[i], -1.0));
            }
            for f in par_cell {
                pb.add_column(1.0, 0.0.., f);
            }
        }
    }
    let mut mo = pb.optimise(sens);
    mo.make_quiet();
    mo.set_option("solver", "simplex");
    mo.set_option("simplex_strategy", 1); // 1 = dual simplex
    mo.set_option("primal_feasibility_tolerance", r.tolerance);
    mo.set_option("dual_feasibility_tolerance", r.tolerance);
    let t0 = Instant::now();
    let res = mo.try_solve();
    let secondes = t0.elapsed().as_secs_f64();
    let vide = |st: Statut| SolutionLp {
        statut: st,
        primal: vec![],
        marge: f64::NAN,
        dual: vec![],
        dual_boite: vec![],
        defaut: f64::NAN,
        borne_retenue: r.borne_a,
        dual_interieur: false,
        moteur: "highs",
        secondes,
        regles: r.clone(),
    };
    let sm = match res {
        Ok(s) => s,
        Err(e) => return vide(Statut::Echec(format!("{:?}", e))),
    };
    let statut = match sm.status() {
        HighsModelStatus::Optimal => Statut::Optimal,
        HighsModelStatus::Infeasible => Statut::Infaisable,
        HighsModelStatus::Unbounded | HighsModelStatus::UnboundedOrInfeasible => Statut::NonBorne,
        autre => return vide(Statut::Echec(format!("{:?}", autre))),
    };
    let sol = sm.get_solution();
    let x = sol.columns();
    // multipliers: absolute value (HiGHS sign conventions depend on the sense), y ≥ 0 on ≤ rows
    let y: Vec<f64> = sol.dual_rows().iter().map(|v| v.abs()).collect();
    let marge = match &p.forme {
        Forme::Marge => x[nb],
        Forme::Elastique { .. } => x[nb..].iter().sum(),
    };
    // z_k = −(Lᵀy)_k (identity Lᵀy + z = 0); HiGHS returns the reduced cost of the column, up to sign
    let dual_boite: Vec<f64> = sol.dual_columns()[..nb].iter().map(|v| -v).collect();
    SolutionLp {
        statut,
        primal: x[..nb].to_vec(),
        marge,
        dual: y,
        dual_boite,
        defaut: f64::NAN,
        borne_retenue: r.borne_a,
        dual_interieur: false,
        moteur: "highs",
        secondes,
        regles: r.clone(),
    }
}
