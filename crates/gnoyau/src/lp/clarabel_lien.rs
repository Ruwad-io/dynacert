//! Liaison Clarabel du constructeur de LP. Forme de Clarabel : min ½xᵀPx + qᵀx s.c. Ax + s = b, s ∈ cône (ici ℝ₊).
use super::{Forme, ProblemeLp, Regles, SolutionLp, Statut};
use clarabel::algebra::CscMatrix;
use clarabel::solver::{
    DefaultSettingsBuilder, DefaultSolver, IPSolver, SolverStatus, SupportedConeT::NonnegativeConeT,
};

pub(super) fn resoudre(p: &ProblemeLp, r: &Regles) -> SolutionLp {
    let (m, nb) = (p.n_lignes, p.n_base);
    // variables : a (nb), puis t (marge) ou s (une par cellule, élastique)
    let (nx, extra) = match &p.forme {
        Forme::Marge => (nb + 1, 1),
        Forme::Elastique { n_cellules, .. } => (nb + n_cellules, *n_cellules),
    };
    let (mut ii, mut jj, mut vv) = (vec![], vec![], vec![]);
    let mut b = vec![];
    // lignes du schéma : −(L a)_i + t ≤ ψ_i − c   (marge) ;   −(L a)_i − s_k ≤ ψ_i − c − δ   (élastique)
    for &(i, j, v) in &p.l {
        ii.push(i);
        jj.push(j);
        vv.push(-v);
    }
    match &p.forme {
        Forme::Marge => {
            for i in 0..m {
                ii.push(i);
                jj.push(nb);
                vv.push(1.0);
                b.push(p.psi[i] - p.c);
            }
        }
        Forme::Elastique { delta, cellule, .. } => {
            for i in 0..m {
                ii.push(i);
                jj.push(nb + cellule[i]);
                vv.push(-1.0);
                b.push(p.psi[i] - p.c - delta);
            }
        }
    }
    let mut ligne = m;
    // boîte |a_k| ≤ borne
    for k in 0..nb {
        ii.extend([ligne, ligne + 1]);
        jj.extend([k, k]);
        vv.extend([1.0, -1.0]);
        b.extend([r.borne_a, r.borne_a]);
        ligne += 2;
    }
    // s ≥ 0 (élastique)
    if let Forme::Elastique { .. } = &p.forme {
        for k in 0..extra {
            ii.push(ligne);
            jj.push(nb + k);
            vv.push(-1.0);
            b.push(0.0);
            ligne += 1;
        }
    }
    let a = CscMatrix::new_from_triplets(ligne, nx, ii, jj, vv);
    let pz = CscMatrix::<f64>::zeros((nx, nx));
    let mut q = vec![0.0; nx];
    match &p.forme {
        Forme::Marge => q[nb] = -1.0,
        Forme::Elastique { .. } => q[nb..].iter_mut().for_each(|x| *x = 1.0),
    }
    let reglages = DefaultSettingsBuilder::default()
        .verbose(false)
        .max_iter(r.iterations_max)
        .tol_gap_abs(r.tolerance)
        .tol_gap_rel(r.tolerance)
        .tol_feas(r.tolerance)
        .build()
        .expect("réglages Clarabel");
    let cones = [NonnegativeConeT(ligne)];
    let mut sol = match DefaultSolver::new(&pz, &q, &a, &b, &cones, reglages) {
        Ok(s) => s,
        Err(e) => {
            return SolutionLp {
                statut: Statut::Echec(format!("{:?}", e)),
                primal: vec![],
                marge: f64::NAN,
                dual: vec![],
                dual_boite: vec![],
                defaut: f64::NAN,
                borne_retenue: r.borne_a,
                dual_interieur: false,
                moteur: "clarabel",
                secondes: 0.0,
                regles: r.clone(),
            }
        }
    };
    sol.solve();
    let s = &sol.solution;
    let statut = match s.status {
        SolverStatus::Solved => Statut::Optimal,
        SolverStatus::PrimalInfeasible => Statut::Infaisable,
        SolverStatus::DualInfeasible => Statut::NonBorne,
        autre => Statut::Echec(format!("{:?}", autre)),
    };
    let marge = match &p.forme {
        Forme::Marge => s.x[nb],
        Forme::Elastique { .. } => s.x[nb..].iter().sum(),
    };
    SolutionLp {
        statut,
        primal: s.x[..nb].to_vec(),
        marge,
        dual: s.z[..m].to_vec(),
        // lignes de boîte : a_k ≤ borne (z⁺) puis −a_k ≤ borne (z⁻) ; multiplicateur net z_k = z⁺ − z⁻
        dual_boite: (0..nb).map(|k| s.z[m + 2 * k] - s.z[m + 2 * k + 1]).collect(),
        defaut: f64::NAN,
        borne_retenue: r.borne_a,
        dual_interieur: true,
        moteur: "clarabel",
        secondes: s.solve_time,
        regles: r.clone(),
    }
}
