//! Tests of the single LP builder (INTERFACE-LP §5).
use gnoyau::lp::{residu_dual, resoudre, Forme, Moteur, ProblemeLp, Statut};

/// Swap of two points: T(0) = 1, T(1) = 0, ψ = (1, 3), L φ = φ∘T − φ. Only invariant measure: (½, ½),
/// hence c* = 2; the primal margin equals 2 − c (a₁ − a₀ = 1), the dual is (½, ½).
fn echange(c: f64) -> ProblemeLp {
    ProblemeLp {
        n_lignes: 2,
        n_base: 2,
        l: vec![(0, 0, -1.0), (0, 1, 1.0), (1, 1, -1.0), (1, 0, 1.0)],
        psi: vec![1.0, 3.0],
        c,
        forme: Forme::Marge,
    }
}

#[test]
fn jouet_marge_et_dual() {
    for (c, mo) in [0.0, 1.5, 2.0, 3.0].iter().flat_map(|&c| [(c, Moteur::Highs), (c, Moteur::Clarabel)]) {
        let s = resoudre(&echange(c), mo);
        assert_eq!(s.statut, Statut::Optimal);
        assert!((s.marge - (2.0 - c)).abs() < 1e-7, "marge {} pour c = {}", s.marge, c);
        assert!((s.dual[0] - 0.5).abs() < 1e-7 && (s.dual[1] - 0.5).abs() < 1e-7, "dual {:?}", s.dual);
        // corrected test 3 (INTERFACE-LP §5): y ≥ 0, Σ y = 1; box inactive here, so Lᵀy ≈ 0 and defect ≈ 0
        let (r, mn) = residu_dual(&echange(c), &s.dual);
        assert!(r < 1e-7 && mn > -1e-9 && (s.dual.iter().sum::<f64>() - 1.0).abs() < 1e-7, "{:?}", mo);
        assert!(s.defaut < 1e-7 && s.borne_retenue == 1.0);
    }
}

#[test]
fn jouet_elastique() {
    // c = 3 > c*: no wall; the smallest total violation for δ = 0 is 2 (mean: 2 rows × (3 − 2)).
    let mut p = echange(3.0);
    p.forme = Forme::Elastique { delta: 0.0, cellule: vec![0, 1], n_cellules: 2 };
    let s = resoudre(&p, Moteur::Defaut);
    assert_eq!(s.statut, Statut::Optimal);
    assert!((s.marge - 2.0).abs() < 1e-7, "Σ s = {}", s.marge);
    // c = 1 < c*: wall, zero violation
    let mut p = echange(1.0);
    p.forme = Forme::Elastique { delta: 0.0, cellule: vec![0, 1], n_cellules: 2 };
    assert!(resoudre(&p, Moteur::Defaut).marge.abs() < 1e-7);
}

#[test]
fn entree_invalide_refusee() {
    let mut p = echange(0.0);
    p.l.push((5, 0, 1.0));
    assert!(matches!(resoudre(&p, Moteur::Defaut).statut, Statut::Echec(_)));
}

/// Active box: ψ = (1, 3) with L = 10 × swap; c = 0. Without a box, sup t = +∞ does not occur here (the two rows
/// have opposite signs in a₁ − a₀): margin = 2, a₁ − a₀ = 1/10, box inactive. We force activity by shrinking the
/// initial box (doubling rule): final defect ≤ threshold, kept radius ≥ 1/10.
#[test]
fn doublements_de_la_boite() {
    use gnoyau::lp::{resoudre_avec, Regles};
    let mut p = echange(0.0);
    p.l = vec![(0, 0, -10.0), (0, 1, 10.0), (1, 1, -10.0), (1, 0, 10.0)];
    let mut r = Regles::defaut();
    r.borne_a = 1.0 / 64.0;
    for mo in [Moteur::Highs, Moteur::Clarabel] {
        let s = resoudre_avec(&p, mo, &r);
        assert_eq!(s.statut, Statut::Optimal);
        assert!((s.marge - 2.0).abs() < 1e-6, "{:?} marge {}", mo, s.marge);
        assert!(
            s.defaut <= 1e-8 && s.borne_retenue >= 1.0 / 20.0,
            "{:?} défaut {} borne {}",
            mo,
            s.defaut,
            s.borne_retenue
        );
        // identity Lᵀy + z = 0 returned by the engine
        let (lt, _) = residu_dual(&p, &s.dual);
        assert!(lt < 1e-6);
    }
}
