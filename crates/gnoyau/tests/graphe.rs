use gnoyau::graphe::*;
use gnoyau::tranche::Tranche;
use rug::Rational;

fn q(a: i64, b: i64) -> Rational {
    Rational::from((a, b))
}
fn mat(v: &[&[(i64, i64)]]) -> Mat {
    v.iter().map(|r| r.iter().map(|&(a, b)| q(a, b)).collect()).collect()
}

fn lorenz() -> Vec<Vec<(Vec<usize>, Rational)>> {
    vec![
        vec![(vec![1, 0, 0], q(-10, 1)), (vec![0, 1, 0], q(10, 1))],
        vec![(vec![1, 0, 0], q(18, 1)), (vec![0, 1, 0], q(-1, 1)), (vec![1, 0, 1], q(-1, 1))],
        vec![(vec![1, 1, 0], q(1, 1)), (vec![0, 0, 1], q(-8, 3))],
    ]
}

#[test]
fn recollement_et_jonctions() {
    let un = || vec![q(1, 1)];
    let t1 = Tranche {
        n: 3,
        champ: lorenz(),
        gamma: vec![vec![q(0, 1), q(1, 1)], vec![q(0, 1)], vec![q(0, 1)]],
        e: vec![vec![vec![q(0, 1)], vec![q(0, 1)]], vec![un(), vec![q(0, 1)]], vec![vec![q(0, 1)], un()]],
        a: vec![vec![q(1, 1), q(1, 1)], vec![q(1, 1)]],
        c_min: None,
    }; // a_u(1) = 2
       // tranche suivante : γ(0) = (1, 0, 0), a_u(0) = 2 puis 3 (J1 faux), a_s(0) = 1 puis 1/2 (J2 faux)
    for (au, as_, j1_ok, j2_ok) in [(2, (1, 1), true, true), (3, (1, 1), false, true), (2, (1, 2), true, false)] {
        let t2 = Tranche {
            gamma: vec![vec![q(1, 1), q(1, 1)], vec![q(0, 1)], vec![q(0, 1)]],
            a: vec![vec![q(au, 1)], vec![q(as_.0, as_.1)]],
            ..t1_clone(&t1)
        };
        let (lin, cst) =
            recollement(&Affine::identite(3), &bout(&t1, &q(1, 1)), &bout(&t2, &q(0, 1))).expect("même plan");
        assert_eq!(j1(&lin, &cst), j1_ok, "a_u = {au}");
        assert_eq!(j2(&lin, &cst), j2_ok, "a_s = {:?}", as_);
    }
    // plans différents : pas de recollement
    let t3 = Tranche { gamma: vec![vec![q(2, 1)], vec![q(0, 1)], vec![q(0, 1)]], ..t1_clone(&t1) };
    assert!(recollement(&Affine::identite(3), &bout(&t1, &q(1, 1)), &bout(&t3, &q(0, 1))).is_none());
}

fn t1_clone(t: &Tranche) -> Tranche {
    Tranche {
        n: t.n,
        champ: t.champ.clone(),
        gamma: t.gamma.clone(),
        e: t.e.clone(),
        a: t.a.clone(),
        c_min: t.c_min.clone(),
    }
}

#[test]
fn disjonction_sur_fermes() {
    let a = (mat(&[&[(3, 1), (0, 1)], &[(0, 1), (1, 2)]]), vec![q(-2, 1), q(0, 1)]); // K = {z1 ∈ [1/3, 1]}
    let b = (mat(&[&[(3, 1), (0, 1)], &[(0, 1), (1, 2)]]), vec![q(2, 1), q(0, 1)]); // K = {z1 ∈ [−1, −1/3]}
    let c = (mat(&[&[(3, 1), (0, 1)], &[(0, 1), (1, 2)]]), vec![q(0, 1), q(0, 1)]); // K = {z1 ∈ [−1/3, 1/3]}
    assert!(j1(&a.0, &a.1) && j2(&a.0, &a.1));
    assert!(disjoints(&[a.clone(), b.clone()]));
    assert!(!disjoints(&[a, c]), "K fermés qui se touchent en z1 = 1/3 : pas disjoints");
}

#[test]
fn symetries_et_groupe() {
    let s = Affine {
        m: mat(&[&[(-1, 1), (0, 1), (0, 1)], &[(0, 1), (-1, 1), (0, 1)], &[(0, 1), (0, 1), (1, 1)]]),
        b: vec![q(0, 1); 3],
    };
    assert!(symetrie_du_champ(&s, &lorenz()));
    assert_eq!(groupe_fini(&[s], 100), Some(2));
    let tr = Affine { b: vec![q(1, 1), q(0, 1), q(0, 1)], ..Affine::identite(3) };
    assert!(!symetrie_du_champ(&tr, &lorenz()));
    assert_eq!(groupe_fini(&[tr], 100), None, "une translation n'engendre pas un groupe fini");
}

#[test]
fn graphe_complet_translation_refusee() {
    // V = (1, x2, −x3) ; un tube d'une tranche de x1 = 0 à x1 = 1 ; arête 0 → 0 par la translation x1 ↦ x1 − 1.
    // Tout est vérifié sauf le groupe (test 12) : contre-exemple CE4 du rapporteur, une translation ne doit pas passer.
    let un = |i: usize| {
        let mut e = vec![0; 3];
        e[i] = 1;
        e
    };
    let t = Tranche {
        n: 3,
        champ: vec![vec![(vec![0, 0, 0], q(1, 1))], vec![(un(1), q(1, 1))], vec![(un(2), q(-1, 1))]],
        gamma: vec![vec![q(0, 1), q(1, 1)], vec![q(0, 1)], vec![q(0, 1)]],
        e: vec![
            vec![vec![q(0, 1)], vec![q(0, 1)]],
            vec![vec![q(1, 1)], vec![q(0, 1)]],
            vec![vec![q(0, 1)], vec![q(1, 1)]],
        ],
        a: vec![vec![q(1, 1)], vec![q(1, 1)]],
        c_min: None,
    };
    let g = Affine { b: vec![q(-1, 1), q(0, 1), q(0, 1)], ..Affine::identite(3) };
    let r = verifier_graphe(&Graphe { sommets: vec![vec![t]], aretes: vec![(0, 0, g)] }, 6, 3);
    assert!(
        r.tranches_en_defaut.is_empty() && r.jonctions_en_defaut.is_empty() && r.disj_en_defaut.is_empty(),
        "{:?}",
        r
    );
    assert!(r.aretes_en_defaut.is_empty(), "{:?}", r.aretes_en_defaut); // A = identité : J1, J2 sont des égalités
    assert_eq!(r.ordre_du_groupe, None);
    assert!(!r.ok());
}

#[test]
fn jonction_interne_renversee_compte_dans_le_signe() {
    // V = (1, x2, −x3), symétrique par (x2, x3) ↦ (−x2, −x3). Tube de deux tranches : A sur x1 ∈ [0, 1/2] avec E = (e2, e3),
    // B sur x1 ∈ [1/2, 1] avec E = (−e2, −e3) (image de A par la symétrie). Jonction interne A → B renversée (−1) ;
    // arête 0 → 0 par x1 ↦ x1 − 1 : A_ε = −I, renversée aussi (−1). Signe de l'arête : (−1)(−1) = +1.
    let un = |i: usize| {
        let mut e = vec![0; 3];
        e[i] = 1;
        e
    };
    let champ = vec![vec![(vec![0, 0, 0], q(1, 1))], vec![(un(1), q(1, 1))], vec![(un(2), q(-1, 1))]];
    let tr = |x0: (i64, i64), sg: i64| Tranche {
        n: 3,
        champ: champ.clone(),
        gamma: vec![vec![q(x0.0, x0.1), q(1, 2)], vec![q(0, 1)], vec![q(0, 1)]],
        e: vec![
            vec![vec![q(0, 1)], vec![q(0, 1)]],
            vec![vec![q(sg, 1)], vec![q(0, 1)]],
            vec![vec![q(0, 1)], vec![q(sg, 1)]],
        ],
        a: vec![vec![q(1, 1)], vec![q(1, 1)]],
        c_min: None,
    };
    let g = Affine { b: vec![q(-1, 1), q(0, 1), q(0, 1)], ..Affine::identite(3) };
    let r =
        verifier_graphe(&Graphe { sommets: vec![vec![tr((0, 1), 1), tr((1, 2), -1)]], aretes: vec![(0, 0, g)] }, 6, 3);
    assert!(
        r.tranches_en_defaut.is_empty() && r.jonctions_en_defaut.is_empty() && r.aretes_en_defaut.is_empty(),
        "{:?}",
        r
    );
    assert_eq!(r.signee, vec![vec![1]], "signe interne −1 fois signe d'arête −1");
}
