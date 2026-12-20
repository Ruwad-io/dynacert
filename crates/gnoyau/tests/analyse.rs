mod commun;
use gnoyau::analyse::*;
use rug::{Integer, Rational};

#[test]
fn conley_cas_a_la_main() {
    // boucle s = +1 : I − M± = 0 → H2 = Z, H1 = Z ; boucle s = −1 : I − M± = 2 → H2 = 0, H1 = Z/2 (Möbius) ; THEORIE-G §13.
    let a = analyser(&[vec![1]], &[vec![1]], 4);
    assert_eq!((a.dim_noyau, a.h1_libre, a.h1_torsion.len()), (1, 1, 0));
    let a = analyser(&[vec![1]], &[vec![-1]], 4);
    assert_eq!((a.dim_noyau, a.h1_libre), (0, 0));
    assert_eq!(a.h1_torsion, vec![Integer::from(2)]);
    // M± = [[1, 1], [1, 1]] : det(I − M±) = −1, indice trivial (exemple de THEORIE-G §13) ; décalage complet à 2 symboles :
    // ρ = 2, entropie ≥ log 2, tr A^p = 2^p.
    let a = analyser(&[vec![1, 1], vec![1, 1]], &[vec![1, 1], vec![1, 1]], 5);
    assert_eq!((a.dim_noyau, a.h1_libre, a.h1_torsion.len()), (0, 0, 0));
    assert!(a.rho_min <= 2 && a.rho_max >= 2 && a.rho_min > Integer::from(19) / Integer::from(10));
    assert!(a.entropie_min <= std::f64::consts::LN_2 && a.entropie_min > 0.6);
    assert_eq!(a.traces_a, [2, 4, 8, 16, 32].map(Integer::from).to_vec());
}

#[test]
fn smith_exacte() {
    let m = vec![
        vec![Integer::from(2), Integer::from(4), Integer::from(4)],
        vec![Integer::from(-6), Integer::from(6), Integer::from(12)],
        vec![Integer::from(10), Integer::from(-4), Integer::from(-16)],
    ];
    let (r, d) = smith(&m);
    assert_eq!(r, 3);
    assert_eq!(d, vec![Integer::from(2), Integer::from(6), Integer::from(12)]); // exemple classique de forme de Smith
}

#[test]
fn henon_valeurs_de_reference_union_g() {
    // union-g/proto/resultats_henon_trace.json (20 signes s_ε) et resultats_henon_spectre.json (traces, polynômes).
    let Some(chemin) = commun::pistes("union-g/proto") else { return };
    let lire = |f: &str| -> serde_json::Value {
        serde_json::from_str(&std::fs::read_to_string(chemin.join(f)).unwrap()).unwrap()
    };
    let tr = lire("resultats_henon_trace.json");
    let sp = lire("resultats_henon_spectre.json");
    let nom = |x: &str| if x == "N0" { 0 } else { 1 + x[1..].parse::<usize>().unwrap() };
    let n = 19;
    let (mut adj, mut sg) = (vec![vec![0usize; n]; n], vec![vec![0i64; n]; n]);
    for (k, s) in tr["signes"].as_object().unwrap() {
        let (v, w) = k.split_once("->").unwrap();
        adj[nom(v)][nom(w)] += 1;
        sg[nom(w)][nom(v)] += s.as_i64().unwrap();
    }
    let a = analyser(&adj, &sg, 40);
    let ref_a: Vec<Integer> =
        sp["traces_A"].as_array().unwrap().iter().map(|x| Integer::from(x.as_i64().unwrap())).collect();
    let ref_m: Vec<Integer> =
        sp["traces_M"].as_array().unwrap().iter().map(|x| Integer::from(x.as_i64().unwrap())).collect();
    assert_eq!(a.traces_a, ref_a);
    assert_eq!(a.traces_m, ref_m);
    // det(I − tA) = 1 − t − t¹⁹ ; det(I − tM±) = 1 + t − t¹⁹
    let mut pa = vec![Integer::new(); 20];
    pa[0] = 1.into();
    pa[1] = (-1).into();
    pa[19] = (-1).into();
    let mut pm = pa.clone();
    pm[1] = 1.into();
    assert_eq!(a.det_i_moins_ta, pa);
    assert_eq!(a.det_i_moins_tm, pm);
    let rho = sp["rho_A"].as_f64().unwrap();
    assert!(a.rho_min.to_f64() <= rho + 1e-12 && a.rho_max.to_f64() >= rho - 1e-12);
}

#[test]
fn rho_graphe_reductible() {
    // 0 → 1 → 2 (2 sans issue), composante {0} avec boucle double : ρ = 2 ; l'ancien minorant valait 0 ici.
    let adj = vec![vec![2, 1, 0], vec![0, 0, 1], vec![0, 0, 0]];
    let (lo, hi) = collatz_wielandt(&adj);
    assert!(lo == 2 && hi == 2);
    // nombre d'or derrière une source : 3 → {0,1} ; ρ = (1 + √5)/2
    let adj = vec![vec![1, 1, 0, 0], vec![1, 0, 0, 0], vec![0, 0, 0, 0], vec![1, 0, 1, 0]];
    let (lo, hi) = collatz_wielandt(&adj);
    let phi = (1.0 + 5f64.sqrt()) / 2.0;
    assert!(lo.to_f64() <= phi && hi.to_f64() >= phi && lo.to_f64() > 1.618);
}

#[test]
fn rayon_pondere_cas_a_la_main() {
    let q = |a: i64, b: i64| Rational::from((a, b));
    // sommes de lignes 2/3 : K = 1
    assert_eq!(rayon_pondere_sous_un(&[vec![q(1, 3), q(1, 3)], vec![q(1, 3), q(1, 3)]], 10), Some(1));
    // ρ = √(3/4) < 1 mais une somme de ligne vaut 3/2 : K = 2 (A² = (3/4) I)
    assert_eq!(rayon_pondere_sous_un(&[vec![q(0, 1), q(3, 2)], vec![q(1, 2), q(0, 1)]], 10), Some(2));
    // ρ = 1 (boucle de poids 1) et ρ = 2 : aucun K
    assert_eq!(rayon_pondere_sous_un(&[vec![q(1, 1)]], 50), None);
    assert_eq!(rayon_pondere_sous_un(&[vec![q(1, 1), q(1, 1)], vec![q(1, 1), q(1, 1)]], 20), None);
}

#[test]
fn fuite_henon_cap1() {
    // Conditions (E1) ρ(A(1/m)) < 1 et (E2) ρ(A(b/m)) < 1 de pistes/union-g/FLOT.md §7.1 sur le certificat de Hénon
    // K12_5_cap1 (19 cubes, 20 arêtes). Données : tests/donnees/henon_cap1_fuite.json, écrites par
    // pistes/union-g/proto/ur_henon_conditions.py (bornes m_ε exactes, même calcul que g-plus-loin §1135).
    let txt =
        std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/donnees/henon_cap1_fuite.json")).unwrap();
    let d: serde_json::Value = serde_json::from_str(&txt).unwrap();
    let n = d["n"].as_u64().unwrap() as usize;
    let b = Rational::from((3, 10));
    let mut e1 = vec![vec![Rational::new(); n]; n];
    let mut e2 = vec![vec![Rational::new(); n]; n];
    for a in d["aretes"].as_array().unwrap() {
        let (i, j) = (a[0].as_u64().unwrap() as usize, a[1].as_u64().unwrap() as usize);
        let m: Rational = a[2].as_str().unwrap().parse().unwrap();
        assert!(m > 1);
        e1[j][i] += Rational::from(m.recip_ref());
        e2[j][i] += Rational::from(&b / &m);
    }
    assert_eq!(d["aretes"].as_array().unwrap().len(), 20);
    let (k1, k2) = (rayon_pondere_sous_un(&e1, 200), rayon_pondere_sous_un(&e2, 200));
    assert!(k1.is_some() && k2.is_some(), "fuite non certifiée : {:?} {:?}", k1, k2);
    // mutation : sans dilatation (m = 1), le graphe a ρ(A) > 1 et le certificat doit manquer
    let mut a0 = vec![vec![Rational::new(); n]; n];
    for a in d["aretes"].as_array().unwrap() {
        a0[a[1].as_u64().unwrap() as usize][a[0].as_u64().unwrap() as usize] += 1;
    }
    assert_eq!(rayon_pondere_sous_un(&a0, 200), None);
}
