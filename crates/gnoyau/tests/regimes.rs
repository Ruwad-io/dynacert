use gnoyau::regimes::*;
use rug::{Integer, Rational};

/// Graphe du certificat de Hénon (temps-discret-jeux/henon/certificat_K12_5.json) : N0 = 0, B0..B17 = 1..18 ;
/// 20 arêtes : N0→N0, N0→B0, B_i→B_{i+1}, B17→N0. Signes exacts lus sur (J1) (union-g/proto/henon_trace.py) :
/// N0→N0, N0→B0 et B17→N0 renversées, les 17 autres directes.
fn henon() -> (usize, Vec<(usize, usize, i32)>) {
    let mut e = vec![(0, 0, -1), (0, 1, -1), (18, 0, -1)];
    for i in 1..18 {
        e.push((i, i + 1, 1));
    }
    (19, e)
}

fn matrices(n: usize, e: &[(usize, usize, i32)]) -> (Vec<Vec<i64>>, Vec<Vec<i64>>) {
    let (mut a, mut m) = (vec![vec![0i64; n]; n], vec![vec![0i64; n]; n]);
    for &(v, w, s) in e {
        a[w][v] += 1;
        m[w][v] += s as i64;
    }
    (a, m)
}

fn poly(c: &[(usize, i64)], n: usize) -> Vec<Integer> {
    let mut p = vec![Integer::new(); n + 1];
    for &(k, v) in c {
        p[k] = Integer::from(v);
    }
    p
}

#[test]
fn henon_zeta_indices_equilibre() {
    let (n, e) = henon();
    let (a, m) = matrices(n, &e);
    // valeurs de référence : union-g/proto/resultats_henon_spectre.json
    assert_eq!(zeta(&a), poly(&[(0, 1), (1, -1), (19, -1)], 19)); // det(I − tA) = 1 − t − t¹⁹
    assert_eq!(zeta(&m), poly(&[(0, 1), (1, 1), (19, -1)], 19)); // det(I − tM±) = 1 + t − t¹⁹
    let ind = indices_lefschetz(&m, 21);
    // tr(M±^p) = −1, 1, −1, … pour p ≤ 18, puis 18, −19, 20 : ind = −tr
    assert_eq!(ind[0], 1);
    assert_eq!(ind[1], -1);
    assert_eq!(ind[18], -18);
    assert_eq!(ind[19], 19);
    assert_eq!(ind[20], -20);
    // la boucle N0→N0 renverse, le tour de longueur 19 ne renverse pas : ni équilibré ni anti-équilibré, ρ(M±) < ρ(A)
    assert_eq!(equilibre(n, &e), Equilibre::Ni);
}

#[test]
fn cas_a_la_main() {
    // CE-C2 de UNION.md (fer à cheval à une branche renversée) : deux sommets, quatre arêtes, celles issues de la bande
    // directe de signe +1, les autres −1. M± = [[1, −1], [1, −1]] est nilpotente : toutes les traces signées sont nulles.
    let e2 = vec![(0, 0, 1), (0, 1, 1), (1, 0, -1), (1, 1, -1)];
    let (a2, m2) = matrices(2, &e2);
    assert_eq!(m2, vec![vec![1, -1], vec![1, -1]]);
    assert_eq!(zeta(&m2), vec![Integer::from(1)]);
    assert_eq!(zeta(&a2), vec![Integer::from(1), Integer::from(-2)]);
    assert!(indices_lefschetz(&m2, 6).iter().all(|x| *x == 0));
    assert_eq!(equilibre(2, &e2), Equilibre::Ni);
    // même algèbre sur un sommet et deux boucles (deux branches sur un seul cube, comme proto/jouet_renverse.py)
    let e = vec![(0, 0, 1), (0, 0, -1)];
    let (a, m) = matrices(1, &e);
    assert_eq!(zeta(&m), vec![Integer::from(1)]);
    assert_eq!(zeta(&a), vec![Integer::from(1), Integer::from(-2)]);
    assert!(indices_lefschetz(&m, 6).iter().all(|x| *x == 0));
    assert_eq!(equilibre(1, &e), Equilibre::Ni);
    // deux sommets, cycle de longueur 2 de signe + fait de deux arêtes renversées : équilibré (σ = (+, −))
    assert_eq!(equilibre(2, &[(0, 1, -1), (1, 0, -1)]), Equilibre::Equilibre);
    // une boucle renversée seule : anti-équilibré (signe = (−1)^longueur)
    assert_eq!(equilibre(1, &[(0, 0, -1)]), Equilibre::AntiEquilibre);
    // A non primitive (période 2) : 2-cycle de signe − et 4-cycle de signe + par le sommet 0. Ni équilibré ni anti-équilibré,
    // et pourtant ρ(M±) = ρ(A) : det(I − tA) = 1 − t² − t⁴, det(I − tM±) = 1 + t² − t⁴ (mêmes modules de racines).
    let e3 = vec![(0, 1, -1), (1, 0, 1), (0, 2, 1), (2, 3, 1), (3, 4, 1), (4, 0, 1)];
    let (a3, m3) = matrices(5, &e3);
    assert_eq!(equilibre(5, &e3), Equilibre::Ni);
    assert_eq!(zeta(&a3), [1, 0, -1, 0, -1].map(Integer::from).to_vec());
    assert_eq!(zeta(&m3), [1, 0, 1, 0, -1].map(Integer::from).to_vec());
    // décalage complet à deux symboles, tout direct : det(I − tM) = 1 − 2t pour M = [[1,1],[1,1]]
    assert_eq!(zeta(&[vec![1, 1], vec![1, 1]]), vec![Integer::from(1), Integer::from(-2)]);
}

#[test]
fn fourchette_a_la_main() {
    let q = |a: i64, b: i64| Rational::from((a, b));
    // un tube, τ ∈ [1, 2], h ∈ [3, 4] : la moyenne est dans [3, 4] ; la fourchette rend [3·1/2, 4·2/1] = [3/2, 8]
    let r = fourchette_moyenne(&[q(1, 1)], &[q(1, 1)], &[q(2, 1)], &[q(3, 1)], &[q(4, 1)]).unwrap();
    assert_eq!(r, (q(3, 2), q(8, 1)));
    // temps de vol exacts : la fourchette est la moyenne pondérée des bornes
    let f = regime_du_cycle(2, &[0, 1, 1]);
    assert_eq!(f, vec![q(1, 3), q(2, 3)]);
    let r = fourchette_moyenne(&f, &[q(1, 1), q(1, 1)], &[q(1, 1), q(1, 1)], &[q(0, 1), q(3, 1)], &[q(0, 1), q(3, 1)])
        .unwrap();
    assert_eq!(r, (q(2, 1), q(2, 1)));
    // observable négative : bornes dans le bon sens
    let r = fourchette_moyenne(&[q(1, 1)], &[q(1, 1)], &[q(2, 1)], &[q(-4, 1)], &[q(-3, 1)]).unwrap();
    assert_eq!(r, (q(-8, 1), q(-3, 2)));
    assert!(fourchette_moyenne(&[q(1, 1)], &[q(0, 1)], &[q(2, 1)], &[q(3, 1)], &[q(4, 1)]).is_none());
}

#[test]
fn polynome_torsion_henon_et_specialisation() {
    // Hénon : Δ = 1 + x_a − x^b (boucle renversée a, cycle direct b de longueur 19, non disjoints)
    let mut e = vec![(0usize, 0usize, -1i32), (0, 1, -1), (18, 0, -1)];
    for i in 1..18 {
        e.push((i, i + 1, 1));
    }
    let mut t: Vec<(usize, i32)> = polynome_torsion(19, &e).iter().map(|(a, c)| (a.len(), *c)).collect();
    t.sort();
    assert_eq!(t, vec![(0, 1), (1, 1), (19, -1)]);
    // spécialisation x_ε = t : on retrouve zeta(M±) ; x_ε = s_ε t : zeta(A). Trois exemples, dont deux cycles disjoints.
    for (n, e) in [
        (19usize, e.clone()),
        (2, vec![(0, 0, 1), (1, 1, 1), (0, 1, -1), (1, 0, -1)]),
        (5, vec![(0, 1, -1), (1, 0, 1), (0, 2, 1), (2, 3, 1), (3, 4, 1), (4, 0, 1), (3, 3, -1)]),
    ] {
        let (a, m) = matrices(n, &e);
        let (za, zm) = (zeta(&a), zeta(&m));
        let mut pm = vec![Integer::from(0); n + 1];
        let mut pa = vec![Integer::from(0); n + 1];
        for (ar, c) in polynome_torsion(n, &e) {
            let s: i32 = ar.iter().map(|&i| e[i].2).product();
            pm[ar.len()] += c;
            pa[ar.len()] += c * s;
        }
        let rogne = |mut v: Vec<Integer>| {
            while v.len() > 1 && *v.last().unwrap() == 0 {
                v.pop();
            }
            v
        };
        assert_eq!(rogne(pm), rogne(zm));
        assert_eq!(rogne(pa), rogne(za));
    }
    // Lorenz (matrice χ de MSW) : tous les cycles simples sont directs, Δ = Θ (équilibré) ; 5 termes
    assert_eq!(polynome_torsion(2, &[(0, 0, 1), (1, 1, 1), (0, 1, -1), (1, 0, -1)]).len(), 5);
}
