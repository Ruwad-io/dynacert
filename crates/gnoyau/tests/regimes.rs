use gnoyau::regimes::*;
use rug::{Integer, Rational};

/// Graph of the Hénon certificate (certificat_K12_5.json): N0 = 0, B0..B17 = 1..18;
/// 20 edges: N0→N0, N0→B0, B_i→B_{i+1}, B17→N0. Exact signs read on (J1) (henon_trace.py):
/// N0→N0, N0→B0 and B17→N0 reversed, the other 17 direct.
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
    // reference values: resultats_henon_spectre.json
    assert_eq!(zeta(&a), poly(&[(0, 1), (1, -1), (19, -1)], 19)); // det(I − tA) = 1 − t − t¹⁹
    assert_eq!(zeta(&m), poly(&[(0, 1), (1, 1), (19, -1)], 19)); // det(I − tM±) = 1 + t − t¹⁹
    let ind = indices_lefschetz(&m, 21);
    // tr(M±^p) = −1, 1, −1, … for p ≤ 18, then 18, −19, 20: ind = −tr
    assert_eq!(ind[0], 1);
    assert_eq!(ind[1], -1);
    assert_eq!(ind[18], -18);
    assert_eq!(ind[19], 19);
    assert_eq!(ind[20], -20);
    // the loop N0→N0 reverses, the tour of length 19 does not: neither balanced nor anti-balanced, ρ(M±) < ρ(A)
    assert_eq!(equilibre(n, &e), Equilibre::Ni);
}

#[test]
fn cas_a_la_main() {
    // CE-C2 of UNION (horseshoe with one reversed branch): two vertices, four edges, those leaving the direct
    // strip with sign +1, the others −1. M± = [[1, −1], [1, −1]] is nilpotent: every signed trace is zero.
    let e2 = vec![(0, 0, 1), (0, 1, 1), (1, 0, -1), (1, 1, -1)];
    let (a2, m2) = matrices(2, &e2);
    assert_eq!(m2, vec![vec![1, -1], vec![1, -1]]);
    assert_eq!(zeta(&m2), vec![Integer::from(1)]);
    assert_eq!(zeta(&a2), vec![Integer::from(1), Integer::from(-2)]);
    assert!(indices_lefschetz(&m2, 6).iter().all(|x| *x == 0));
    assert_eq!(equilibre(2, &e2), Equilibre::Ni);
    // same algebra on one vertex and two loops (two branches on a single cube, as in jouet_renverse.py)
    let e = vec![(0, 0, 1), (0, 0, -1)];
    let (a, m) = matrices(1, &e);
    assert_eq!(zeta(&m), vec![Integer::from(1)]);
    assert_eq!(zeta(&a), vec![Integer::from(1), Integer::from(-2)]);
    assert!(indices_lefschetz(&m, 6).iter().all(|x| *x == 0));
    assert_eq!(equilibre(1, &e), Equilibre::Ni);
    // two vertices, cycle of length 2 with sign + made of two reversed edges: balanced (σ = (+, −))
    assert_eq!(equilibre(2, &[(0, 1, -1), (1, 0, -1)]), Equilibre::Equilibre);
    // a single reversed loop: anti-balanced (sign = (−1)^length)
    assert_eq!(equilibre(1, &[(0, 0, -1)]), Equilibre::AntiEquilibre);
    // A not primitive (period 2): 2-cycle with sign − and 4-cycle with sign + through vertex 0. Neither balanced nor anti-balanced,
    // and yet ρ(M±) = ρ(A): det(I − tA) = 1 − t² − t⁴, det(I − tM±) = 1 + t² − t⁴ (same root moduli).
    let e3 = vec![(0, 1, -1), (1, 0, 1), (0, 2, 1), (2, 3, 1), (3, 4, 1), (4, 0, 1)];
    let (a3, m3) = matrices(5, &e3);
    assert_eq!(equilibre(5, &e3), Equilibre::Ni);
    assert_eq!(zeta(&a3), [1, 0, -1, 0, -1].map(Integer::from).to_vec());
    assert_eq!(zeta(&m3), [1, 0, 1, 0, -1].map(Integer::from).to_vec());
    // full shift on two symbols, all direct: det(I − tM) = 1 − 2t for M = [[1,1],[1,1]]
    assert_eq!(zeta(&[vec![1, 1], vec![1, 1]]), vec![Integer::from(1), Integer::from(-2)]);
}

#[test]
fn fourchette_a_la_main() {
    let q = |a: i64, b: i64| Rational::from((a, b));
    // one tube, τ ∈ [1, 2], h ∈ [3, 4]: the average is in [3, 4]; the range returns [3·1/2, 4·2/1] = [3/2, 8]
    let r = fourchette_moyenne(&[q(1, 1)], &[q(1, 1)], &[q(2, 1)], &[q(3, 1)], &[q(4, 1)]).unwrap();
    assert_eq!(r, (q(3, 2), q(8, 1)));
    // exact flight times: the range is the weighted mean of the bounds
    let f = regime_du_cycle(2, &[0, 1, 1]);
    assert_eq!(f, vec![q(1, 3), q(2, 3)]);
    let r = fourchette_moyenne(&f, &[q(1, 1), q(1, 1)], &[q(1, 1), q(1, 1)], &[q(0, 1), q(3, 1)], &[q(0, 1), q(3, 1)])
        .unwrap();
    assert_eq!(r, (q(2, 1), q(2, 1)));
    // negative observable: bounds in the right order
    let r = fourchette_moyenne(&[q(1, 1)], &[q(1, 1)], &[q(2, 1)], &[q(-4, 1)], &[q(-3, 1)]).unwrap();
    assert_eq!(r, (q(-8, 1), q(-3, 2)));
    assert!(fourchette_moyenne(&[q(1, 1)], &[q(0, 1)], &[q(2, 1)], &[q(3, 1)], &[q(4, 1)]).is_none());
}

#[test]
fn polynome_torsion_henon_et_specialisation() {
    // Hénon: Δ = 1 + x_a − x^b (reversed loop a, direct cycle b of length 19, not disjoint)
    let mut e = vec![(0usize, 0usize, -1i32), (0, 1, -1), (18, 0, -1)];
    for i in 1..18 {
        e.push((i, i + 1, 1));
    }
    let mut t: Vec<(usize, i32)> = polynome_torsion(19, &e).iter().map(|(a, c)| (a.len(), *c)).collect();
    t.sort();
    assert_eq!(t, vec![(0, 1), (1, 1), (19, -1)]);
    // specialisation x_ε = t: gives zeta(M±); x_ε = s_ε t: zeta(A). Three examples, including two disjoint cycles.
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
    // Lorenz (MSW χ matrix): every simple cycle is direct, Δ = Θ (balanced); 5 terms
    assert_eq!(polynome_torsion(2, &[(0, 0, 1), (1, 1, 1), (0, 1, -1), (1, 0, -1)]).len(), 5);
}
