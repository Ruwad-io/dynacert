mod common;
use dynacert::analysis::*;
use rug::{Integer, Rational};

#[test]
fn conley_hand_case() {
    // loop s = +1: I − M± = 0 → H2 = Z, H1 = Z; loop s = −1: I − M± = 2 → H2 = 0, H1 = Z/2 (Möbius); THEORIE-G §13.
    let a = analyze(&[vec![1]], &[vec![1]], 4);
    assert_eq!((a.kernel_dim, a.h1_free, a.h1_torsion.len()), (1, 1, 0));
    let a = analyze(&[vec![1]], &[vec![-1]], 4);
    assert_eq!((a.kernel_dim, a.h1_free), (0, 0));
    assert_eq!(a.h1_torsion, vec![Integer::from(2)]);
    // M± = [[1, 1], [1, 1]]: det(I − M±) = −1, trivial index (example of THEORIE-G §13); full shift on 2 symbols:
    // ρ = 2, entropy ≥ log 2, tr A^p = 2^p.
    let a = analyze(&[vec![1, 1], vec![1, 1]], &[vec![1, 1], vec![1, 1]], 5);
    assert_eq!((a.kernel_dim, a.h1_free, a.h1_torsion.len()), (0, 0, 0));
    assert!(a.rho_min <= 2 && a.rho_max >= 2 && a.rho_min > Integer::from(19) / Integer::from(10));
    assert!(a.min_entropy <= std::f64::consts::LN_2 && a.min_entropy > 0.6);
    assert_eq!(a.traces_a, [2, 4, 8, 16, 32].map(Integer::from).to_vec());
}

#[test]
fn exact_smith() {
    let m = vec![
        vec![Integer::from(2), Integer::from(4), Integer::from(4)],
        vec![Integer::from(-6), Integer::from(6), Integer::from(12)],
        vec![Integer::from(10), Integer::from(-4), Integer::from(-16)],
    ];
    let (r, d) = smith(&m);
    assert_eq!(r, 3);
    assert_eq!(d, vec![Integer::from(2), Integer::from(6), Integer::from(12)]); // classic Smith form example
}

#[test]
fn henon_reference_values_union_g() {
    // union-g/proto/resultats_henon_trace.json (20 signs s_ε) and resultats_henon_spectre.json (traces, polynomials).
    let Some(path) = common::data_root("union-g/proto") else { return };
    let read = |f: &str| -> serde_json::Value {
        // stored with the old French keys: read through the transition layer
        dynacert::legacy::normalize(&serde_json::from_str(&std::fs::read_to_string(path.join(f)).unwrap()).unwrap())
    };
    let tr = read("resultats_henon_trace.json");
    let sp = read("resultats_henon_spectre.json");
    let name = |x: &str| if x == "N0" { 0 } else { 1 + x[1..].parse::<usize>().unwrap() };
    let n = 19;
    let (mut adj, mut sg) = (vec![vec![0usize; n]; n], vec![vec![0i64; n]; n]);
    for (k, s) in tr["signs"].as_object().unwrap() {
        let (v, w) = k.split_once("->").unwrap();
        adj[name(v)][name(w)] += 1;
        sg[name(w)][name(v)] += s.as_i64().unwrap();
    }
    let a = analyze(&adj, &sg, 40);
    let ref_a: Vec<Integer> =
        sp["traces_A"].as_array().unwrap().iter().map(|x| Integer::from(x.as_i64().unwrap())).collect();
    let ref_m: Vec<Integer> =
        sp["traces_M"].as_array().unwrap().iter().map(|x| Integer::from(x.as_i64().unwrap())).collect();
    assert_eq!(a.traces_a, ref_a);
    assert_eq!(a.traces_m, ref_m);
    // det(I − tA) = 1 − t − t¹⁹; det(I − tM±) = 1 + t − t¹⁹
    let mut pa = vec![Integer::new(); 20];
    pa[0] = 1.into();
    pa[1] = (-1).into();
    pa[19] = (-1).into();
    let mut pm = pa.clone();
    pm[1] = 1.into();
    assert_eq!(a.det_i_minus_ta, pa);
    assert_eq!(a.det_i_minus_tm, pm);
    let rho = sp["rho_A"].as_f64().unwrap();
    assert!(a.rho_min.to_f64() <= rho + 1e-12 && a.rho_max.to_f64() >= rho - 1e-12);
}

#[test]
fn rho_reducible_graph() {
    // 0 → 1 → 2 (2 is a dead end), component {0} with a double loop: ρ = 2; the old lower bound was 0 here.
    let adj = vec![vec![2, 1, 0], vec![0, 0, 1], vec![0, 0, 0]];
    let (lo, hi) = collatz_wielandt(&adj);
    assert!(lo == 2 && hi == 2);
    // golden ratio behind a source: 3 → {0,1}; ρ = (1 + √5)/2
    let adj = vec![vec![1, 1, 0, 0], vec![1, 0, 0, 0], vec![0, 0, 0, 0], vec![1, 0, 1, 0]];
    let (lo, hi) = collatz_wielandt(&adj);
    let phi = (1.0 + 5f64.sqrt()) / 2.0;
    assert!(lo.to_f64() <= phi && hi.to_f64() >= phi && lo.to_f64() > 1.618);
}

#[test]
fn weighted_radius_hand_case() {
    let q = |a: i64, b: i64| Rational::from((a, b));
    // row sums 2/3: K = 1
    assert_eq!(weighted_radius_below_one(&[vec![q(1, 3), q(1, 3)], vec![q(1, 3), q(1, 3)]], 10), Some(1));
    // ρ = √(3/4) < 1 but one row sum is 3/2: K = 2 (A² = (3/4) I)
    assert_eq!(weighted_radius_below_one(&[vec![q(0, 1), q(3, 2)], vec![q(1, 2), q(0, 1)]], 10), Some(2));
    // ρ = 1 (loop of weight 1) and ρ = 2: no K
    assert_eq!(weighted_radius_below_one(&[vec![q(1, 1)]], 50), None);
    assert_eq!(weighted_radius_below_one(&[vec![q(1, 1), q(1, 1)], vec![q(1, 1), q(1, 1)]], 20), None);
}

#[test]
fn henon_cap1_escape() {
    // Conditions (E1) ρ(A(1/m)) < 1 and (E2) ρ(A(b/m)) < 1 of FLOT §7.1 on the Hénon certificate
    // K12_5_cap1 (19 cubes, 20 edges). Data: tests/donnees/henon_cap1_fuite.json, written by
    // an independent Python script (exact bounds m_ε).
    let txt =
        std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/henon_cap1_fuite.json")).unwrap();
    let d: serde_json::Value = serde_json::from_str(&txt).unwrap();
    let n = d["n"].as_u64().unwrap() as usize;
    let b = Rational::from((3, 10));
    let mut e1 = vec![vec![Rational::new(); n]; n];
    let mut e2 = vec![vec![Rational::new(); n]; n];
    for a in d["edges"].as_array().unwrap() {
        let (i, j) = (a[0].as_u64().unwrap() as usize, a[1].as_u64().unwrap() as usize);
        let m: Rational = a[2].as_str().unwrap().parse().unwrap();
        assert!(m > 1);
        e1[j][i] += Rational::from(m.recip_ref());
        e2[j][i] += Rational::from(&b / &m);
    }
    assert_eq!(d["edges"].as_array().unwrap().len(), 20);
    let (k1, k2) = (weighted_radius_below_one(&e1, 200), weighted_radius_below_one(&e2, 200));
    assert!(k1.is_some() && k2.is_some(), "escape not certified: {:?} {:?}", k1, k2);
    // mutation: without dilation (m = 1), the graph has ρ(A) > 1 and the certificate must fail
    let mut a0 = vec![vec![Rational::new(); n]; n];
    for a in d["edges"].as_array().unwrap() {
        a0[a[1].as_u64().unwrap() as usize][a[0].as_u64().unwrap() as usize] += 1;
    }
    assert_eq!(weighted_radius_below_one(&a0, 200), None);
}
