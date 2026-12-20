//! Comparison with the earlier implementations (cones_standard.py and cones_rs): standard map, segment
//! {0} × [0, 1/2] (enough by symmetry, THEORIE-CONSERVATIF cor. C-K′). Same verdicts: certified at k = 6/5,
//! 11/10, 21/20, 1; and the criterion never concludes at the hyperbolic fixed point (1/2, 0) (§4, incompleteness).
use gnoyau::cones_torsion::{appeler_json, certifier, Regles, Torsion};
use serde_json::json;

fn standard(p: i64, q: i64) -> Torsion {
    Torsion { a: vec![], b: vec![(-p, q)] }
}

#[test]
fn standard_sans_cercle() {
    for &(p, q) in &[(6, 5), (11, 10), (21, 20), (1, 1)] {
        let c = certifier(&standard(p, q), 0.0, 0.0, 0.5, 80, &Regles::defaut());
        assert!(c.dures.is_empty(), "k = {p}/{q} : boîtes dures");
        assert!(!c.boites.is_empty());
    }
}

#[test]
fn point_hyperbolique_jamais() {
    // tiny segment around the hyperbolic fixed point (1/2, 0): no conclusion
    let c = certifier(&standard(1, 1), 0.5, -1e-12, 1e-12, 40, &Regles { larg_min: 1e-11, marge: 4, morceaux: 1 });
    assert!(!c.dures.is_empty(), "le critère ne doit pas conclure au point hyperbolique");
}

#[test]
fn json() {
    let r = appeler_json(&json!({"b": [[-1, 1]], "x0": 0.0, "y": [0.0, 0.5], "nmax": 80})).unwrap();
    assert_eq!(r["verdict"], "certifié");
}
