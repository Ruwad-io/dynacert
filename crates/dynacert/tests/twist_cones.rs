//! Comparison with the earlier implementations (cones_standard.py and cones_rs): standard map, segment
//! {0} × [0, 1/2] (enough by symmetry, THEORIE-CONSERVATIF cor. C-K′). Same verdicts: certified at k = 6/5,
//! 11/10, 21/20, 1; and the criterion never concludes at the hyperbolic fixed point (1/2, 0) (§4, incompleteness).
use dynacert::twist_cones::{call_json, certify, Rules, Twist};
use serde_json::json;

fn standard(p: i64, q: i64) -> Twist {
    Twist { a: vec![], b: vec![(-p, q)] }
}

#[test]
fn standard_without_circle() {
    for &(p, q) in &[(6, 5), (11, 10), (21, 20), (1, 1)] {
        let c = certify(&standard(p, q), 0.0, 0.0, 0.5, 80, &Rules::standard());
        assert!(c.hard.is_empty(), "k = {p}/{q}: hard boxes");
        assert!(!c.boxes.is_empty());
    }
}

#[test]
fn hyperbolic_point_never() {
    // tiny segment around the hyperbolic fixed point (1/2, 0): no conclusion
    let c = certify(&standard(1, 1), 0.5, -1e-12, 1e-12, 40, &Rules { min_width: 1e-11, margin: 4, pieces: 1 });
    assert!(!c.hard.is_empty(), "the criterion must not conclude at the hyperbolic point");
}

#[test]
fn json() {
    let r = call_json(&json!({"b": [[-1, 1]], "x0": 0.0, "y": [0.0, 0.5], "nmax": 80})).unwrap();
    assert_eq!(r["verdict"], "certified");
}
