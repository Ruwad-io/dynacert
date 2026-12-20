//! Test 2 of INTERFACE-INTEGRATEUR: non-regression of the polar return (verdicts of the former retour.rs).
use dynacert::arith::Iv;
use dynacert::flow::Return;

fn pt(a: f64) -> Iv {
    Iv { lo: a, hi: a }
}

/// ẋ = λx − y − x r², ẏ = x + λy − y r²: ṙ = λr − r³; one cycle r* = √λ = 0.2 (λ = 0.04), simple.
#[test]
fn hopf_one_cycle() {
    let l = 0.04;
    let p = vec![((1, 0), pt(l)), ((0, 1), pt(-1.0)), ((3, 0), pt(-1.0)), ((1, 2), pt(-1.0))];
    let q = vec![((1, 0), pt(1.0)), ((0, 1), pt(l)), ((2, 1), pt(-1.0)), ((0, 3), pt(-1.0))];
    let ret = Return::new_one(&p, &q).unwrap();
    assert!(ret.displacement(&pt(0.1)).unwrap().d.lo > 0.0);
    let c = ret.count(0.05, 0.5);
    assert!(c.unresolved.is_empty(), "{:?}", c.unresolved);
    assert_eq!(c.zeros, Some(1));
    assert_eq!(ret.count(0.25, 0.5).zeros, Some(0));
}

/// Quadratic field of case 63 (Hilbert 16, centre rounded to 1/256, a1 at the centre of its box) at μ1 = −1/64: the Hopf
/// cycle (radius ≈ 0.16) lies beyond the reach of the local Rolle wall; the return map counts it exactly.
#[test]
fn case_63_hopf_cycle() {
    let m = -1.0 / 64.0;
    let p = vec![
        ((1, 0), pt(m)),
        ((0, 1), pt(-1.0)),
        ((2, 0), pt(143.0 / 128.0)),
        ((0, 2), pt(91.0 / 128.0)),
        ((1, 1), pt(45.0 / 64.0)),
    ];
    let q = vec![
        ((0, 1), pt(m)),
        ((1, 0), pt(1.0)),
        ((1, 1), pt(-45.0 / 64.0)),
        ((2, 0), pt(-51.0 / 64.0)),
        ((0, 2), pt(51.0 / 64.0)),
    ];
    let ret = Return::new_one(&p, &q).unwrap();
    // d' at a point is enclosed tightly (the variational equation is integrated with the trajectory)
    let w = ret.displacement(&pt(0.15)).unwrap().ln_v;
    assert!(w.hi - w.lo < 1e-6, "{w:?}");
    assert_eq!(ret.count(0.0, 0.05).zeros, Some(0));
    assert_eq!(ret.count(0.15, 0.2).zeros, Some(1));
}
