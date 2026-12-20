//! Test 2 de INTERFACE-INTEGRATEUR.md : non-régression du retour polaire (verdicts de l'ancien retour.rs).
use gnoyau::arith::Iv;
use gnoyau::flot::Retour;

fn pt(a: f64) -> Iv {
    Iv { lo: a, hi: a }
}

/// ẋ = λx − y − x r², ẏ = x + λy − y r² : ṙ = λr − r³ ; un cycle r* = √λ = 0,2 (λ = 0,04), simple.
#[test]
fn hopf_un_cycle() {
    let l = 0.04;
    let p = vec![((1, 0), pt(l)), ((0, 1), pt(-1.0)), ((3, 0), pt(-1.0)), ((1, 2), pt(-1.0))];
    let q = vec![((1, 0), pt(1.0)), ((0, 1), pt(l)), ((2, 1), pt(-1.0)), ((0, 3), pt(-1.0))];
    let ret = Retour::nouveau(&p, &q).unwrap();
    assert!(ret.deplacement(&pt(0.1)).unwrap().d.lo > 0.0);
    let c = ret.compte(0.05, 0.5);
    assert!(c.non_resolus.is_empty(), "{:?}", c.non_resolus);
    assert_eq!(c.zeros, Some(1));
    assert_eq!(ret.compte(0.25, 0.5).zeros, Some(0));
}
