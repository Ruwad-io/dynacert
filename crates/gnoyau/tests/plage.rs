// Cas connu calculé à la main : Φ = 1 + s² + δ s sur [-1, 1], |δ| ≤ r ; min = 2 − r en s = ±1 (r ≤ 2).
use gnoyau::plage::{pire_valeur, verifier, Tache, Verdict};
use rug::Rational;
fn q(a: i64, b: i64) -> Rational {
    Rational::from((a, b))
}
fn t(r: Rational) -> Tache {
    Tache { phi: vec![vec![q(1, 1), q(0, 1), q(1, 1)], vec![q(0, 1), q(1, 1)]], r: vec![r], lo: q(-1, 1), hi: q(1, 1) }
}
#[test]
fn seuil_a_deux() {
    assert!(matches!(verifier(&t(q(199, 100)), 40), Verdict::Prouve { .. }));
    assert!(matches!(verifier(&t(q(201, 100)), 40), Verdict::Faux { .. }));
    assert_eq!(pire_valeur(&t(q(3, 2)), &q(1, 1)), q(1, 2));
}
