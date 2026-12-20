// Known case computed by hand: Φ = 1 + s² + δ s on [-1, 1], |δ| ≤ r; min = 2 − r at s = ±1 (r ≤ 2).
use dynacert::param_range::{verify, worst_value, Task, Verdict};
use rug::Rational;
fn q(a: i64, b: i64) -> Rational {
    Rational::from((a, b))
}
fn t(r: Rational) -> Task {
    Task { phi: vec![vec![q(1, 1), q(0, 1), q(1, 1)], vec![q(0, 1), q(1, 1)]], r: vec![r], lo: q(-1, 1), hi: q(1, 1) }
}
#[test]
fn threshold_at_two() {
    assert!(matches!(verify(&t(q(199, 100)), 40), Verdict::Proved { .. }));
    assert!(matches!(verify(&t(q(201, 100)), 40), Verdict::False { .. }));
    assert_eq!(worst_value(&t(q(3, 2)), &q(1, 1)), q(1, 2));
}
