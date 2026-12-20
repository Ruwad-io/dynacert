//! Exact downstream inequalities for the two Lorenz section branches.
//! The derivative lower bounds are hypotheses from a separate CAPD run.
use rug::{ops::Pow, Rational};

#[test]
fn branch_weights_give_ten_over_269() {
    // Decimal lower bounds rounded down from the second R/RL run.
    let a = [Rational::from((976, 1_000_000_000)), Rational::from((23, 1_000_000_000_000_i64))];
    let weights = [Rational::from((5978, 10000)), Rational::from((4022, 10000))];
    assert_eq!(Rational::from(&weights[0] + &weights[1]), 1);
    for (weight, bound) in weights.into_iter().zip(a) {
        assert!(weight > 0 && bound > 0 && bound < 1);
        assert!(weight.pow(269_u32) < bound.pow(10_u32));
    }
}

#[test]
fn positive_representatives_in_the_enlarged_chart() {
    // Uniform absolute majorants in descending order for the seven
    // nonconstant coefficients, in units of 10^-6, from params_R_RL_e5_b.
    let radius = Rational::from((3, 2));
    let mut error = Rational::from(0);
    for majorant in [1, 2, 10, 106, 1428, 19371, 43748] {
        error += Rational::from((majorant, 1_000_000));
        error *= &radius;
    }
    // Constant coefficient > 1.85 and enlarged vertical half-width < 0.001.
    let lower = Rational::from((185, 100)) - error - Rational::from((1, 1000));
    assert!(lower > Rational::from((17, 10)));
}
