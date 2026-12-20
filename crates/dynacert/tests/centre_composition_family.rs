//! A whole one-parameter family of cubic centres certified by one composition identity (THEORIE-COMPLETUDE §16.5).
//! Nicklason's family (EJDE 2015, as quoted by Giné–Llibre, Mosc. Math. J. 18, 2018, system (11)):
//!   ẋ = −y − A x² − x y − A x³,
//!   ẏ = x + x² + (2A − 1) x y − (2/3) y² + 2A(1 − 5A) x³ + ((2A − 1)/3) x² y.
//! With Y = y + A x² it is a Cherkas system ẋ = −(1 + x) Y, Ẏ = P0 + P1 Y − (2/3) Y², and on the curve w³ = 1 + x
//! its Liénard data are G = Φ_A(h), F = −h − h²/9, with h = 3(w − 1)²(w + 2)/(2w) and
//!   Φ_A(h) = h − 3A(4A − 1) h² − (4/9) A(4A − 1) h³ − (2/81) A(4A − 1) h⁴.
//! F and G are both functions of h, and the involution component K = v²w + vw² − 2 of {h(v) = h(w)} passes through
//! (1, 1) with slope −1: by Cherkas' criterion the origin is a centre for every real A. A is a polynomial variable
//! here, so each identity holds for all A at once. The coefficients of Φ_A come from a sympy proposer
//! (pistes/completude-g/code/centre-composition/); the judge only multiplies.
use dynacert::algebra::{self, P};
use rug::Rational;

const NV: usize = 3; // 0 = A, 1 = w, 2 = Y

fn q(n: i64, d: i64) -> P {
    algebra::constant(NV, Rational::from((n, d)))
}
fn c(n: i64) -> P {
    q(n, 1)
}
fn var(i: usize) -> P {
    algebra::variable(NV, i)
}
fn mul(a: &P, b: &P) -> P {
    algebra::compact(&algebra::product_(a, b))
}
fn add(a: &P, b: &P) -> P {
    algebra::compact(&algebra::sum_(a, b))
}
fn sub(a: &P, b: &P) -> P {
    algebra::compact(&algebra::difference(a, b))
}
fn pow(a: &P, k: u32) -> P {
    (0..k).fold(c(1), |acc, _| mul(&acc, a))
}
fn dw(p: &P) -> P {
    algebra::compact(&algebra::derivative(p, 1))
}
fn is_zero(p: &P) -> bool {
    p.c.iter().all(|r| r.cmp0() == std::cmp::Ordering::Equal)
}

#[test]
fn nicklason_family_all_a_by_composition() {
    let a = var(0);
    let w = var(1);
    let yy = var(2); // Y = y + A x²
    let x = sub(&pow(&w, 3), &c(1));
    let y = sub(&yy, &mul(&a, &pow(&x, 2)));

    // 0. Cherkas form. 3 Ẏ = 3 P0 + 3 P1 Y − 2 Y², 3 P1 = −x(x + 3),
    //    3 P0 = −x (4A² x³ + 36A² x² − A x³ − 9A x² − 3x − 3).
    let xdot = sub(&sub(&sub(&mul(&c(-1), &y), &mul(&a, &pow(&x, 2))), &mul(&x, &y)), &mul(&a, &pow(&x, 3)));
    assert!(is_zero(&add(&xdot, &mul(&add(&c(1), &x), &yy))), "ẋ = −(1 + x) Y");
    let two_a_m1 = sub(&mul(&c(2), &a), &c(1));
    let ydot = add(
        &add(&add(&x, &pow(&x, 2)), &mul(&two_a_m1, &mul(&x, &y))),
        &add(
            &add(&mul(&q(-2, 3), &pow(&y, 2)), &mul(&mul(&mul(&c(2), &a), &sub(&c(1), &mul(&c(5), &a))), &pow(&x, 3))),
            &mul(&mul(&q(1, 3), &two_a_m1), &mul(&pow(&x, 2), &y)),
        ),
    );
    let ydot_cap = add(&ydot, &mul(&mul(&c(2), &mul(&a, &x)), &xdot));
    let p1_3 = mul(&c(-1), &mul(&x, &add(&x, &c(3))));
    let a2 = pow(&a, 2);
    let inner = add(
        &add(&mul(&mul(&c(4), &a2), &pow(&x, 3)), &mul(&mul(&c(36), &a2), &pow(&x, 2))),
        &sub(
            &sub(&mul(&mul(&c(-1), &a), &pow(&x, 3)), &mul(&mul(&c(9), &a), &pow(&x, 2))),
            &add(&mul(&c(3), &x), &c(3)),
        ),
    );
    let p0_3 = mul(&c(-1), &mul(&x, &inner));
    let rhs = sub(&add(&p0_3, &mul(&p1_3, &yy)), &mul(&c(2), &pow(&yy, 2)));
    assert!(is_zero(&sub(&mul(&c(3), &ydot_cap), &rhs)), "Cherkas form, for all A");

    // h = nh / dh
    let nh = mul(&c(3), &mul(&pow(&sub(&w, &c(1)), 2), &add(&w, &c(2))));
    let dh = mul(&c(2), &w);
    let hp = sub(&mul(&dw(&nh), &dh), &mul(&nh, &dw(&dh))); // h' · dh²
    let k4 = mul(&a, &sub(&mul(&c(4), &a), &c(1))); // A(4A − 1)
    let cs = [c(1), mul(&c(-3), &k4), mul(&q(-4, 9), &k4), mul(&q(-2, 81), &k4)];

    // 1. G' = g x' with g dx = 3 P0 / w⁵ dw (ψ = w⁻², P3 = −w³):
    //    Σ i c_i nh^{i−1} dh^{4−i} · hp = (3 P0) · dh⁵ / w⁵ = 32 · (3 P0)
    let mut lhs = c(0);
    for (i, ci) in cs.iter().enumerate() {
        let i1 = i as u32 + 1;
        let term = mul(&mul(&c(i1 as i64), ci), &mul(&pow(&nh, i1 - 1), &pow(&dh, 4 - i1)));
        lhs = add(&lhs, &term);
    }
    lhs = mul(&lhs, &hp);
    assert!(is_zero(&sub(&lhs, &mul(&c(32), &p0_3))), "G' = g x', all A");
    // 2. F' = f x' with f dx = 3 P1 / w³ dw, F = −h − h²/9: (−dh − (2/9) nh) · hp = (3 P1) · dh³ / w³ = 8 · (3 P1)
    let lhs_f = mul(&sub(&mul(&c(-1), &dh), &mul(&q(2, 9), &nh)), &hp);
    assert!(is_zero(&sub(&lhs_f, &mul(&c(8), &p1_3))), "F' = f x'");
    // G(1) = F(1) = 0: both are polynomials in h without constant term, and h(1) = 0
    let h_at_1 = algebra::fixed(
        &algebra::fixed(&algebra::fixed(&nh, 2, &Rational::from(0)), 1, &Rational::from(1)),
        0,
        &Rational::from(0),
    );
    assert!(is_zero(&h_at_1));

    // 3. the involution component of h: K | h(w) − h(v), with v in the slot of Y (Y does not enter h)
    let v = var(2);
    let nh_v = mul(&c(3), &mul(&pow(&sub(&v, &c(1)), 2), &add(&v, &c(2))));
    let dh_v = mul(&c(2), &v);
    let num = sub(&mul(&nh, &dh_v), &mul(&nh_v, &dh));
    let k = sub(&add(&mul(&pow(&v, 2), &w), &mul(&v, &pow(&w, 2))), &c(2));
    let quo = sub(&mul(&c(6), &w), &mul(&c(6), &v));
    assert!(is_zero(&sub(&num, &mul(&k, &quo))), "K | h(w) − h(v)");
}
