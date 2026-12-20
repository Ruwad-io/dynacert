//! Centre certified by the composition mechanism (THEORIE-COMPLETUDE §16.4), on a cubic centre that is not Liouvillian
//! integrable (Giné–Llibre, Mosc. Math. J. 18, 2018) and is absent from Żołądek's list of rationally reversible cubic
//! centres (Nicklason, EJDE 2015; that it has no rational reversibility at all is not proved):
//!   ẋ = −y − xy,   ẏ = x + x² − xy − x²y/3 − 2y²/3.
//! Cherkas form ẋ = P3 y, ẏ = P0 + P1 y + P2 y² with P3 = −(1 + x), P2 = −2/3; ψ = (1 + x)^{−2/3}, y1 = ψ y and a time
//! change give the Liénard system x' = y1, y1' = −g(x) − f(x) y1 with g = x (1+x)^{−4/3}, f = −x (x + 3) / (3 (1+x)^{5/3}).
//! On the curve w³ = 1 + x everything is rational in w. The judge checks, by exact polynomial products only:
//! 0. the reduction itself: with x = w³ − 1 and y = w² y1, 3w³ ẏ − 2y ẋ = 3w¹⁰ (g + f y1) exactly (so ẏ1 = −w⁵ (−g − f y1)
//!    and ẋ = −w⁵ y1: one common time change);
//! 1. G'(w) = g(x(w)) x'(w) and F'(w) = f(x(w)) x'(w), with G = 3(w−1)²(w+2)/(2w), F = −(w−1)²(w+2)(w³+3w+2)/(4w²);
//! 2. the involution component K(v, w) = v²w + vw² − 2 of {G(v) = G(w)} passes through (1, 1) with slope −1;
//! 3. K divides the numerators of G(w) − G(v) and F(w) − F(v) (quotients are proposer data);
//! 4. the closed form F = −G²/9 − G (a consequence of 3, checked separately).
//! With Cherkas' theorem (F(x) = F(z(x)) on the involution z, g(0) = 0 < g'(0)), the origin is a centre.
use dynacert::algebra::{self, P};
use rug::Rational;

const NV: usize = 2; // variable 0 = v, variable 1 = w

fn c(q: i64) -> P {
    algebra::constant(NV, Rational::from(q))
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
fn is_zero(p: &P) -> bool {
    p.c.iter().all(|q| q.cmp0() == std::cmp::Ordering::Equal)
}
fn poly(terms: &[((usize, usize), i64)]) -> P {
    terms.iter().fold(c(0), |acc, ((a, b), k)| {
        add(&acc, &mul(&c(*k), &mul(&pow(&var(0), *a as u32), &pow(&var(1), *b as u32))))
    })
}
/// numerator and denominator of a rational function of w, rewritten in v (swap of the two variables)
fn in_v(p: &P) -> P {
    let mon: Vec<(Vec<usize>, Rational)> =
        p.c.iter()
            .enumerate()
            .filter(|(_, q)| q.cmp0() != std::cmp::Ordering::Equal)
            .map(|(i, q)| {
                let e1 = i % (p.deg[1] + 1);
                let e0 = i / (p.deg[1] + 1);
                (vec![e1, e0], q.clone())
            })
            .collect();
    let deg = vec![p.deg[1], p.deg[0]];
    algebra::compact(&P::from_monomials(deg, &mon))
}

#[test]
fn nicklason_centre_by_composition() {
    let w = var(1);
    let one = c(1);
    let wm1 = sub(&w, &one);
    // G = nG / dG, F = nF / dF (functions of w only)
    let n_g = mul(&c(3), &mul(&pow(&wm1, 2), &add(&w, &c(2))));
    let d_g = mul(&c(2), &w);
    let n_f = mul(&c(-1), &mul(&pow(&wm1, 2), &mul(&add(&w, &c(2)), &add(&pow(&w, 3), &add(&mul(&c(3), &w), &c(2))))));
    let d_f = mul(&c(4), &pow(&w, 2));

    // 0. reduction of the cubic system to the Liénard data, as an exact identity in (y, w) (variable 0 = y here)
    let y = var(0);
    let x = sub(&pow(&w, 3), &one);
    let xdot = mul(&c(-1), &mul(&y, &pow(&w, 3)));
    let ydot = sub(
        &sub(&add(&x, &pow(&x, 2)), &mul(&x, &y)),
        &add(
            &algebra::scale(&mul(&pow(&x, 2), &y), &Rational::from((1, 3))),
            &algebra::scale(&pow(&y, 2), &Rational::from((2, 3))),
        ),
    );
    let lhs0 = sub(&mul(&mul(&c(3), &pow(&w, 3)), &ydot), &mul(&mul(&c(2), &y), &xdot));
    // 3w¹⁰ (g + f y/w²) with g = (w³ − 1)/w⁴, f = −(w³ − 1)(w³ + 2)/(3w⁵)
    let rhs0 = sub(&mul(&mul(&c(3), &pow(&w, 6)), &x), &mul(&mul(&pow(&w, 3), &x), &mul(&add(&pow(&w, 3), &c(2)), &y)));
    assert!(is_zero(&sub(&lhs0, &rhs0)), "Cherkas -> Liénard reduction");
    // also ẋ = −w⁵ y1 = −w³ y: true by definition of xdot (P3 = −w³)

    // 1. derivatives. x = w³ − 1, x' = 3w². g dx = 3(w³ − 1)/w² dw ; f dx = −(w³ − 1)(w³ + 2)/w³ dw.
    let dw = |p: &P| algebra::compact(&algebra::derivative(p, 1));
    // (n' d − n d') · w² = 3 (w³ − 1) · d²
    let lhs_g = mul(&sub(&mul(&dw(&n_g), &d_g), &mul(&n_g, &dw(&d_g))), &pow(&w, 2));
    let rhs_g = mul(&mul(&c(3), &sub(&pow(&w, 3), &one)), &pow(&d_g, 2));
    assert!(is_zero(&sub(&lhs_g, &rhs_g)), "G'(w) = g(x(w)) x'(w)");
    let lhs_f = mul(&sub(&mul(&dw(&n_f), &d_f), &mul(&n_f, &dw(&d_f))), &pow(&w, 3));
    let rhs_f = mul(&mul(&c(-1), &mul(&sub(&pow(&w, 3), &one), &add(&pow(&w, 3), &c(2)))), &pow(&d_f, 2));
    assert!(is_zero(&sub(&lhs_f, &rhs_f)), "F'(w) = f(x(w)) x'(w)");
    // G(1) = F(1) = 0 (base point x = 0 ⟺ w = 1)
    let at1 = |p: &P| algebra::fixed(&algebra::fixed(p, 1, &Rational::from(1)), 0, &Rational::from(0));
    assert!(is_zero(&at1(&n_g)) && is_zero(&at1(&n_f)));

    // 2. involution component through (1, 1), slope −1 (∂_v K = ∂_w K ≠ 0 there)
    let k = poly(&[((2, 1), 1), ((1, 2), 1), ((0, 0), -2)]);
    let at11 = |p: &P| algebra::fixed(&algebra::fixed(p, 1, &Rational::from(1)), 0, &Rational::from(1));
    assert!(is_zero(&at11(&k)));
    let kv = at11(&algebra::compact(&algebra::derivative(&k, 0)));
    let kw = at11(&algebra::compact(&algebra::derivative(&k, 1)));
    assert!(is_zero(&sub(&kv, &kw)) && !is_zero(&kv), "slope −1 at (1, 1)");

    // 3. K divides N_H(v, w) = n_H(w) d_H(v) − n_H(v) d_H(w), H = G, F (quotients from the proposer)
    let num = |n: &P, d: &P| sub(&mul(n, &in_v(d)), &mul(&in_v(n), d));
    let q_g = poly(&[((1, 0), -6), ((0, 1), 6)]);
    let q_f = poly(&[((4, 1), 4), ((3, 2), -4), ((2, 3), 4), ((2, 0), 8), ((1, 4), -4), ((0, 2), -8)]);
    assert!(is_zero(&sub(&num(&n_g, &d_g), &mul(&k, &q_g))), "K | G(w) − G(v)");
    assert!(is_zero(&sub(&num(&n_f, &d_f), &mul(&k, &q_f))), "K | F(w) − F(v)");

    // 4. closed form: 36 w² F = −4w² G² − 36 w² G, i.e. 9 nF + nG² + 18 w nG = 0
    let id = add(&add(&mul(&c(9), &n_f), &pow(&n_g, 2)), &mul(&c(18), &mul(&w, &n_g)));
    assert!(is_zero(&id), "F = −G²/9 − G");
}
