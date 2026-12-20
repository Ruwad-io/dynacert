use dynacert::bernstein::Prepare;
use dynacert::*;
use rug::Rational;

fn q(a: i64, b: i64) -> Rational {
    Rational::from((a, b))
}

/// small deterministic pseudo-random generator
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> i64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 33) % 41) as i64 - 20
    }
}

fn random_poly(g: &mut Lcg, deg: Vec<usize>) -> Poly<Rational> {
    let n = Poly::<Rational>::size(&deg);
    Poly { deg, c: (0..n).map(|_| q(g.next(), g.next().abs() + 1)).collect() }
}

#[test]
fn intervals_enclose_exact() {
    // Interval Bernstein coefficients contain the exact coefficients (100 cases, 3 variables).
    let mut g = Lcg(7);
    for _ in 0..100 {
        let p = random_poly(&mut g, vec![3, 2, 4]);
        let b: BoxDomain = vec![(q(-3, 7), q(5, 4)), (q(1, 3), q(2, 3)), (q(-2, 1), q(-1, 9))];
        let ce = Prepare::<Rational>::new(&p).coefficients(&b);
        let ci = Prepare::<Iv>::new(&p).coefficients(&b);
        for (e, i) in ce.c.iter().zip(&ci.c) {
            assert!(i.contains_point(e), "{:?} does not contain {}", i, e);
        }
    }
}

#[test]
fn vertices_equal_the_values() {
    // Vertex coefficients are the exact values at the vertices.
    let mut g = Lcg(11);
    let p = random_poly(&mut g, vec![2, 3]);
    let b: BoxDomain = vec![(q(-1, 2), q(3, 2)), (q(1, 5), q(7, 5))];
    let ce = Prepare::<Rational>::new(&p).coefficients(&b);
    for (idx, choice) in dynacert::bernstein::vertices(&p.deg) {
        let x: Vec<Rational> =
            b.iter().zip(&choice).map(|((l, h), &c)| if c { h.clone() } else { l.clone() }).collect();
        assert_eq!(ce.c[idx], p.eval(&x));
    }
}

#[test]
fn three_outcomes() {
    // (x - 1)^2 + y^2 + c on [0, 2]^2: c = 1/100 proved; c = -1/100 false with an exact witness; never false with intervals.
    let mk = |c: Rational| {
        Poly::from_monomials(
            vec![2, 2],
            &[(vec![2, 0], q(1, 1)), (vec![1, 0], q(-2, 1)), (vec![0, 0], (1 + c)), (vec![0, 2], q(1, 1))],
        )
    };
    let b: BoxDomain = vec![(q(0, 1), q(2, 1)), (q(-1, 1), q(1, 1))];
    let (ri, re) = positive_auto(&mk(q(1, 100)), &b, 14, 4);
    assert_eq!(ri.outcome, Issue::Proved, "{:?}", re);
    let p_false = mk(q(-1, 100));
    let ri = positive(&Prepare::<Iv>::new(&p_false), &b, 8);
    assert!(!matches!(ri.outcome, Issue::False { .. }));
    let (_, re) = positive_auto(&p_false, &b, 8, 4);
    match re.unwrap().outcome {
        Issue::False { witness } => assert!(!p_false.eval(&witness).pos()),
        other => panic!("expected false, got {:?}", other),
    }
}

#[test]
fn lorenz_lyapunov_outside_ellipsoid() {
    // Lorenz σ = 10, β = 8/3, r = 28; W = r x² + σ y² + σ (z − 2r)²;
    // −dW/dt / 2 = σ r x² + σ y² + σ β z² − 2 σ β r z. Positive on the box z ∈ [57, 60] (outside the ellipsoid
    // where the derivative changes sign, which stops at z = 2r = 56). Demonstration example, not a result.
    let (s, b8, r) = (q(10, 1), q(8, 3), q(28, 1));
    let p = Poly::from_monomials(
        vec![2, 2, 2],
        &[
            (vec![2, 0, 0], Rational::from(&s * &r)),
            (vec![0, 2, 0], s.clone()),
            (vec![0, 0, 2], Rational::from(&s * &b8)),
            (vec![0, 0, 1], (-2 * Rational::from(&s * &b8) * &r)),
        ],
    );
    let b: BoxDomain = vec![(q(-30, 1), q(30, 1)), (q(-30, 1), q(30, 1)), (q(57, 1), q(60, 1))];
    let (ri, re) = positive_auto(&p, &b, 10, 2);
    assert_eq!(ri.outcome, Issue::Proved, "{:?}", re);
}

#[test]
fn bernstein_rebuilds_p_at_interior_points() {
    // Independent check of all the coefficients (not only the vertices):
    // Σ_k b_k ∏_i C(d_i, k_i) t_i^{k_i} (1 − t_i)^{d_i − k_i} = p(x), t = (x − lo)/w, in exact rationals.
    let mut g = Lcg(23);
    for case in 0..100 {
        let deg = vec![1 + case % 4, 2, 3 - case % 3];
        let p = random_poly(&mut g, deg.clone());
        let b: BoxDomain = (0..3)
            .map(|_| {
                let a = q(g.next(), 7);
                let w = q(g.next().abs() + 1, 5);
                (a.clone(), a + w)
            })
            .collect();
        let ce = Prepare::<Rational>::new(&p).coefficients(&b);
        for _ in 0..3 {
            let t: Vec<Rational> = (0..3).map(|_| q(g.next().abs() % 19 + 1, 21)).collect(); // t ∈ ]0, 1[
            let x: Vec<Rational> = (0..3).map(|i| &b[i].0 + (&t[i] * Rational::from(&b[i].1 - &b[i].0))).collect();
            let mut s = Rational::new();
            for (idx, bk) in ce.c.iter().enumerate() {
                let (mut r, mut base) = (idx, Rational::from(1));
                for i in (0..3).rev() {
                    let k = r % (deg[i] + 1);
                    r /= deg[i] + 1;
                    let one_minus = 1 - t[i].clone();
                    base *= Rational::from(rug::Integer::binomial_u(deg[i] as u32, k as u32));
                    base *= pow_(&t[i], k) * pow_(&one_minus, deg[i] - k);
                }
                s += base * bk;
            }
            assert_eq!(s, p.eval(&x), "case {case}");
        }
    }
}

fn pow_(x: &Rational, k: usize) -> Rational {
    let mut r = Rational::from(1);
    for _ in 0..k {
        r *= x;
    }
    r
}
