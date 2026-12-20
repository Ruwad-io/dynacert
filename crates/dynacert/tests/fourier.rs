use dynacert::fourier::{Cx, Modes};
use dynacert::*;
use rug::Rational;

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> i64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 33) % 41) as i64 - 20
    }
}

/// random real field: ω_{−k} = conj(ω_k), rational coefficients
fn field(m: &Modes<Rational>, g: &mut Lcg) -> Vec<Cx<Rational>> {
    let mut w: Vec<Option<Cx<Rational>>> = vec![None; m.len()];
    for i in 0..m.len() {
        if w[i].is_some() {
            continue;
        }
        let (a, b) = m.k[i];
        let c = Cx { re: Rational::from((g.next(), 7)), im: Rational::from((g.next(), 11)) };
        w[m.index[&(-a, -b)]] = Some(c.conj());
        w[i] = Some(c);
    }
    w.into_iter().map(|x| x.unwrap()).collect()
}

fn sum_(
    m: &Modes<Rational>,
    a: &[Cx<Rational>],
    b: &[Cx<Rational>],
    weights: impl Fn(usize) -> Rational,
) -> Cx<Rational> {
    let mut s = Cx::zero();
    for i in 0..m.len() {
        s = s.add(&a[i].conj().mul(&b[i]).scale(&weights(i)));
    }
    s
}

#[test]
fn galerkin_conserves_energy_and_enstrophy() {
    // Specific to 2D: the Galerkin projection on K exactly conserves the enstrophy Σ|ω_k|² and the energy Σ|ω_k|²/|k|².
    let mut g = Lcg(5);
    for km2 in [2, 5, 10, 17] {
        let m = Modes::<Rational>::new(km2);
        for _ in 0..5 {
            let w = field(&m, &mut g);
            assert!(m.hermitian(&w));
            let b = m.product_(&w);
            assert!(m.hermitian(&b), "B(ω, ω) of a real field is real");
            assert_eq!(sum_(&m, &w, &b, |_| Rational::from(1)), Cx::zero(), "enstrophy, K = {km2}");
            assert_eq!(sum_(&m, &w, &b, |i| Rational::from((1, m.norm2(i)))), Cx::zero(), "energy, K = {km2}");
        }
    }
}

#[test]
fn intervals_enclose_the_exact_product() {
    let mut g = Lcg(9);
    let mq = Modes::<Rational>::new(13);
    let mi = Modes::<Iv>::new(13);
    let w = field(&mq, &mut g);
    let wi: Vec<Cx<Iv>> = w.iter().map(|c| Cx { re: Iv::from_q(&c.re), im: Iv::from_q(&c.im) }).collect();
    let (bq, bi) = (mq.product_(&w), mi.product_(&wi));
    for (e, i) in bq.iter().zip(&bi) {
        assert!(i.re.contains_point(&e.re) && i.im.contains_point(&e.im));
    }
}

#[test]
fn hand_triad() {
    // ω non-zero only at ±(1, 0) and ±(0, 1): B at k = (1, 1) equals (c((1,0),(0,1)) + c((0,1),(1,0))) ω_(1,0) ω_(0,1)
    // = (1 − 1) ω ω = 0; at k = (1, −1): ((1,0)×(0,−1) = −1) + ((0,−1)×(1,0) = 1) = 0. Triads of equal norm cancel.
    let m = Modes::<Rational>::new(2);
    let mut w = vec![Cx::<Rational>::zero(); m.len()];
    for (k, v) in [((1, 0), 3), ((-1, 0), 3), ((0, 1), 5), ((0, -1), 5)] {
        w[m.index[&k]] = Cx { re: Rational::from(v), im: Rational::new() };
    }
    assert!(m.product_(&w).iter().all(|c| *c == Cx::zero()));
    // (1, 0) and (1, 1): at k = (2, 1) outside K (|k|² = 5 > 2); at k = (0, 1): p = (1, 1), q = (−1, 0): (1·0 − 1·(−1))/2 = 1/2,
    // and p = (−1, 0), q = (1, 1): (−1·1 − 0)/1 = −1; sum −1/2 · ω_(1,1) ω_(−1,0).
    let mut w = vec![Cx::<Rational>::zero(); m.len()];
    for (k, v) in [((1, 0), 2), ((-1, 0), 2), ((1, 1), 3), ((-1, -1), 3)] {
        w[m.index[&k]] = Cx { re: Rational::from(v), im: Rational::new() };
    }
    assert_eq!(m.product_(&w)[m.index[&(0, 1)]].re, Rational::from(-3));
}
