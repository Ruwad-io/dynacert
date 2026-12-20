use gnoyau::fourier::{Cx, Modes};
use gnoyau::*;
use rug::Rational;

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> i64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 33) % 41) as i64 - 20
    }
}

/// champ réel aléatoire : ω_{−k} = conj(ω_k), coefficients rationnels
fn champ(m: &Modes<Rational>, g: &mut Lcg) -> Vec<Cx<Rational>> {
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

fn somme(
    m: &Modes<Rational>,
    a: &[Cx<Rational>],
    b: &[Cx<Rational>],
    poids: impl Fn(usize) -> Rational,
) -> Cx<Rational> {
    let mut s = Cx::zero();
    for i in 0..m.len() {
        s = s.add(&a[i].conj().mul(&b[i]).scale(&poids(i)));
    }
    s
}

#[test]
fn galerkin_conserve_energie_et_enstrophie() {
    // Propre à la 2D : la projection de Galerkin sur K conserve exactement l'enstrophie Σ|ω_k|² et l'énergie Σ|ω_k|²/|k|².
    let mut g = Lcg(5);
    for km2 in [2, 5, 10, 17] {
        let m = Modes::<Rational>::new(km2);
        for _ in 0..5 {
            let w = champ(&m, &mut g);
            assert!(m.hermitien(&w));
            let b = m.produit(&w);
            assert!(m.hermitien(&b), "B(ω, ω) d'un champ réel est réel");
            assert_eq!(somme(&m, &w, &b, |_| Rational::from(1)), Cx::zero(), "enstrophie, K = {km2}");
            assert_eq!(somme(&m, &w, &b, |i| Rational::from((1, m.norme2(i)))), Cx::zero(), "énergie, K = {km2}");
        }
    }
}

#[test]
fn intervalles_encadrent_le_produit_exact() {
    let mut g = Lcg(9);
    let mq = Modes::<Rational>::new(13);
    let mi = Modes::<Iv>::new(13);
    let w = champ(&mq, &mut g);
    let wi: Vec<Cx<Iv>> = w.iter().map(|c| Cx { re: Iv::from_q(&c.re), im: Iv::from_q(&c.im) }).collect();
    let (bq, bi) = (mq.produit(&w), mi.produit(&wi));
    for (e, i) in bq.iter().zip(&bi) {
        assert!(i.re.contient(&e.re) && i.im.contient(&e.im));
    }
}

#[test]
fn triade_a_la_main() {
    // ω non nul seulement en ±(1, 0) et ±(0, 1) : B en k = (1, 1) vaut (c((1,0),(0,1)) + c((0,1),(1,0))) ω_(1,0) ω_(0,1)
    // = (1 − 1) ω ω = 0 ; en k = (1, −1) : ((1,0)×(0,−1) = −1) + ((0,−1)×(1,0) = 1) = 0. Les triades d'égale norme s'annulent.
    let m = Modes::<Rational>::new(2);
    let mut w = vec![Cx::<Rational>::zero(); m.len()];
    for (k, v) in [((1, 0), 3), ((-1, 0), 3), ((0, 1), 5), ((0, -1), 5)] {
        w[m.index[&k]] = Cx { re: Rational::from(v), im: Rational::new() };
    }
    assert!(m.produit(&w).iter().all(|c| *c == Cx::zero()));
    // (1, 0) et (1, 1) : en k = (2, 1) hors de K (|k|² = 5 > 2) ; en k = (0, 1) : p = (1, 1), q = (−1, 0) : (1·0 − 1·(−1))/2 = 1/2,
    // et p = (−1, 0), q = (1, 1) : (−1·1 − 0)/1 = −1 ; somme −1/2 · ω_(1,1) ω_(−1,0).
    let mut w = vec![Cx::<Rational>::zero(); m.len()];
    for (k, v) in [((1, 0), 2), ((-1, 0), 2), ((1, 1), 3), ((-1, -1), 3)] {
        w[m.index[&k]] = Cx { re: Rational::from(v), im: Rational::new() };
    }
    assert_eq!(m.produit(&w)[m.index[&(0, 1)]].re, Rational::from(-3));
}
