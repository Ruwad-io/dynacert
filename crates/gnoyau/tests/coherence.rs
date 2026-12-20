use gnoyau::bernstein::Prepare;
use gnoyau::*;
use rug::Rational;

fn q(a: i64, b: i64) -> Rational {
    Rational::from((a, b))
}

/// petit générateur pseudo-aléatoire déterministe
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> i64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 33) % 41) as i64 - 20
    }
}

fn poly_alea(g: &mut Lcg, deg: Vec<usize>) -> Poly<Rational> {
    let n = Poly::<Rational>::taille(&deg);
    Poly { deg, c: (0..n).map(|_| q(g.next(), g.next().abs() + 1)).collect() }
}

#[test]
fn intervalles_encadrent_exact() {
    // Les coefficients de Bernstein en intervalles contiennent les coefficients exacts (100 cas, 3 variables).
    let mut g = Lcg(7);
    for _ in 0..100 {
        let p = poly_alea(&mut g, vec![3, 2, 4]);
        let b: Boite = vec![(q(-3, 7), q(5, 4)), (q(1, 3), q(2, 3)), (q(-2, 1), q(-1, 9))];
        let ce = Prepare::<Rational>::new(&p).coefficients(&b);
        let ci = Prepare::<Iv>::new(&p).coefficients(&b);
        for (e, i) in ce.c.iter().zip(&ci.c) {
            assert!(i.contient(e), "{:?} ne contient pas {}", i, e);
        }
    }
}

#[test]
fn sommets_egaux_aux_valeurs() {
    // Les coefficients de sommet sont les valeurs exactes aux sommets.
    let mut g = Lcg(11);
    let p = poly_alea(&mut g, vec![2, 3]);
    let b: Boite = vec![(q(-1, 2), q(3, 2)), (q(1, 5), q(7, 5))];
    let ce = Prepare::<Rational>::new(&p).coefficients(&b);
    for (idx, choix) in gnoyau::bernstein::sommets(&p.deg) {
        let x: Vec<Rational> = b.iter().zip(&choix).map(|((l, h), &c)| if c { h.clone() } else { l.clone() }).collect();
        assert_eq!(ce.c[idx], p.eval(&x));
    }
}

#[test]
fn trois_issues() {
    // (x - 1)^2 + y^2 + c sur [0, 2]^2 : c = 1/100 prouvé ; c = -1/100 faux avec témoin exact ; jamais faux en intervalles.
    let mk = |c: Rational| {
        Poly::depuis_monomes(
            vec![2, 2],
            &[(vec![2, 0], q(1, 1)), (vec![1, 0], q(-2, 1)), (vec![0, 0], (1 + c)), (vec![0, 2], q(1, 1))],
        )
    };
    let b: Boite = vec![(q(0, 1), q(2, 1)), (q(-1, 1), q(1, 1))];
    let (ri, re) = positif_auto(&mk(q(1, 100)), &b, 14, 4);
    assert_eq!(ri.issue, Issue::Prouve, "{:?}", re);
    let p_faux = mk(q(-1, 100));
    let ri = positif(&Prepare::<Iv>::new(&p_faux), &b, 8);
    assert!(!matches!(ri.issue, Issue::Faux { .. }));
    let (_, re) = positif_auto(&p_faux, &b, 8, 4);
    match re.unwrap().issue {
        Issue::Faux { temoin } => assert!(!p_faux.eval(&temoin).pos()),
        autre => panic!("attendu faux, obtenu {:?}", autre),
    }
}

#[test]
fn lorenz_lyapunov_hors_ellipsoide() {
    // Lorenz σ = 10, β = 8/3, r = 28 ; W = r x² + σ y² + σ (z − 2r)² ;
    // −dW/dt / 2 = σ r x² + σ y² + σ β z² − 2 σ β r z. Positif sur la boîte z ∈ [57, 60] (hors de l'ellipsoïde
    // où la dérivée change de signe, qui s'arrête à z = 2r = 56). Exemple de démonstration, pas un résultat.
    let (s, b8, r) = (q(10, 1), q(8, 3), q(28, 1));
    let p = Poly::depuis_monomes(
        vec![2, 2, 2],
        &[
            (vec![2, 0, 0], Rational::from(&s * &r)),
            (vec![0, 2, 0], s.clone()),
            (vec![0, 0, 2], Rational::from(&s * &b8)),
            (vec![0, 0, 1], (-2 * Rational::from(&s * &b8) * &r)),
        ],
    );
    let b: Boite = vec![(q(-30, 1), q(30, 1)), (q(-30, 1), q(30, 1)), (q(57, 1), q(60, 1))];
    let (ri, re) = positif_auto(&p, &b, 10, 2);
    assert_eq!(ri.issue, Issue::Prouve, "{:?}", re);
}

#[test]
fn bernstein_reconstruit_p_aux_points_interieurs() {
    // Contrôle indépendant de tous les coefficients (pas seulement les sommets) :
    // Σ_k b_k ∏_i C(d_i, k_i) t_i^{k_i} (1 − t_i)^{d_i − k_i} = p(x), t = (x − lo)/w, en rationnels exacts.
    let mut g = Lcg(23);
    for cas in 0..100 {
        let deg = vec![1 + cas % 4, 2, 3 - cas % 3];
        let p = poly_alea(&mut g, deg.clone());
        let b: Boite = (0..3)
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
                    let un_moins = 1 - t[i].clone();
                    base *= Rational::from(rug::Integer::binomial_u(deg[i] as u32, k as u32));
                    base *= puiss(&t[i], k) * puiss(&un_moins, deg[i] - k);
                }
                s += base * bk;
            }
            assert_eq!(s, p.eval(&x), "cas {cas}");
        }
    }
}

fn puiss(x: &Rational, k: usize) -> Rational {
    let mut r = Rational::from(1);
    for _ in 0..k {
        r *= x;
    }
    r
}
