use gnoyau::tranche::*;
use gnoyau::Issue;
use rug::Rational;

fn q(a: i64, b: i64) -> Rational {
    Rational::from((a, b))
}
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> i64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 33) % 21) as i64 - 10
    }
}

fn ev(p: &[Rational], t: &Rational) -> Rational {
    p.iter().rev().fold(Rational::new(), |a, c| a * t + c)
}
fn dev(p: &[Rational], t: &Rational) -> Rational {
    p.iter().enumerate().skip(1).rev().fold(Rational::new(), |a, (k, c)| a * t + Rational::from(c * k as u32))
}

/// déterminant par élimination de Gauss en rationnels (chemin indépendant de l'algèbre polynomiale)
fn det_gauss(mut a: Vec<Vec<Rational>>) -> Rational {
    let n = a.len();
    let mut d = Rational::from(1);
    for c in 0..n {
        let Some(p) = (c..n).find(|&r| a[r][c].cmp0() != std::cmp::Ordering::Equal) else { return Rational::new() };
        if p != c {
            a.swap(p, c);
            d = -d;
        }
        let piv = a[c][c].clone();
        d *= &piv;
        for r in c + 1..n {
            let f = Rational::from(&a[r][c] / &piv);
            for k in c..n {
                let t = Rational::from(&f * &a[c][k]);
                a[r][k] -= t;
            }
        }
    }
    d
}

#[test]
fn polynomes_de_tranche_contre_calcul_direct() {
    // γ, E, a aléatoires de degré 2, champ quadratique aléatoire, n = 3 et 4 : det DΦ et Δ_j comparés en des points
    // rationnels à un calcul direct (DΦ évalué par formule, déterminant de Gauss).
    let mut g = Lcg(3);
    for n in [3usize, 4] {
        let m = n - 1;
        let pt = |g: &mut Lcg| -> Vec<Rational> { (0..3).map(|_| q(g.next(), 4)).collect() };
        let champ: Vec<Vec<(Vec<usize>, Rational)>> = (0..n)
            .map(|_| {
                let mut t = vec![];
                for i in 0..n {
                    let mut e = vec![0; n];
                    e[i] = 1;
                    t.push((e, q(g.next(), 3)));
                }
                let mut e = vec![0; n];
                e[0] = 1;
                e[n - 1] = 1;
                t.push((e, q(g.next(), 5)));
                t.push((vec![0; n], q(g.next(), 2)));
                t
            })
            .collect();
        let tr = Tranche {
            n,
            champ: champ.clone(),
            gamma: (0..n).map(|_| pt(&mut g)).collect(),
            e: (0..n).map(|_| (0..m).map(|_| pt(&mut g)).collect()).collect(),
            a: (0..m).map(|_| pt(&mut g)).collect(),
            c_min: None,
        };
        let pol = tr.polynomes();
        for _ in 0..5 {
            let x: Vec<Rational> = (0..n).map(|_| q(g.next(), 7)).collect(); // (t, z)
            let t = &x[0];
            let phi: Vec<Rational> = (0..n)
                .map(|i| {
                    let mut s = ev(&tr.gamma[i], t);
                    for j in 0..m {
                        s += ev(&tr.e[i][j], t) * ev(&tr.a[j], t) * &x[1 + j];
                    }
                    s
                })
                .collect();
            let dt: Vec<Rational> = (0..n)
                .map(|i| {
                    let mut s = dev(&tr.gamma[i], t);
                    for j in 0..m {
                        s +=
                            (dev(&tr.e[i][j], t) * ev(&tr.a[j], t) + ev(&tr.e[i][j], t) * dev(&tr.a[j], t)) * &x[1 + j];
                    }
                    s
                })
                .collect();
            let v: Vec<Rational> = champ
                .iter()
                .map(|comp| {
                    comp.iter().fold(Rational::new(), |s, (e, c)| {
                        let mut tt = c.clone();
                        for (k, &ek) in e.iter().enumerate() {
                            for _ in 0..ek {
                                tt *= &phi[k];
                            }
                        }
                        s + tt
                    })
                })
                .collect();
            let mut cols: Vec<Vec<Rational>> = vec![dt];
            for j in 0..m {
                cols.push((0..n).map(|i| ev(&tr.e[i][j], t) * ev(&tr.a[j], t)).collect());
            }
            let mat = |cs: &Vec<Vec<Rational>>| {
                det_gauss((0..n).map(|i| cs.iter().map(|c| c[i].clone()).collect()).collect())
            };
            assert_eq!(eval(&pol.det_dphi, &x), mat(&cols), "det DΦ, n = {n}");
            for j in 0..=m {
                let mut cs = cols.clone();
                cs[j] = v.clone();
                assert_eq!(eval(&pol.delta[j], &x), mat(&cs), "Δ_{j}, n = {n}");
            }
        }
    }
}

fn selle(signe_stable: i64) -> Tranche {
    // V = (1, x_2, s·x_3), tranche droite : Φ = (t, z_1, z_2). s = −1 : selle correcte ; s = +1 : (S) faux.
    let un = |i: usize, n: usize| {
        let mut e = vec![0; n];
        e[i] = 1;
        e
    };
    Tranche {
        n: 3,
        champ: vec![vec![(vec![0, 0, 0], q(1, 1))], vec![(un(1, 3), q(1, 1))], vec![(un(2, 3), q(signe_stable, 1))]],
        gamma: vec![vec![q(0, 1), q(1, 1)], vec![q(0, 1)], vec![q(0, 1)]],
        e: vec![
            vec![vec![q(0, 1)], vec![q(0, 1)]],
            vec![vec![q(1, 1)], vec![q(0, 1)]],
            vec![vec![q(0, 1)], vec![q(1, 1)]],
        ],
        a: vec![vec![q(1, 1)], vec![q(1, 1)]],
        c_min: Some(q(1, 2)),
    }
}

#[test]
fn selle_lineaire_trois_issues() {
    let r = verifier(&selle(-1), 6, 3);
    assert!(tout_prouve(&r), "{:?}", r);
    assert_eq!(r.len(), 2 + 4 + 1);
    let r = verifier(&selle(1), 6, 3);
    for x in &r {
        if x.nom.starts_with('S') {
            assert!(matches!(x.issue, Issue::Faux { .. }), "{:?}", x);
        } else {
            assert_eq!(x.issue, Issue::Prouve, "{:?}", x);
        }
    }
}
