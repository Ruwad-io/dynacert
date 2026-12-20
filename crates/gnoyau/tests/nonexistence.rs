//! Tests du volet non-existence (pistes/non-existence, THEORIE-N.md).
mod commun;
use gnoyau::algebre::{constante, difference, produit, variable, P};
use gnoyau::nonexistence::*;
use gnoyau::poly::{Boite, Poly};
use rug::Rational;

fn q(a: i64, b: i64) -> Rational {
    Rational::from((a, b))
}

fn logistique(r: &Rational) -> P {
    Poly { deg: vec![2], c: vec![Rational::new(), r.clone(), Rational::from(-r)] }
}

/// N2 : logistique r = 19/5 = 3,8 : aucune orbite de période 3 dans [0, 1] (Sharkovskii : la période 3 naît à 1+√8).
#[test]
fn logistique_sans_periode_3() {
    let r = q(19, 5);
    let f = logistique(&r);
    let qf = q(14, 19);
    let u0 = (q(0, 1), q(7, 10));
    let uq = (q(11, 20), q(1, 1));
    assert_eq!(voisinage_monotone(&f, &Rational::new(), &u0, 20).unwrap(), "expansif");
    assert_eq!(voisinage_monotone(&f, &qf, &uq, 20).unwrap(), "expansif");
    let mut fait = false;
    for n in [500usize, 1000, 2000, 4000, 8000, 16000, 32000] {
        let rp = periode_1d(&f, &q(0, 1), &q(1, 1), n, 3, &[u0.clone(), uq.clone()]);
        println!(
            "r = 19/5, n = {n} : arêtes {}, marches {}, retirées {}, reste {}",
            rp.aretes,
            rp.marches,
            rp.retirees,
            rp.marches - rp.retirees
        );
        if rp.marches == rp.retirees {
            fait = true;
            break;
        }
    }
    assert!(fait, "certificat de non-existence non trouvé");
}

/// Témoin : r = 96/25 = 3,84 > 1+√8 : une orbite de période 3 existe, des marches restent toujours.
#[test]
fn logistique_periode_3_temoin() {
    let r = q(96, 25);
    let f = logistique(&r);
    let qf = Rational::from(1) - Rational::from(1) / r.clone();
    let u0 = (q(0, 1), q(7, 10));
    let uq = (q(11, 20), q(1, 1));
    voisinage_monotone(&f, &Rational::new(), &u0, 20).unwrap();
    voisinage_monotone(&f, &qf, &uq, 20).unwrap();
    for n in [1000usize, 8000] {
        let rp = periode_1d(&f, &q(0, 1), &q(1, 1), n, 3, &[u0.clone(), uq.clone()]);
        println!("r = 96/25, n = {n} : reste {}", rp.marches - rp.retirees);
        assert!(rp.marches > rp.retirees);
    }
}

fn lorenz(r: &Rational) -> Vec<P> {
    let (x, y, z) = (variable(3, 0), variable(3, 1), variable(3, 2));
    let c = |v: Rational| constante(3, v);
    let s = q(10, 1);
    let b = q(8, 3);
    vec![
        produit(&c(s), &difference(&y, &x)),
        difference(&produit(&x, &difference(&c(r.clone()), &z)), &y),
        difference(&produit(&x, &y), &produit(&c(b), &z)),
    ]
}

fn boite(v: &[(i64, i64)]) -> Boite {
    v.iter().map(|&(a, b)| (q(a, 1), q(b, 1))).collect()
}

/// N3 : Lorenz r = 1/2, P = I : Q ≺ 0 sur [−1, 1]³ ; r = 7 : échoue près de l'origine (λ1+λ2 = 4/3 > 0 en 0).
#[test]
fn n3_lorenz() {
    let id: Vec<Vec<Rational>> = (0..3).map(|i| (0..3).map(|j| Rational::from((i == j) as i64)).collect()).collect();
    let ok = n3_compose_constant(&lorenz(&q(1, 2)), &id, &boite(&[(-1, 1), (-1, 1), (-1, 1)]), 12);
    println!("r = 1/2 : mineurs {:?}", ok);
    assert_eq!(ok, vec![true, true, true]);
    let ko = n3_compose_constant(&lorenz(&q(7, 1)), &id, &boite(&[(-1, 1), (-1, 1), (-1, 1)]), 8);
    println!("r = 7 : mineurs {:?}", ko);
    assert!(ko.contains(&false));
}

fn lire_g(chemin: &str) -> P {
    let txt = std::fs::read_to_string(chemin).expect("fichier g");
    let v: serde_json::Value = serde_json::from_str(&txt).unwrap();
    let mons: Vec<(Vec<usize>, Rational)> = v["mons"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| {
            let e: Vec<usize> = m[0].as_array().unwrap().iter().map(|k| k.as_u64().unwrap() as usize).collect();
            let c: Rational = m[1].as_str().unwrap().parse().unwrap();
            (e, c)
        })
        .collect();
    let deg = (0..3).map(|i| mons.iter().map(|(e, _)| e[i]).max().unwrap()).collect();
    Poly::depuis_monomes(deg, &mons)
}

/// N4 : Lorenz (σ = 10, b = 8/3), ρ et C± = (±SC, ±SC, ρ − 1) lus dans le fichier de g : L_V g > 0 hors des équilibres
/// sur la boule absorbante x² + y² + (z − c)² ≤ 16c²/15, c = ρ + σ (THEORIE-N §5.1).
/// Lourd : `G_R=chemin.json cargo test --release --test nonexistence n4 -- --ignored --nocapture`.
#[test]
#[ignore]
fn n4_lorenz() {
    let chemin = match std::env::var("G_R") {
        Ok(c) => c,
        Err(_) => match commun::pistes("non-existence/proto/g_7_exact.json") {
            Some(p) => p.to_string_lossy().into_owned(),
            None => return,
        },
    };
    let txt = std::fs::read_to_string(&chemin).expect("fichier g");
    let v: serde_json::Value = serde_json::from_str(&txt).unwrap();
    let rho: Rational = v["rho"].as_str().unwrap().parse().unwrap();
    let sc: Rational = v["sc"].as_str().unwrap().parse().unwrap();
    assert_eq!(Rational::from(&sc * &sc), (q(8, 3) * Rational::from(&rho - 1)), "C± hors du champ");
    let g = lire_g(&chemin);
    let f = derivee_lie(&lorenz(&rho), &g);
    let delta = std::env::var("G_DELTA").ok().and_then(|s| s.parse::<i64>().ok()).unwrap_or(1024);
    let zrho = Rational::from(&rho - 1);
    let eqs = vec![
        vec![Rational::new(), Rational::new(), Rational::new()],
        vec![sc.clone(), sc.clone(), zrho.clone()],
        vec![Rational::from(-&sc), Rational::from(-&sc), zrho.clone()],
    ];
    let mut exclus = vec![];
    for pt in &eqs {
        let by: Boite = (0..3).map(|_| (q(-1, delta), q(1, delta))).collect();
        let loc = n4_local(&f, pt, &by, 16).expect("factorisation");
        println!(
            "équilibre {:?} : mineurs de M > 0 sur ±1/{delta} : {:?}",
            pt.iter().map(|x| x.to_f64()).collect::<Vec<_>>(),
            loc
        );
        assert_eq!(loc, vec![true, true, true]);
        exclus.push(pt.iter().map(|c| ((c - q(1, delta)), (c + q(1, delta)))).collect::<Boite>());
    }
    let c = Rational::from(&rho + 10);
    let r2 = Rational::from(&c * &c) * q(16, 15);
    let rr = &c * q(1033, 1000); // rr² ≥ 16c²/15
    assert!(Rational::from(&rr * &rr) >= r2);
    let z: Boite = vec![
        (Rational::from(-&rr), rr.clone()),
        (Rational::from(-&rr), rr.clone()),
        (Rational::from(&c - &rr), Rational::from(&c + &rr)),
    ];
    let centre = vec![Rational::new(), Rational::new(), c.clone()];
    let prof = std::env::var("G_PROF").ok().and_then(|s| s.parse().ok()).unwrap_or(60);
    let (ok, n, restes) = positif_hors(&f, &z, &exclus, Some((&centre, &r2)), prof);
    println!("ρ = {rho} : L_V g > 0 sur la boule hors des équilibres : {ok} ({n} cellules, {} restes)", restes.len());
    for c in restes.iter().take(5) {
        println!("  reste {:?}", c.iter().map(|(a, b)| (a.to_f64(), b.to_f64())).collect::<Vec<_>>());
    }
    assert!(ok);
}
