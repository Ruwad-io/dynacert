//! Tests of the non-existence part (THEORIE-N).
mod common;
use dynacert::algebra::{constant, difference, product_, variable, P};
use dynacert::nonexistence::*;
use dynacert::poly::{BoxDomain, Poly};
use rug::Rational;

fn q(a: i64, b: i64) -> Rational {
    Rational::from((a, b))
}

fn logistic(r: &Rational) -> P {
    Poly { deg: vec![2], c: vec![Rational::new(), r.clone(), Rational::from(-r)] }
}

/// N2: logistic r = 19/5 = 3.8: no orbit of period 3 in [0, 1] (Sharkovskii: period 3 appears at 1+√8).
#[test]
fn logistic_without_period_3() {
    let r = q(19, 5);
    let f = logistic(&r);
    let qf = q(14, 19);
    let u0 = (q(0, 1), q(7, 10));
    let uq = (q(11, 20), q(1, 1));
    assert_eq!(monotone_neighbourhood(&f, &Rational::new(), &u0, 20).unwrap(), "expanding");
    assert_eq!(monotone_neighbourhood(&f, &qf, &uq, 20).unwrap(), "expanding");
    let mut done = false;
    for n in [500usize, 1000, 2000, 4000, 8000, 16000, 32000] {
        let rp = period_1d(&f, &q(0, 1), &q(1, 1), n, 3, &[u0.clone(), uq.clone()]);
        println!(
            "r = 19/5, n = {n}: edges {}, walks {}, removed {}, remaining {}",
            rp.edges,
            rp.walks,
            rp.removed,
            rp.walks - rp.removed
        );
        if rp.walks == rp.removed {
            done = true;
            break;
        }
    }
    assert!(done, "non-existence certificate not found");
}

/// Witness: r = 96/25 = 3.84 > 1+√8: an orbit of period 3 exists, some walks always remain.
#[test]
fn logistic_period_3_witness() {
    let r = q(96, 25);
    let f = logistic(&r);
    let qf = Rational::from(1) - Rational::from(1) / r.clone();
    let u0 = (q(0, 1), q(7, 10));
    let uq = (q(11, 20), q(1, 1));
    monotone_neighbourhood(&f, &Rational::new(), &u0, 20).unwrap();
    monotone_neighbourhood(&f, &qf, &uq, 20).unwrap();
    for n in [1000usize, 8000] {
        let rp = period_1d(&f, &q(0, 1), &q(1, 1), n, 3, &[u0.clone(), uq.clone()]);
        println!("r = 96/25, n = {n}: remaining {}", rp.walks - rp.removed);
        assert!(rp.walks > rp.removed);
    }
}

fn lorenz(r: &Rational) -> Vec<P> {
    let (x, y, z) = (variable(3, 0), variable(3, 1), variable(3, 2));
    let c = |v: Rational| constant(3, v);
    let s = q(10, 1);
    let b = q(8, 3);
    vec![
        product_(&c(s), &difference(&y, &x)),
        difference(&product_(&x, &difference(&c(r.clone()), &z)), &y),
        difference(&product_(&x, &y), &product_(&c(b), &z)),
    ]
}

fn box_(v: &[(i64, i64)]) -> BoxDomain {
    v.iter().map(|&(a, b)| (q(a, 1), q(b, 1))).collect()
}

/// N3: Lorenz r = 1/2, P = I: Q ≺ 0 on [−1, 1]³; r = 7: fails near the origin (λ1+λ2 = 4/3 > 0 at 0).
#[test]
fn n3_lorenz() {
    let id: Vec<Vec<Rational>> = (0..3).map(|i| (0..3).map(|j| Rational::from((i == j) as i64)).collect()).collect();
    let ok = n3_compose_constant(&lorenz(&q(1, 2)), &id, &box_(&[(-1, 1), (-1, 1), (-1, 1)]), 12);
    println!("r = 1/2: minors {:?}", ok);
    assert_eq!(ok, vec![true, true, true]);
    let ko = n3_compose_constant(&lorenz(&q(7, 1)), &id, &box_(&[(-1, 1), (-1, 1), (-1, 1)]), 8);
    println!("r = 7: minors {:?}", ko);
    assert!(ko.contains(&false));
}

fn read_g(path: &str) -> P {
    let txt = std::fs::read_to_string(path).expect("g file");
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
    Poly::from_monomials(deg, &mons)
}

/// N4: Lorenz (σ = 10, b = 8/3), ρ and C± = (±SC, ±SC, ρ − 1) read from the g file: L_V g > 0 outside the equilibria
/// on the absorbing ball x² + y² + (z − c)² ≤ 16c²/15, c = ρ + σ (THEORIE-N §5.1).
/// Heavy: `DYNACERT_TEST_R=path.json cargo test --release --test nonexistence n4 -- --ignored --nocapture`.
#[test]
#[ignore]
fn n4_lorenz() {
    let path = match std::env::var("DYNACERT_TEST_R") {
        Ok(c) => c,
        Err(_) => match common::data_root("non-existence/proto/g_7_exact.json") {
            Some(p) => p.to_string_lossy().into_owned(),
            None => return,
        },
    };
    let txt = std::fs::read_to_string(&path).expect("g file");
    let v: serde_json::Value = serde_json::from_str(&txt).unwrap();
    let rho: Rational = v["rho"].as_str().unwrap().parse().unwrap();
    let sc: Rational = v["sc"].as_str().unwrap().parse().unwrap();
    assert_eq!(Rational::from(&sc * &sc), (q(8, 3) * Rational::from(&rho - 1)), "C± missing from the field file");
    let g = read_g(&path);
    let f = lie_derivative(&lorenz(&rho), &g);
    let delta = std::env::var("DYNACERT_TEST_DELTA").ok().and_then(|s| s.parse::<i64>().ok()).unwrap_or(1024);
    let zrho = Rational::from(&rho - 1);
    let eqs = vec![
        vec![Rational::new(), Rational::new(), Rational::new()],
        vec![sc.clone(), sc.clone(), zrho.clone()],
        vec![Rational::from(-&sc), Rational::from(-&sc), zrho.clone()],
    ];
    let mut excluded_boxes = vec![];
    for pt in &eqs {
        let by: BoxDomain = (0..3).map(|_| (q(-1, delta), q(1, delta))).collect();
        let loc = n4_local(&f, pt, &by, 16).expect("factorisation");
        println!(
            "equilibrium {:?}: minors of M > 0 on ±1/{delta}: {:?}",
            pt.iter().map(|x| x.to_f64()).collect::<Vec<_>>(),
            loc
        );
        assert_eq!(loc, vec![true, true, true]);
        excluded_boxes.push(pt.iter().map(|c| ((c - q(1, delta)), (c + q(1, delta)))).collect::<BoxDomain>());
    }
    let c = Rational::from(&rho + 10);
    let r2 = Rational::from(&c * &c) * q(16, 15);
    let rr = &c * q(1033, 1000); // rr² ≥ 16c²/15
    assert!(Rational::from(&rr * &rr) >= r2);
    let z: BoxDomain = vec![
        (Rational::from(-&rr), rr.clone()),
        (Rational::from(-&rr), rr.clone()),
        (Rational::from(&c - &rr), Rational::from(&c + &rr)),
    ];
    let center = vec![Rational::new(), Rational::new(), c.clone()];
    let depth = std::env::var("DYNACERT_TEST_DEPTH").ok().and_then(|s| s.parse().ok()).unwrap_or(60);
    let (ok, n, remaining) = positive_outside(&f, &z, &excluded_boxes, Some((&center, &r2)), depth);
    println!(
        "ρ = {rho}: L_V g > 0 on the ball outside the equilibria: {ok} ({n} cells, {} remaining)",
        remaining.len()
    );
    for c in remaining.iter().take(5) {
        println!("  remaining {:?}", c.iter().map(|(a, b)| (a.to_f64(), b.to_f64())).collect::<Vec<_>>());
    }
    assert!(ok);
}
