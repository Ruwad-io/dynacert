//! Exact replay of THEORIE-BANAJI-UNICITE, sections 4-6. External certificates are
//! checked against the vector field before calling the existing Sturm kernel.
mod common;
use dynacert::cad2::{eval, isolate};
use rug::Rational;
use serde_json::Value;
use std::collections::BTreeSet;

type Network = (i32, [(i32, i32); 3]);

#[test]
fn integer_hopf_inventory() {
    let mut networks = BTreeSet::<Network>::new();
    let mut exceptions = vec![];
    let mut counts = [0; 3];
    // Product molecularity <= 7. The first reaction consumes 2X, the second X+Y.
    for case in [9, 10] {
        for a in 1..=4 {
            for d in 1..=5 - a {
                for n in -1..=6 {
                    for m in 0..=7 {
                        let j_min = if case == 9 { -1 } else { 0 };
                        for j in j_min..=7 + j_min - m {
                            let class = match (case, m) {
                                (9, 0) if j == -1 && d + a * n > 0 => 0,
                                (9, 1..) if d + a * n > 0 && d * m + a * j < -2 * n * a * m => 1,
                                (10, 1..) if n == -1 && d > a && d * m + a * j < 2 * a * m => 2,
                                _ => continue,
                            };
                            let g = (case, [(a, d), (-1, n), (m, j)]);
                            assert!(networks.insert(g));
                            counts[class] += 1;
                            if class == 1 {
                                let e = -n * m - j;
                                let q = Rational::from((a * e, d + a * n));
                                assert!(q > m && e > 0 && n <= 0);
                                let threshold = (q.clone().square() - Rational::from(m * m)) * a
                                    / (q.clone() * (Rational::from(e) - q.clone() * n));
                                let b = threshold.clone() * n + a;
                                assert!(threshold > 0 && b > 0 && b <= a);
                                if b * q > 2 * a * m {
                                    exceptions.push(g);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    assert_eq!(counts, [74, 30, 12]);
    assert_eq!(exceptions, [3, 4].map(|a| (9, [(a, 1), (-1, 0), (1, -1)])));
    if let Some(path) = common::data_root("banaji-cycle/sorties/hopf_numerique.json") {
        let saved: Vec<Network> = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
        assert_eq!(saved.len(), networks.len());
        assert_eq!(saved.into_iter().collect::<BTreeSet<_>>(), networks);
    }
}

#[test]
fn exact_barriers_and_parameter_coverage() {
    let Some(path) = common::data_root("banaji-cycle/sorties/barrieres.json") else { return };
    let rows: Vec<Value> = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
    let mut coverage = vec![];
    for row in rows {
        let [c, s, end, low, high, p, d] =
            ["c", "s", "end", "low", "high", "p100", "d100"].map(|k| row[k].as_i64().unwrap());
        coverage.push((c, low, high));
        assert!(0 < s && s < c && c < end && end <= 6);
        assert!(high < c * c && low >= 2 * c - 1 && low < high);
        assert!(s >= c - 1 || (c - 1 - s).pow(2) <= c * c - high);
        assert!((end - c + 1).pow(2) >= c * c - low);
        let polys = row["polynomials"].as_array().unwrap();
        assert_eq!(polys.len(), 4);
        for (index, coeffs) in polys.iter().enumerate() {
            let (left, right) = [(s, end), (s, end), (s, c), (c, end)][index];
            let poly: Vec<_> = coeffs.as_array().unwrap().iter().map(|v| Rational::from(v.as_i64().unwrap())).collect();
            assert_eq!(poly.len(), 5);
            // t=(left+right*u)/(1+u). Check 100^2 (1+u)^4 times the
            // claimed polynomial. Five distinct points prove the degree <=4
            // identity. V(s)=0 by construction, so V/(t-s) has degree <=2.
            for u in 1i64..=5 {
                let t = Rational::from((left + right * u, 1 + u));
                let offset = t.clone() - s;
                let b = Rational::from((c * (s + 1).pow(2), s)) + (offset.clone() * d - p) * offset.clone() / 100i64;
                let bp = (offset.clone() * (2 * d) - p) / 100i64;
                let source = (t.clone() + 1i64).square();
                let v = source.clone() * c - t.clone() * &b;
                let value = if index == 0 {
                    v / offset
                } else {
                    let lambda = match index {
                        1 => Rational::from(low),
                        2 => Rational::from(c * c - 1),
                        _ => Rational::from(c * c) - (t - c + 1i64).square(),
                    };
                    bp * v - lambda * (source - b)
                };
                assert_eq!(eval(&poly, &u.into()), value * 10000i64 * (1 + u).pow(4));
            }
            assert!(poly[0] > 0 && poly[4] > 0);
            assert!(isolate(&poly, &Rational::new()).is_empty());
        }
    }
    assert_eq!(coverage, [(3, 5, 8), (4, 7, 12), (4, 12, 15)]);
}
