//! Stage-3 gestures (THEORIE-COMPLETUDE §12) on equations that are not Hilbert's problem:
//! 1. a map: the period-3 saddle-node of the logistic family (gestures 2 + 3, `stage3::pli`);
//! 2. a PDE: the pitchfork of u_t = u_xx + λu − u³ on (0, π), Dirichlet, Galerkin on sin x, sin 3x, sin 5x
//!    (gestures 1 + 3, `stage3::eclater` then `stage3::branche`), uniformly down to the bifurcation λ = 1.
use dynacert::algebra::{self, P};
use dynacert::arith::Iv;
use dynacert::stage3::{self, Substitution};
use rug::Rational;
use std::collections::HashMap;

fn q(s: &str) -> Rational {
    s.parse().unwrap()
}

/// f(x) = a x (1 − x) in variables (x, a), and F = f∘f∘f(x) − x.
fn logistic_period3() -> P {
    let x = algebra::variable(2, 0);
    let a = algebra::variable(2, 1);
    let ax = algebra::product_(&a, &x);
    let f = algebra::compact(&algebra::difference(&ax, &algebra::product_(&ax, &x)));
    let mut cache = HashMap::new();
    let mon = stage3::monomials(&f);
    let f2 = algebra::compound(&mon, &[f.clone(), a.clone()], &mut cache);
    let mut cache = HashMap::new();
    let f3 = algebra::compound(&mon, &[f2, a.clone()], &mut cache);
    algebra::compact(&algebra::difference(&f3, &x))
}

#[test]
fn fold_period3_logistic() {
    // proposer (mpmath, untrusted): x* ≈ 0.15992881844625638894, a* = 1 + √8 ≈ 3.82842712474619009760
    let f = logistic_period3();
    let m = [q("15992881844625638894/100000000000000000000"), q("382842712474619009760/100000000000000000000")];
    let rap = stage3::fold(&f, 0, 1, &m).unwrap();
    assert!(rap.proved, "Krawczyk on (F, F_x) must prove a unique fold: {:?}", rap.k);
    // non-degenerate double zero and transversal unfolding on the whole box
    assert!(rap.signs.iter().all(|&s| s != 0), "signs of F_xx and F_a: {:?}", rap.signs);
    // the certified parameter box contains 1 + √8 exactly: (a − 1)² = 8 changes sign on it
    let ka = rap.k[1];
    let (lo, hi) = (Rational::from_f64(ka.lo).unwrap() - 1u32, Rational::from_f64(ka.hi).unwrap() - 1u32);
    assert!(Rational::from(&lo * &lo) < 8u32 && Rational::from(&hi * &hi) > 8u32);
    println!("fold: a ∈ [{:.17}, {:.17}], signs {:?}", ka.lo, ka.hi, rap.signs);
}

/// (2/π) ∫_0^π sin(n₁x) sin(n₂x) sin(n₃x) sin(n₄x) dx = (1/8) Σ_{ε ∈ {±1}⁴, Σ ε_t n_t = 0} Π ε_t (exact).
fn c4(n: [i64; 4]) -> Rational {
    let mut s = 0i64;
    for m in 0..16u32 {
        let e: Vec<i64> = (0..4).map(|t| if m >> t & 1 == 1 { -1 } else { 1 }).collect();
        if (0..4).map(|t| e[t] * n[t]).sum::<i64>() == 0 {
            s += e.iter().product::<i64>();
        }
    }
    Rational::from((s, 8))
}

/// Galerkin system of u_t = u_xx + λu − u³ on odd modes: E_k = (λ − k²) a_k − P_k(a), variables (a₁, a₃, a₅, λ).
fn galerkin_cubic_heat(modes: &[i64]) -> Vec<P> {
    let n = modes.len();
    let nv = n + 1;
    let lam = algebra::variable(nv, n);
    let a: Vec<P> = (0..n).map(|i| algebra::variable(nv, i)).collect();
    let mut eqs = vec![];
    for (ik, &k) in modes.iter().enumerate() {
        let lin = algebra::product_(&algebra::sum_(&lam, &algebra::constant(nv, Rational::from(-k * k))), &a[ik]);
        let mut cub = algebra::constant(nv, Rational::new());
        for (i, &ni) in modes.iter().enumerate() {
            for (j, &nj) in modes.iter().enumerate() {
                for (l, &nl) in modes.iter().enumerate() {
                    let c = c4([ni, nj, nl, k]);
                    if c != 0 {
                        let t = algebra::product_(&algebra::product_(&a[i], &a[j]), &a[l]);
                        cub = algebra::sum_(&cub, &algebra::scale(&t, &c));
                    }
                }
            }
        }
        eqs.push(algebra::compact(&algebra::difference(&lin, &cub)));
    }
    eqs
}

/// Float Newton in the unknowns at a fixed parameter value (proposer only).
fn newton(eqs: &[P], m0: &[f64], s: f64) -> Vec<f64> {
    let sys: Vec<_> = eqs.iter().map(stage3::sparse).collect();
    let n = m0.len();
    let mut x = m0.to_vec();
    for _ in 0..40 {
        let mut pt: Vec<Iv> = x.iter().map(|v| Iv { lo: *v, hi: *v }).collect();
        pt.push(Iv { lo: s, hi: s });
        let ev: Vec<_> = sys.iter().map(|p| p.evaluate(&pt)).collect();
        let j: Vec<Vec<f64>> = ev.iter().map(|g| g.d[..n].iter().map(|d| 0.5 * (d.lo + d.hi)).collect()).collect();
        let inv = dynacert::witness::float_inverse(&j).unwrap();
        let fv: Vec<f64> = ev.iter().map(|g| 0.5 * (g.v.lo + g.v.hi)).collect();
        for i in 0..n {
            x[i] -= (0..n).map(|k| inv[i][k] * fv[k]).sum::<f64>();
        }
    }
    x
}

#[test]
fn pitchfork_blown_up() {
    let modes = [1, 3, 5];
    let eqs = galerkin_cubic_heat(&modes);
    // gesture 1: λ = 1 + s², a_k = s α_k, then exact division by the largest power of s
    let mut subs: Vec<Substitution> =
        modes.iter().map(|_| Substitution { c: Rational::new(), k: Rational::from(1), w: 1, keep: true }).collect();
    subs.push(Substitution { c: Rational::from(1), k: Rational::from(1), w: 2, keep: false });
    let ec = stage3::blow_up(&eqs, &subs);
    // E₁ = s³ (α₁ − P₁(α)) + …, E₃, E₅ = s ((1 − k²) α_k + …): the margin reappears after division
    assert_eq!(ec.powers, vec![3, 1, 1]);
    // gesture 3: one branch for every s in each slice, uniformly down to s = 0 (λ = 1, the bifurcation)
    let tranches = [("0", "1/8"), ("1/8", "1/4"), ("1/4", "3/8"), ("3/8", "1/2")];
    let mut m0 = vec![2.0 / 3f64.sqrt(), 0.0, 0.0];
    for (lo, hi) in tranches {
        let (a, b) = (q(lo), q(hi));
        let mid = 0.5 * (a.to_f64() + b.to_f64());
        m0 = newton(&ec.equations, &m0, mid);
        let m: Vec<Rational> = m0.iter().map(|v| Rational::from_f64(*v).unwrap()).collect();
        let rap = stage3::branch(&ec.equations, &m, &[(a, b)], &stage3::Rules::standard()).unwrap();
        assert!(rap.proved, "slice s ∈ [{lo}, {hi}]: K = {:?}", rap.k);
        println!("s ∈ [{lo}, {hi}]: α₁ ∈ [{:.6}, {:.6}], r = {}", rap.k[0].lo, rap.k[0].hi, rap.r[0].to_f64());
    }
}
