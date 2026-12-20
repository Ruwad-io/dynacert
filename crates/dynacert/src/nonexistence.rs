//! Certified non-existence (THEORIE-N): contrapositive of the necessary conditions for existence.
//!
//! Added on 2026-12-19. Three tools, all exact (GMP rationals), positivity by
//! Bernstein (`verdict`):
//! - N2: `period_1d` — outer graph of a polynomial map of an interval; closed walks of length p,
//!   minus those that stay in a certified expanding/contracting neighbourhood of a fixed point (`monotone_neighbourhood`).
//!   Zero remaining walks ⇒ no orbit of period p (p prime) in the interval.
//! - N3: `n3_compose_constant` — second additive compound J^[2] of a field on ℝ³ and constant P: Q = J2ᵀP + P J2 ≺ 0
//!   on a box (leading principal minors of −Q > 0) ⇒ zero topological entropy of Inv(box).
//! - N4: `factor_quadratic`, `n4_local`, `positive_outside` — L_V g ≥ 0 with zeros only at the equilibria:
//!   factorisation F = yᵀ M(y) y near each equilibrium (M ≻ 0, minors) and strict positivity elsewhere.
use crate::algebra::{compound, constant, derivative, determinant, difference, product_, sum_, variable, P};
use crate::arith::Iv;
use crate::bernstein::Prepare;
use crate::poly::{BoxDomain, Poly};
use crate::verdict::{cell, positive_auto, split, Issue};
use rug::Rational;
use std::collections::HashMap;

fn multi(idx: usize, deg: &[usize]) -> Vec<usize> {
    let mut r = idx;
    let mut e = vec![0; deg.len()];
    for i in (0..deg.len()).rev() {
        e[i] = r % (deg[i] + 1);
        r /= deg[i] + 1;
    }
    e
}

/// Non-zero monomials (exponents, coefficient).
pub fn monomials(p: &P) -> Vec<(Vec<usize>, Rational)> {
    p.c.iter().enumerate().filter(|(_, c)| **c != 0).map(|(i, c)| (multi(i, &p.deg), c.clone())).collect()
}

/// Extreme values of the Bernstein coefficients: exact enclosure [m, M] ⊇ p(box).
pub fn envelope(pr: &Prepare<Rational>, b: &BoxDomain) -> (Rational, Rational) {
    let q = pr.coefficients(b);
    let mut m = q.c[0].clone();
    let mut mm = q.c[0].clone();
    for x in &q.c {
        if *x < m {
            m = x.clone();
        }
        if *x > mm {
            mm = x.clone();
        }
    }
    (m, mm)
}

fn is_positive(p: &P, b: &BoxDomain, depth: usize) -> bool {
    let (ri, re) = positive_auto(p, b, depth, 6);
    match re {
        None => ri.outcome == Issue::Proved,
        Some(r) => r.outcome == Issue::Proved,
    }
}

// ---------------------------------------------------------------- N2: periods of an interval map

/// s(x) = (f(x) − q)/(x − q) for f of one variable with f(q) = q (exact Ruffini division). Error if f(q) ≠ q.
pub fn fixed_point_quotient(f: &P, q: &Rational) -> Result<P, String> {
    assert_eq!(f.deg.len(), 1);
    let d = f.deg[0];
    let mut a = f.c.clone();
    a[1] -= 1; // g(x) = f(x) − x
               // division of g by (x − q): Horner scheme
    let mut b = vec![Rational::new(); d.max(1)];
    let mut r = Rational::new();
    for k in (0..=d).rev() {
        r = Rational::from(&r * q) + &a[k];
        if k > 0 {
            b[k - 1] = r.clone();
        }
    }
    if r != 0 {
        return Err(format!("f(q) ≠ q (remainder {r})"));
    }
    // (f(x) − q)/(x − q) = (g(x) + x − q)/(x − q) = g(x)/(x − q) + 1
    b[0] += 1;
    Ok(Poly { deg: vec![b.len() - 1], c: b })
}

/// Lemma N2-c: true if s² > 1 on U (expanding) or s² < 1 on U (contracting), proved exactly.
pub fn monotone_neighbourhood(
    f: &P,
    q: &Rational,
    u: &(Rational, Rational),
    depth: usize,
) -> Result<&'static str, String> {
    let s = fixed_point_quotient(f, q)?;
    let s2 = product_(&s, &s);
    let un = constant(1, Rational::from(1));
    let b = vec![u.clone()];
    if is_positive(&difference(&s2, &un), &b, depth) {
        return Ok("expanding");
    }
    if is_positive(&difference(&un, &s2), &b, depth) {
        return Ok("contracting");
    }
    Err("neither expanding nor contracting proved on U".into())
}

#[derive(Debug)]
pub struct PeriodReport {
    pub boxes: usize,
    pub edges: usize,
    pub walks: u128,
    pub removed: u128,
    pub example: Option<Vec<usize>>,
}

/// N2: outer graph of f on [lo, hi] (n equal boxes), closed walks of length p whose boxes stay
/// in [lo, hi]. A walk whose boxes all lie in the same neighbourhood of `neighbourhoods` is removed (use only
/// with neighbourhoods certified by `monotone_neighbourhood`). `walks − removed = 0` ⇒ no orbit of minimal period
/// p (p prime) contained in [lo, hi] (THEORIE-N, th. N2 and corollary N2-d).
pub fn period_1d(
    f: &P,
    lo: &Rational,
    hi: &Rational,
    n: usize,
    p: usize,
    neighbourhoods: &[(Rational, Rational)],
) -> PeriodReport {
    assert!(p >= 2, "p ≥ 2: with p = 1, removing the walks in U would remove the fixed point itself");
    let pr: Prepare<Rational> = Prepare::new(f);
    let h = Rational::from(hi - lo) / n as u32;
    let edge = |i: usize| lo + Rational::from(&h * i as u32);
    let mut target: Vec<Option<(usize, usize)>> = Vec::with_capacity(n);
    let mut edges = 0;
    for i in 0..n {
        let (m, mm) = envelope(&pr, &vec![(edge(i), edge(i + 1))]);
        if mm < *lo || m > *hi {
            target.push(None);
            continue;
        }
        let jl = ((Rational::from(&m - lo)) / &h).ceil();
        let jh = ((Rational::from(&mm - lo)) / &h).floor();
        let jl = (jl.numer().to_i64().unwrap() - 1).max(0) as usize;
        let jh = jh.numer().to_i64().unwrap().min(n as i64 - 1).max(0) as usize;
        edges += jh + 1 - jl;
        target.push(Some((jl, jh)));
    }
    let inside = |i: usize, u: &(Rational, Rational)| edge(i) >= u.0 && edge(i + 1) <= u.1;
    let inside_: Vec<Vec<bool>> = (0..n).map(|i| neighbourhoods.iter().map(|u| inside(i, u)).collect()).collect();
    let mut walks = 0u128;
    let mut removed = 0u128;
    let mut example = None;
    let mut path = Vec::with_capacity(p + 1);
    fn dfs(
        i0: usize,
        depth: usize,
        p: usize,
        target: &[Option<(usize, usize)>],
        inside_: &[Vec<bool>],
        path: &mut Vec<usize>,
        walks: &mut u128,
        removed: &mut u128,
        example: &mut Option<Vec<usize>>,
    ) {
        let cur = *path.last().unwrap();
        let Some((a, b)) = target[cur] else { return };
        if depth + 1 == p {
            if a <= i0 && i0 <= b {
                *walks += 1;
                let nv = inside_[0].len();
                let removes = (0..nv).any(|k| path.iter().all(|&j| inside_[j][k]));
                if removes {
                    *removed += 1;
                } else if example.is_none() {
                    *example = Some(path.clone());
                }
            }
            return;
        }
        for j in a..=b {
            path.push(j);
            dfs(i0, depth + 1, p, target, inside_, path, walks, removed, example);
            path.pop();
        }
    }
    for i0 in 0..n {
        path.clear();
        path.push(i0);
        dfs(i0, 0, p, &target, &inside_, &mut path, &mut walks, &mut removed, &mut example);
    }
    PeriodReport { boxes: n, edges, walks, removed, example }
}

// ---------------------------------------------------------------- N3: second compound, ℝ³

/// Jacobian J[i][j] = ∂V_i/∂x_j.
pub fn jacobian(v: &[P]) -> Vec<Vec<P>> {
    v.iter().map(|vi| (0..v.len()).map(|j| derivative(vi, j)).collect()).collect()
}

/// Second additive compound of J (n = 3), basis (e1∧e2, e1∧e3, e2∧e3).
pub fn compose2_3(j: &[Vec<P>]) -> Vec<Vec<P>> {
    let neg = |p: &P| difference(&constant(p.deg.len(), Rational::new()), p);
    vec![
        vec![sum_(&j[0][0], &j[1][1]), j[1][2].clone(), neg(&j[0][2])],
        vec![j[2][1].clone(), sum_(&j[0][0], &j[2][2]), j[0][1].clone()],
        vec![neg(&j[2][0]), j[1][0].clone(), sum_(&j[1][1], &j[2][2])],
    ]
}

fn principal_minors(m: &[Vec<P>]) -> Vec<P> {
    (1..=m.len()).map(|k| determinant(&m[..k].iter().map(|r| r[..k].to_vec()).collect::<Vec<_>>())).collect()
}

/// N3 with constant P: returns, for k = 1..3, whether the k-th leading principal minor of −Q is proved > 0 on z.
/// All three true ⇒ Q ≺ 0 on z (Sylvester) ⇒ THEORIE-N th. N3.
pub fn n3_compose_constant(v: &[P], pm: &[Vec<Rational>], z: &BoxDomain, depth: usize) -> Vec<bool> {
    let nv = v[0].deg.len();
    // P must be symmetric positive definite (otherwise the conclusion is false: P = −I on an expanding field)
    assert!((0..3).all(|a| (0..3).all(|b| pm[a][b] == pm[b][a])), "P is not symmetric");
    let pc: Vec<Vec<P>> = pm.iter().map(|r| r.iter().map(|x| constant(nv, x.clone())).collect()).collect();
    for d in principal_minors(&pc) {
        assert!(d.c[0] > 0, "P is not positive definite");
    }
    let j2 = compose2_3(&jacobian(v));
    let c = |q: &Rational| constant(nv, q.clone());
    let mut mq = vec![vec![constant(nv, Rational::new()); 3]; 3];
    for a in 0..3 {
        for b in 0..3 {
            let mut s = constant(nv, Rational::new());
            for k in 0..3 {
                // (J2ᵀP)_ab = Σ_k J2_ka P_kb; (P J2)_ab = Σ_k P_ak J2_kb
                s = sum_(&s, &product_(&j2[k][a], &c(&pm[k][b])));
                s = sum_(&s, &product_(&c(&pm[a][k]), &j2[k][b]));
            }
            mq[a][b] = difference(&constant(nv, Rational::new()), &s); // −Q
        }
    }
    principal_minors(&mq).iter().map(|d| is_positive(d, z, depth)).collect()
}

// ---------------------------------------------------------------- N4: L_V g ≥ 0, zeros at the equilibria

/// L_V g = Σ V_i ∂_i g.
pub fn lie_derivative(v: &[P], g: &P) -> P {
    let mut s = constant(g.deg.len(), Rational::new());
    for (i, vi) in v.iter().enumerate() {
        s = sum_(&s, &product_(vi, &derivative(g, i)));
    }
    s
}

/// F(pt + y) = yᵀ M(y) y: returns M (symmetric, in y coordinates), or an error if F(pt) ≠ 0 or ∇F(pt) ≠ 0.
pub fn factor_quadratic(f: &P, pt: &[Rational]) -> Result<Vec<Vec<P>>, String> {
    let n = pt.len();
    let phi: Vec<P> = (0..n).map(|i| sum_(&variable(n, i), &constant(n, pt[i].clone()))).collect();
    let mut pw = HashMap::new();
    let g = compound(&monomials(f), &phi, &mut pw);
    let mut parts: Vec<Vec<Vec<(Vec<usize>, Rational)>>> = vec![vec![vec![]; n]; n];
    for (e, c) in monomials(&g) {
        let tot: usize = e.iter().sum();
        if tot < 2 {
            return Err(format!("non-zero term of degree {tot} in y (F(p) ≠ 0 or ∇F(p) ≠ 0): {:?} {}", e, c));
        }
        let mut r = e.clone();
        let a = (0..n).find(|&i| r[i] > 0).unwrap();
        r[a] -= 1;
        let b = (0..n).find(|&i| r[i] > 0).unwrap();
        r[b] -= 1;
        parts[a.min(b)][a.max(b)].push((r, c));
    }
    let deg = g.deg.clone();
    let mut m = vec![vec![constant(n, Rational::new()); n]; n];
    for a in 0..n {
        for b in a..n {
            let mut p = Poly::<Rational>::zeros(deg.clone());
            for (e, c) in &parts[a][b] {
                let mut idx = 0;
                for (i, &k) in e.iter().enumerate() {
                    idx = idx * (deg[i] + 1) + k;
                }
                p.c[idx] += if a == b { c.clone() } else { Rational::from(c / 2u32) };
            }
            m[a][b] = p.clone();
            m[b][a] = p;
        }
    }
    Ok(m)
}

/// Local N4: M(y) ≻ 0 on the box (in coordinates y = x − pt) ⇒ F > 0 on the box minus pt.
pub fn n4_local(f: &P, pt: &[Rational], box_y: &BoxDomain, depth: usize) -> Result<Vec<bool>, String> {
    let m = factor_quadratic(f, pt)?;
    Ok(principal_minors(&m).iter().map(|d| is_positive(d, box_y, depth)).collect())
}

/// F > 0 on (z ∩ ball) minus the (closed) boxes `excluded_boxes`: breadth-first subdivision, parallel; a cell contained
/// in an excluded box, or disjoint from the ball, is skipped. Returns (proved, cells tested, cells remaining).
pub fn positive_outside(
    f: &P,
    z: &BoxDomain,
    excluded_boxes: &[BoxDomain],
    ball: Option<(&[Rational], &Rational)>,
    depth: usize,
) -> (bool, usize, Vec<BoxDomain>) {
    use rayon::prelude::*;
    // cell disjoint from the closed ball {|x − centre|² ≤ r2}: exact min of |x − centre|² on the cell > r2
    let outside_ball = |c: &BoxDomain| match ball {
        None => false,
        Some((ctr, r2)) => {
            let mut d2 = Rational::new();
            for ((lo, hi), m) in c.iter().zip(ctr) {
                let e = if m < lo {
                    Rational::from(lo - m)
                } else if m > hi {
                    Rational::from(m - hi)
                } else {
                    Rational::new()
                };
                d2 += Rational::from(&e * &e);
            }
            d2 > *r2
        }
    };
    let pi: Prepare<Iv> = Prepare::new(f);
    let pq: Prepare<Rational> = Prepare::new(f);
    let contained = |c: &BoxDomain, e: &BoxDomain| c.iter().zip(e).all(|(a, b)| a.0 >= b.0 && a.1 <= b.1);
    // breadth-first traversal, level by level, in parallel
    let mut level = vec![z.clone()];
    let mut n = 0;
    let mut remaining = vec![];
    for d in (0..=depth).rev() {
        if level.is_empty() {
            break;
        }
        n += level.len();
        let open: Vec<BoxDomain> = level
            .par_iter()
            .filter(|c| !excluded_boxes.iter().any(|e| contained(c, e)) && !outside_ball(c))
            .filter(|c| cell(&pi, c) != Issue::Proved && cell(&pq, c) != Issue::Proved)
            .cloned()
            .collect();
        if d == 0 {
            remaining = open;
            break;
        }
        level = open
            .iter()
            .flat_map(|c| {
                let (g, dd) = split(c, &f.deg);
                [g, dd]
            })
            .collect();
        if std::env::var("DYNACERT_TRACE").is_ok() {
            eprintln!("depth {}: {} open cells", depth - d, level.len());
        }
    }
    (remaining.is_empty(), n, remaining)
}
