//! Certified non-existence (THEORIE-N): contrapositive of the necessary conditions for existence.
//!
//! Added on 2026-12-19. Three tools, all exact (GMP rationals), positivity by
//! Bernstein (`verdict`):
//! - N2: `periode_1d` — outer graph of a polynomial map of an interval; closed walks of length p,
//!   minus those that stay in a certified expanding/contracting neighbourhood of a fixed point (`voisinage_monotone`).
//!   Zero remaining walks ⇒ no orbit of period p (p prime) in the interval.
//! - N3: `n3_compose_constant` — second additive compound J^[2] of a field on ℝ³ and constant P: Q = J2ᵀP + P J2 ≺ 0
//!   on a box (leading principal minors of −Q > 0) ⇒ zero topological entropy of Inv(box).
//! - N4: `factorise_quadratique`, `n4_local`, `positif_hors` — L_V g ≥ 0 with zeros only at the equilibria:
//!   factorisation F = yᵀ M(y) y near each equilibrium (M ≻ 0, minors) and strict positivity elsewhere.
use crate::algebre::{compose, constante, derivee, determinant, difference, produit, somme, variable, P};
use crate::arith::Iv;
use crate::bernstein::Prepare;
use crate::poly::{Boite, Poly};
use crate::verdict::{cellule, coupe, positif_auto, Issue};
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
pub fn monomes(p: &P) -> Vec<(Vec<usize>, Rational)> {
    p.c.iter().enumerate().filter(|(_, c)| **c != 0).map(|(i, c)| (multi(i, &p.deg), c.clone())).collect()
}

/// Extreme values of the Bernstein coefficients: exact enclosure [m, M] ⊇ p(box).
pub fn enveloppe(pr: &Prepare<Rational>, b: &Boite) -> (Rational, Rational) {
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

fn est_positif(p: &P, b: &Boite, prof: usize) -> bool {
    let (ri, re) = positif_auto(p, b, prof, 6);
    match re {
        None => ri.issue == Issue::Prouve,
        Some(r) => r.issue == Issue::Prouve,
    }
}

// ---------------------------------------------------------------- N2: periods of an interval map

/// s(x) = (f(x) − q)/(x − q) for f of one variable with f(q) = q (exact Ruffini division). Error if f(q) ≠ q.
pub fn quotient_point_fixe(f: &P, q: &Rational) -> Result<P, String> {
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
        return Err(format!("f(q) ≠ q (reste {r})"));
    }
    // (f(x) − q)/(x − q) = (g(x) + x − q)/(x − q) = g(x)/(x − q) + 1
    b[0] += 1;
    Ok(Poly { deg: vec![b.len() - 1], c: b })
}

/// Lemma N2-c: true if s² > 1 on U (expanding) or s² < 1 on U (contracting), proved exactly.
pub fn voisinage_monotone(f: &P, q: &Rational, u: &(Rational, Rational), prof: usize) -> Result<&'static str, String> {
    let s = quotient_point_fixe(f, q)?;
    let s2 = produit(&s, &s);
    let un = constante(1, Rational::from(1));
    let b = vec![u.clone()];
    if est_positif(&difference(&s2, &un), &b, prof) {
        return Ok("expansif");
    }
    if est_positif(&difference(&un, &s2), &b, prof) {
        return Ok("contractant");
    }
    Err("ni expansif ni contractant prouvé sur U".into())
}

#[derive(Debug)]
pub struct RapportPeriode {
    pub boites: usize,
    pub aretes: usize,
    pub marches: u128,
    pub retirees: u128,
    pub exemple: Option<Vec<usize>>,
}

/// N2: outer graph of f on [lo, hi] (n equal boxes), closed walks of length p whose boxes stay
/// in [lo, hi]. A walk whose boxes all lie in the same neighbourhood of `voisinages` is removed (use only
/// with neighbourhoods certified by `voisinage_monotone`). `marches − retirees = 0` ⇒ no orbit of minimal period
/// p (p prime) contained in [lo, hi] (THEORIE-N, th. N2 and corollary N2-d).
pub fn periode_1d(
    f: &P,
    lo: &Rational,
    hi: &Rational,
    n: usize,
    p: usize,
    voisinages: &[(Rational, Rational)],
) -> RapportPeriode {
    assert!(p >= 2, "p ≥ 2 : avec p = 1 le retrait des marches dans U retirerait le point fixe lui-même");
    let pr: Prepare<Rational> = Prepare::new(f);
    let h = Rational::from(hi - lo) / n as u32;
    let bord = |i: usize| lo + Rational::from(&h * i as u32);
    let mut cible: Vec<Option<(usize, usize)>> = Vec::with_capacity(n);
    let mut aretes = 0;
    for i in 0..n {
        let (m, mm) = enveloppe(&pr, &vec![(bord(i), bord(i + 1))]);
        if mm < *lo || m > *hi {
            cible.push(None);
            continue;
        }
        let jl = ((Rational::from(&m - lo)) / &h).ceil();
        let jh = ((Rational::from(&mm - lo)) / &h).floor();
        let jl = (jl.numer().to_i64().unwrap() - 1).max(0) as usize;
        let jh = jh.numer().to_i64().unwrap().min(n as i64 - 1).max(0) as usize;
        aretes += jh + 1 - jl;
        cible.push(Some((jl, jh)));
    }
    let dans = |i: usize, u: &(Rational, Rational)| bord(i) >= u.0 && bord(i + 1) <= u.1;
    let dedans: Vec<Vec<bool>> = (0..n).map(|i| voisinages.iter().map(|u| dans(i, u)).collect()).collect();
    let mut marches = 0u128;
    let mut retirees = 0u128;
    let mut exemple = None;
    let mut chemin = Vec::with_capacity(p + 1);
    fn dfs(
        i0: usize,
        prof: usize,
        p: usize,
        cible: &[Option<(usize, usize)>],
        dedans: &[Vec<bool>],
        chemin: &mut Vec<usize>,
        marches: &mut u128,
        retirees: &mut u128,
        exemple: &mut Option<Vec<usize>>,
    ) {
        let cur = *chemin.last().unwrap();
        let Some((a, b)) = cible[cur] else { return };
        if prof + 1 == p {
            if a <= i0 && i0 <= b {
                *marches += 1;
                let nv = dedans[0].len();
                let retire = (0..nv).any(|k| chemin.iter().all(|&j| dedans[j][k]));
                if retire {
                    *retirees += 1;
                } else if exemple.is_none() {
                    *exemple = Some(chemin.clone());
                }
            }
            return;
        }
        for j in a..=b {
            chemin.push(j);
            dfs(i0, prof + 1, p, cible, dedans, chemin, marches, retirees, exemple);
            chemin.pop();
        }
    }
    for i0 in 0..n {
        chemin.clear();
        chemin.push(i0);
        dfs(i0, 0, p, &cible, &dedans, &mut chemin, &mut marches, &mut retirees, &mut exemple);
    }
    RapportPeriode { boites: n, aretes, marches, retirees, exemple }
}

// ---------------------------------------------------------------- N3: second compound, ℝ³

/// Jacobian J[i][j] = ∂V_i/∂x_j.
pub fn jacobienne(v: &[P]) -> Vec<Vec<P>> {
    v.iter().map(|vi| (0..v.len()).map(|j| derivee(vi, j)).collect()).collect()
}

/// Second additive compound of J (n = 3), basis (e1∧e2, e1∧e3, e2∧e3).
pub fn compose2_3(j: &[Vec<P>]) -> Vec<Vec<P>> {
    let neg = |p: &P| difference(&constante(p.deg.len(), Rational::new()), p);
    vec![
        vec![somme(&j[0][0], &j[1][1]), j[1][2].clone(), neg(&j[0][2])],
        vec![j[2][1].clone(), somme(&j[0][0], &j[2][2]), j[0][1].clone()],
        vec![neg(&j[2][0]), j[1][0].clone(), somme(&j[1][1], &j[2][2])],
    ]
}

fn mineurs_principaux(m: &[Vec<P>]) -> Vec<P> {
    (1..=m.len()).map(|k| determinant(&m[..k].iter().map(|r| r[..k].to_vec()).collect::<Vec<_>>())).collect()
}

/// N3 with constant P: returns, for k = 1..3, whether the k-th leading principal minor of −Q is proved > 0 on z.
/// All three true ⇒ Q ≺ 0 on z (Sylvester) ⇒ THEORIE-N th. N3.
pub fn n3_compose_constant(v: &[P], pm: &[Vec<Rational>], z: &Boite, prof: usize) -> Vec<bool> {
    let nv = v[0].deg.len();
    // P must be symmetric positive definite (otherwise the conclusion is false: P = −I on an expanding field)
    assert!((0..3).all(|a| (0..3).all(|b| pm[a][b] == pm[b][a])), "P non symétrique");
    let pc: Vec<Vec<P>> = pm.iter().map(|r| r.iter().map(|x| constante(nv, x.clone())).collect()).collect();
    for d in mineurs_principaux(&pc) {
        assert!(d.c[0] > 0, "P n'est pas définie positive");
    }
    let j2 = compose2_3(&jacobienne(v));
    let c = |q: &Rational| constante(nv, q.clone());
    let mut mq = vec![vec![constante(nv, Rational::new()); 3]; 3];
    for a in 0..3 {
        for b in 0..3 {
            let mut s = constante(nv, Rational::new());
            for k in 0..3 {
                // (J2ᵀP)_ab = Σ_k J2_ka P_kb; (P J2)_ab = Σ_k P_ak J2_kb
                s = somme(&s, &produit(&j2[k][a], &c(&pm[k][b])));
                s = somme(&s, &produit(&c(&pm[a][k]), &j2[k][b]));
            }
            mq[a][b] = difference(&constante(nv, Rational::new()), &s); // −Q
        }
    }
    mineurs_principaux(&mq).iter().map(|d| est_positif(d, z, prof)).collect()
}

// ---------------------------------------------------------------- N4: L_V g ≥ 0, zeros at the equilibria

/// L_V g = Σ V_i ∂_i g.
pub fn derivee_lie(v: &[P], g: &P) -> P {
    let mut s = constante(g.deg.len(), Rational::new());
    for (i, vi) in v.iter().enumerate() {
        s = somme(&s, &produit(vi, &derivee(g, i)));
    }
    s
}

/// F(pt + y) = yᵀ M(y) y: returns M (symmetric, in y coordinates), or an error if F(pt) ≠ 0 or ∇F(pt) ≠ 0.
pub fn factorise_quadratique(f: &P, pt: &[Rational]) -> Result<Vec<Vec<P>>, String> {
    let n = pt.len();
    let phi: Vec<P> = (0..n).map(|i| somme(&variable(n, i), &constante(n, pt[i].clone()))).collect();
    let mut pw = HashMap::new();
    let g = compose(&monomes(f), &phi, &mut pw);
    let mut parts: Vec<Vec<Vec<(Vec<usize>, Rational)>>> = vec![vec![vec![]; n]; n];
    for (e, c) in monomes(&g) {
        let tot: usize = e.iter().sum();
        if tot < 2 {
            return Err(format!("terme de degré {tot} non nul en y (F(p) ≠ 0 ou ∇F(p) ≠ 0) : {:?} {}", e, c));
        }
        let mut r = e.clone();
        let a = (0..n).find(|&i| r[i] > 0).unwrap();
        r[a] -= 1;
        let b = (0..n).find(|&i| r[i] > 0).unwrap();
        r[b] -= 1;
        parts[a.min(b)][a.max(b)].push((r, c));
    }
    let deg = g.deg.clone();
    let mut m = vec![vec![constante(n, Rational::new()); n]; n];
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
pub fn n4_local(f: &P, pt: &[Rational], boite_y: &Boite, prof: usize) -> Result<Vec<bool>, String> {
    let m = factorise_quadratique(f, pt)?;
    Ok(mineurs_principaux(&m).iter().map(|d| est_positif(d, boite_y, prof)).collect())
}

/// F > 0 on (z ∩ ball) minus the (closed) boxes `exclus`: breadth-first subdivision, parallel; a cell contained
/// in an excluded box, or disjoint from the ball, is skipped. Returns (proved, cells tested, cells remaining).
pub fn positif_hors(
    f: &P,
    z: &Boite,
    exclus: &[Boite],
    boule: Option<(&[Rational], &Rational)>,
    prof: usize,
) -> (bool, usize, Vec<Boite>) {
    use rayon::prelude::*;
    // cell disjoint from the closed ball {|x − centre|² ≤ r2}: exact min of |x − centre|² on the cell > r2
    let hors_boule = |c: &Boite| match boule {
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
    let contenue = |c: &Boite, e: &Boite| c.iter().zip(e).all(|(a, b)| a.0 >= b.0 && a.1 <= b.1);
    // breadth-first traversal, level by level, in parallel
    let mut niveau = vec![z.clone()];
    let mut n = 0;
    let mut restes = vec![];
    for d in (0..=prof).rev() {
        if niveau.is_empty() {
            break;
        }
        n += niveau.len();
        let ouverts: Vec<Boite> = niveau
            .par_iter()
            .filter(|c| !exclus.iter().any(|e| contenue(c, e)) && !hors_boule(c))
            .filter(|c| cellule(&pi, c) != Issue::Prouve && cellule(&pq, c) != Issue::Prouve)
            .cloned()
            .collect();
        if d == 0 {
            restes = ouverts;
            break;
        }
        niveau = ouverts
            .iter()
            .flat_map(|c| {
                let (g, dd) = coupe(c, &f.deg);
                [g, dd]
            })
            .collect();
        if std::env::var("G_TRACE").is_ok() {
            eprintln!("profondeur {} : {} cellules ouvertes", prof - d, niveau.len());
        }
    }
    (restes.is_empty(), n, restes)
}
