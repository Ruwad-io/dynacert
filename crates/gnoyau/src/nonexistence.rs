//! Non-existence certifiée (pistes/non-existence, THEORIE-N.md) : contraposée des conditions nécessaires d'existence.
//!
//! Ajouté le 19 déc. 2026 par le fil « non-existence ». Trois outils, tout en exact (rationnels GMP), positivité par
//! Bernstein (`verdict`) :
//! - N2 : `periode_1d` — graphe extérieur d'une application polynomiale d'un intervalle ; marches fermées de longueur p,
//!   moins celles qui restent dans un voisinage expansif/contractant certifié d'un point fixe (`voisinage_monotone`).
//!   Zéro marche restante ⇒ aucune orbite de période p (p premier) dans l'intervalle.
//! - N3 : `n3_compose_constant` — second composé additif J^[2] d'un champ de ℝ³ et P constante : Q = J2ᵀP + P J2 ≺ 0
//!   sur une boîte (mineurs principaux de −Q > 0) ⇒ entropie topologique nulle de Inv(boîte).
//! - N4 : `factorise_quadratique`, `n4_local`, `positif_hors` — L_V g ≥ 0 avec zéros aux seuls équilibres :
//!   factorisation F = yᵀ M(y) y près de chaque équilibre (M ≻ 0, mineurs) et positivité stricte ailleurs.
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

/// Monômes non nuls (exposants, coefficient).
pub fn monomes(p: &P) -> Vec<(Vec<usize>, Rational)> {
    p.c.iter().enumerate().filter(|(_, c)| **c != 0).map(|(i, c)| (multi(i, &p.deg), c.clone())).collect()
}

/// Valeurs extrêmes des coefficients de Bernstein : enveloppe exacte [m, M] ⊇ p(boîte).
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

// ---------------------------------------------------------------- N2 : périodes d'une application de l'intervalle

/// s(x) = (f(x) − q)/(x − q) pour f d'une variable avec f(q) = q (division exacte de Ruffini). Erreur si f(q) ≠ q.
pub fn quotient_point_fixe(f: &P, q: &Rational) -> Result<P, String> {
    assert_eq!(f.deg.len(), 1);
    let d = f.deg[0];
    let mut a = f.c.clone();
    a[1] -= 1; // g(x) = f(x) − x
               // division de g par (x − q) : schéma de Horner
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

/// Lemme N2-c : vrai si s² > 1 sur U (expansif) ou s² < 1 sur U (contractant), prouvé en exact.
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

/// N2 : graphe extérieur de f sur [lo, hi] (n boîtes égales), marches fermées de longueur p dont les boîtes restent
/// dans [lo, hi]. Une marche dont toutes les boîtes sont dans un même voisinage de `voisinages` est retirée (à n'utiliser
/// qu'avec des voisinages certifiés par `voisinage_monotone`). `marches − retirees = 0` ⇒ aucune orbite de période
/// minimale p (p premier) contenue dans [lo, hi] (THEORIE-N, th. N2 et corollaire N2-d).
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

// ---------------------------------------------------------------- N3 : second composé, ℝ³

/// Jacobienne J[i][j] = ∂V_i/∂x_j.
pub fn jacobienne(v: &[P]) -> Vec<Vec<P>> {
    v.iter().map(|vi| (0..v.len()).map(|j| derivee(vi, j)).collect()).collect()
}

/// Second composé additif de J (n = 3), base (e1∧e2, e1∧e3, e2∧e3).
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

/// N3 avec P constante : renvoie, pour k = 1..3, si le k-ième mineur principal de −Q est prouvé > 0 sur z.
/// Les trois vrais ⇒ Q ≺ 0 sur z (Sylvester) ⇒ THEORIE-N th. N3.
pub fn n3_compose_constant(v: &[P], pm: &[Vec<Rational>], z: &Boite, prof: usize) -> Vec<bool> {
    let nv = v[0].deg.len();
    // P doit être symétrique définie positive (sinon la conclusion est fausse : P = −I sur un champ expansif)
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
                // (J2ᵀP)_ab = Σ_k J2_ka P_kb ; (P J2)_ab = Σ_k P_ak J2_kb
                s = somme(&s, &produit(&j2[k][a], &c(&pm[k][b])));
                s = somme(&s, &produit(&c(&pm[a][k]), &j2[k][b]));
            }
            mq[a][b] = difference(&constante(nv, Rational::new()), &s); // −Q
        }
    }
    mineurs_principaux(&mq).iter().map(|d| est_positif(d, z, prof)).collect()
}

// ---------------------------------------------------------------- N4 : L_V g ≥ 0, zéros aux équilibres

/// L_V g = Σ V_i ∂_i g.
pub fn derivee_lie(v: &[P], g: &P) -> P {
    let mut s = constante(g.deg.len(), Rational::new());
    for (i, vi) in v.iter().enumerate() {
        s = somme(&s, &produit(vi, &derivee(g, i)));
    }
    s
}

/// F(pt + y) = yᵀ M(y) y : renvoie M (symétrique, en coordonnées y), ou une erreur si F(pt) ≠ 0 ou ∇F(pt) ≠ 0.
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

/// N4 local : M(y) ≻ 0 sur la boîte (en coordonnées y = x − pt) ⇒ F > 0 sur la boîte privée de pt.
pub fn n4_local(f: &P, pt: &[Rational], boite_y: &Boite, prof: usize) -> Result<Vec<bool>, String> {
    let m = factorise_quadratique(f, pt)?;
    Ok(mineurs_principaux(&m).iter().map(|d| est_positif(d, boite_y, prof)).collect())
}

/// F > 0 sur (z ∩ boule) privée des boîtes `exclus` (fermées) : subdivision en largeur, parallèle ; une cellule contenue
/// dans une boîte exclue, ou disjointe de la boule, est sautée. Renvoie (prouvé, cellules testées, cellules restantes).
pub fn positif_hors(
    f: &P,
    z: &Boite,
    exclus: &[Boite],
    boule: Option<(&[Rational], &Rational)>,
    prof: usize,
) -> (bool, usize, Vec<Boite>) {
    use rayon::prelude::*;
    // cellule disjointe de la boule fermée {|x − centre|² ≤ r2} : min exact de |x − centre|² sur la cellule > r2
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
    // parcours en largeur, niveau par niveau, en parallèle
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
