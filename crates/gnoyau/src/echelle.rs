//! Relative certificate by quasi-homogeneous blow-up (THEORIE-RZ, part I,
//! theorem REL-1 and proposition REL-2).
//!
//! Problem: near a degenerate point (here the origin), Φ vanishes; no **absolute** bound Φ ≥ e > 0 exists, and
//! a judge with absolute error e fails on a whole neighbourhood. Remedy: blow up, then divide exactly.
//! Three steps, all exact (no floating point):
//! 1. Weighted substitution, chart (k, ±): x_k = ±s^{w_k}, x_i = s^{w_i} X_i (i ≠ k), s ∈ [0, s0], |X_i| ≤ 1.
//!    s stays **a single** variable (relaxing s² into a free parameter breaks the cancellations: failure of
//!    an earlier prototype, eclate63.py).
//! 2. Division by s^m, m = smallest weighted degree Σ w_i α_i of the monomials of Φ (the same in every chart).
//! 3. Bernstein judge (`verdict::positif_auto`) on the quotient Q = Φ / s^m.
//! If Q > 0 on every chart: Φ(x) ≥ q_min · ρ_w(x)^m for 0 < ρ_w(x) ≤ s0, where ρ_w(x) = max_k |x_k|^{1/w_k}.
//!
//! Stop criterion (requested by the renormalisation work): P(X) = Q(0, X) is the quasi-homogeneous principal part, read
//! on the exceptional divisor s = 0. If a certified lower bound of P exceeds a certified upper bound of |Q − P| on the
//! chart, Q > 0 is proved by the principal part alone ("arret" = true): no need to blow up further.
//! Written on 2026-12-20. Statements: AI-written proof, not yet reviewed.
use crate::bernstein::{borne_inf, Prepare};
use crate::poly::{Boite, Poly};
use crate::verdict::{positif_auto, Issue};
use rug::Rational;
use serde_json::{json, Value};

/// Chart (k, sign) of the blow-up: variables (s, X_i for i ≠ k).
#[derive(Clone, Debug)]
pub struct Carte {
    pub k: usize,
    pub positif: bool,
    /// quotient Q(s, X) = Φ / s^m in this chart
    pub q: Poly<Rational>,
    /// principal part P(X) = Q(0, X) (polynomial in the X only; constant if n = 1)
    pub p: Poly<Rational>,
    /// remainder R = Q − P (terms of degree ≥ 1 in s)
    pub r: Poly<Rational>,
}

/// Multi-indices → `Poly` storage (last variable fastest).
fn multi(deg: &[usize], mut idx: usize) -> Vec<usize> {
    let mut e = vec![0; deg.len()];
    for i in (0..deg.len()).rev() {
        e[i] = idx % (deg[i] + 1);
        idx /= deg[i] + 1;
    }
    e
}
fn rang(deg: &[usize], e: &[usize]) -> usize {
    e.iter().zip(deg).fold(0, |a, (k, d)| a * (d + 1) + k)
}

/// Weighted order m = min Σ w_i α_i over the non-zero monomials; None if Φ = 0.
pub fn ordre(phi: &Poly<Rational>, w: &[usize]) -> Option<usize> {
    phi.c
        .iter()
        .enumerate()
        .filter(|(_, c)| c.cmp0() != std::cmp::Ordering::Equal)
        .map(|(i, _)| multi(&phi.deg, i).iter().zip(w).map(|(a, wi)| a * wi).sum())
        .min()
}

/// Build the chart (k, ±): exact substitution then division by s^m.
pub fn carte(phi: &Poly<Rational>, w: &[usize], k: usize, positif: bool, m: usize) -> Carte {
    let n = phi.nvars();
    let dmax: usize = phi
        .c
        .iter()
        .enumerate()
        .filter(|(_, c)| c.cmp0() != std::cmp::Ordering::Equal)
        .map(|(i, _)| multi(&phi.deg, i).iter().zip(w).map(|(a, wi)| a * wi).sum::<usize>())
        .max()
        .unwrap();
    let mut deg = vec![dmax - m];
    deg.extend((0..n).filter(|&i| i != k).map(|i| phi.deg[i]));
    let mut q = Poly::<Rational>::zeros(deg.clone());
    for (i, c) in phi.c.iter().enumerate() {
        if c.cmp0() == std::cmp::Ordering::Equal {
            continue;
        }
        let a = multi(&phi.deg, i);
        let ds: usize = a.iter().zip(w).map(|(ai, wi)| ai * wi).sum::<usize>() - m;
        let mut e = vec![ds];
        e.extend((0..n).filter(|&j| j != k).map(|j| a[j]));
        let signe = if !positif && a[k] % 2 == 1 { -1 } else { 1 };
        let j = rang(&deg, &e);
        q.c[j] += Rational::from(c * signe);
    }
    // P = Q(0, X): slice s⁰; R = Q − P
    let mut degp = deg.clone();
    degp[0] = 0;
    let mut p = Poly::<Rational>::zeros(degp.clone());
    let mut r = q.clone();
    for (i, c) in q.c.iter().enumerate() {
        let e = multi(&deg, i);
        if e[0] == 0 {
            p.c[rang(&degp, &e)] = c.clone();
            r.c[i] = Rational::new();
        }
    }
    Carte { k, positif, q, p, r }
}

fn neg(p: &Poly<Rational>) -> Poly<Rational> {
    Poly { deg: p.deg.clone(), c: p.c.iter().map(|x| Rational::from(-x)).collect() }
}

#[derive(Debug)]
pub struct RapportCarte {
    pub nom: String,
    pub issue: Issue,
    /// certified lower bound of P on the divisor (X ∈ [−1, 1]^{n−1})
    pub marge_principale: Rational,
    /// certified upper bound of |Q − P| on [0, s0] × [−1, 1]^{n−1}
    pub reste_max: Rational,
    /// marge_principale > reste_max: Q > 0 proved by the principal part alone
    pub arret: bool,
}

#[derive(Debug)]
pub struct Rapport {
    pub ordre: usize,
    pub cartes: Vec<RapportCarte>,
    /// every chart proved
    pub prouve: bool,
}

/// Relative certificate of Φ > 0 on the weighted neighbourhood {0 < ρ_w(x) ≤ s0} (THEORIE-RZ, REL-2).
pub fn certifier(
    phi: &Poly<Rational>,
    w: &[usize],
    s0: &Rational,
    prof: usize,
    prof_exact: usize,
) -> Result<Rapport, String> {
    let n = phi.nvars();
    if w.len() != n || w.contains(&0) {
        return Err("poids : un entier ≥ 1 par variable".into());
    }
    if s0.cmp0() != std::cmp::Ordering::Greater {
        return Err("s0 > 0 attendu".into());
    }
    let m = ordre(phi, w).ok_or("Φ = 0 : rien à certifier")?;
    let mut cartes = vec![];
    for k in 0..n {
        for positif in [true, false] {
            let c = carte(phi, w, k, positif, m);
            let mut b: Boite = vec![(Rational::new(), s0.clone())];
            b.extend((1..n).map(|_| (Rational::from(-1), Rational::from(1))));
            let (ri, re) = positif_auto(&c.q, &b, prof, prof_exact);
            let issue = re.map_or(ri.issue, |r| r.issue);
            // P has degree 0 in s: its lower bound on the whole box is the one on the divisor s = 0
            let marge = if n == 1 { c.p.c[0].clone() } else { borne_inf(&Prepare::new(&c.p), &b, prof) };
            let rmin = borne_inf(&Prepare::new(&c.r), &b, prof);
            let rmax = -borne_inf(&Prepare::new(&neg(&c.r)), &b, prof);
            let reste = if Rational::from(-&rmin) > rmax { -rmin } else { rmax };
            let arret = marge > reste;
            cartes.push(RapportCarte {
                nom: format!("x{}{}", k + 1, if positif { "+" } else { "-" }),
                issue,
                marge_principale: marge,
                reste_max: reste,
                arret,
            });
        }
    }
    let prouve = cartes.iter().all(|c| c.issue == Issue::Prouve || c.arret);
    Ok(Rapport { ordre: m, cartes, prouve })
}

/// Dense polynomial as JSON: {"deg": [d1, …, dn], "monomes": [[[e1, …, en], "p/q"], …]}.
pub fn poly_json(v: &Value) -> Result<Poly<Rational>, String> {
    let deg: Vec<usize> = v["deg"]
        .as_array()
        .ok_or("deg absent")?
        .iter()
        .map(|d| d.as_u64().map(|d| d as usize).ok_or("degré illisible"))
        .collect::<Result<_, _>>()?;
    let mut mon = vec![];
    for t in v["monomes"].as_array().ok_or("monomes absent")? {
        let e: Vec<usize> = t[0]
            .as_array()
            .ok_or("exposants")?
            .iter()
            .map(|k| k.as_u64().map(|k| k as usize).ok_or("exposant illisible"))
            .collect::<Result<_, _>>()?;
        if e.len() != deg.len() || e.iter().zip(&deg).any(|(a, d)| a > d) {
            return Err("exposant hors du degré déclaré".into());
        }
        mon.push((e, crate::api::q(&t[1])?));
    }
    Ok(Poly::depuis_monomes(deg, &mon))
}

pub fn rapport_json(r: &Rapport) -> Value {
    let issue = |i: &Issue| match i {
        Issue::Prouve => json!("prouve"),
        Issue::NonConclu => json!("non_conclu"),
        Issue::Faux { temoin } => json!({"faux": temoin.iter().map(|x| x.to_string()).collect::<Vec<_>>()}),
    };
    json!({
        "ordre": r.ordre,
        "prouve": r.prouve,
        "cartes": r.cartes.iter().map(|c| json!({"carte": c.nom, "issue": issue(&c.issue),
            "marge_principale": c.marge_principale.to_string(), "reste_max": c.reste_max.to_string(), "arret": c.arret})).collect::<Vec<_>>(),
        "conclusion": if r.prouve { "Φ(x) > 0 pour 0 < ρ_w(x) ≤ s0, et Φ ≥ (min des quotients)·ρ_w^ordre (THEORIE-RZ, REL-2)" } else { "non conclu" },
    })
}
