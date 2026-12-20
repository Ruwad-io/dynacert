//! Certificat relatif par éclatement quasi-homogène (pistes/certificats-relatifs-g/THEORIE-RZ.md, partie I,
//! théorème REL-1 et proposition REL-2).
//!
//! Problème : près d'un point dégénéré (ici l'origine), Φ s'annule ; aucune borne **absolue** Φ ≥ e > 0 n'existe, et
//! un juge à erreur absolue e échoue sur tout un voisinage. Remède : éclater, puis diviser exactement.
//! Trois étapes, toutes exactes (aucun flottant) :
//! 1. Substitution pondérée, carte (k, ±) : x_k = ±s^{w_k}, x_i = s^{w_i} X_i (i ≠ k), s ∈ [0, s0], |X_i| ≤ 1.
//!    s reste **une seule** variable (relâcher s² en un paramètre libre casse les annulations : échec de
//!    degenerescences-g/code/eclate63.py).
//! 2. Division par s^m, m = plus petit degré pondéré Σ w_i α_i des monômes de Φ (le même dans toutes les cartes).
//! 3. Juge de Bernstein (`verdict::positif_auto`) sur le quotient Q = Φ / s^m.
//! Si Q > 0 sur toutes les cartes : Φ(x) ≥ q_min · ρ_w(x)^m pour 0 < ρ_w(x) ≤ s0, où ρ_w(x) = max_k |x_k|^{1/w_k}.
//!
//! Critère d'arrêt (demande du fil « renormalisation ») : P(X) = Q(0, X) est la partie principale quasi-homogène, lue
//! sur le diviseur exceptionnel s = 0. Si un minorant certifié de P dépasse un majorant certifié de |Q − P| sur la
//! carte, Q > 0 est prouvé par la partie principale seule (« arret » = vrai) : inutile d'éclater plus.
//! Écrit le 20 déc. 2026 par le fil « certificats relatifs et zones ». Énoncés : preuve IA, non relue.
use crate::bernstein::{borne_inf, Prepare};
use crate::poly::{Boite, Poly};
use crate::verdict::{positif_auto, Issue};
use rug::Rational;
use serde_json::{json, Value};

/// Carte (k, signe) de l'éclatement : variables (s, X_i pour i ≠ k).
#[derive(Clone, Debug)]
pub struct Carte {
    pub k: usize,
    pub positif: bool,
    /// quotient Q(s, X) = Φ / s^m dans cette carte
    pub q: Poly<Rational>,
    /// partie principale P(X) = Q(0, X) (polynôme en les X seuls ; constante si n = 1)
    pub p: Poly<Rational>,
    /// reste R = Q − P (termes de degré ≥ 1 en s)
    pub r: Poly<Rational>,
}

/// Indices multi → rangement de `Poly` (dernière variable la plus rapide).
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

/// Ordre pondéré m = min Σ w_i α_i sur les monômes non nuls ; None si Φ = 0.
pub fn ordre(phi: &Poly<Rational>, w: &[usize]) -> Option<usize> {
    phi.c
        .iter()
        .enumerate()
        .filter(|(_, c)| c.cmp0() != std::cmp::Ordering::Equal)
        .map(|(i, _)| multi(&phi.deg, i).iter().zip(w).map(|(a, wi)| a * wi).sum())
        .min()
}

/// Construit la carte (k, ±) : substitution exacte puis division par s^m.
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
    // P = Q(0, X) : tranche s⁰ ; R = Q − P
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
    /// minorant certifié de P sur le diviseur (X ∈ [−1, 1]^{n−1})
    pub marge_principale: Rational,
    /// majorant certifié de |Q − P| sur [0, s0] × [−1, 1]^{n−1}
    pub reste_max: Rational,
    /// marge_principale > reste_max : Q > 0 prouvé par la partie principale seule
    pub arret: bool,
}

#[derive(Debug)]
pub struct Rapport {
    pub ordre: usize,
    pub cartes: Vec<RapportCarte>,
    /// toutes les cartes prouvées
    pub prouve: bool,
}

/// Certificat relatif de Φ > 0 sur le voisinage pondéré {0 < ρ_w(x) ≤ s0} (THEORIE-RZ, REL-2).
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
            // P a le degré 0 en s : son minorant sur la boîte entière est celui sur le diviseur s = 0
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

/// Polynôme dense en JSON : {"deg": [d1, …, dn], "monomes": [[[e1, …, en], "p/q"], …]}.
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
