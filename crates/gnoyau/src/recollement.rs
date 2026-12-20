//! Graphe de Morse certifié hétérogène : recollement de certificats de zones (pistes/certificats-relatifs-g/
//! THEORIE-RZ.md, partie II, théorèmes MZ-1, MZ-2 et lemmes de raccord MZ-R1 à MZ-R3).
//!
//! Les zones (nœuds) portent des certificats de natures différentes, déjà jugés par leurs modules : mur local
//! (`degenere`), retour de Poincaré (`flot`, `retour`), Dulac (`dulac`), bloc isolant… Ce module ne refait aucun de ces
//! calculs. Il fait trois choses :
//! 1. le graphe des passages non exclus entre zones : composantes fortement connexes (`analyse::composantes`) ; une
//!    composante est triviale si c'est une seule zone sans boucle ; le total des bornes n'est rendu que si toutes les
//!    composantes sont triviales (MZ-2) ;
//! 2. les raccords, vérifiés en exact :
//!    - « section »    (MZ-R1) : des compteurs de zéros d'un même déplacement sur des morceaux d'une même section ;
//!                      couverture exacte, signes non nuls et concordants aux jonctions ;
//!    - « polygone »   (MZ-R2) : polygone simple sans contact (det(arête, V) de signe constant, Bernstein exact) ; il
//!                      exclut les passages dans un sens et aucune orbite périodique ne le traverse ;
//!    - « confinement » (MZ-R3) : j0 ≤ r_min e^{−2πC} et r_max e^{2πC} ≤ j1 (π et exp de `degenere`) ;
//! 3. un rapport : composantes, total ou « hors champ », hypothèses prises du module appelant (non vérifiées ici).
//! Écrit le 20 déc. 2026 par le fil « certificats relatifs et zones ». Énoncés : preuve IA, non relue.
use crate::bernstein::Prepare;
use crate::poly::{Boite, Poly};
use crate::verdict::{positif, Issue};
use rug::Rational;
use serde_json::{json, Value};
use std::cmp::Ordering;

#[derive(Clone, Debug)]
pub struct Zone {
    pub nom: String,
    pub sorte: String,
    /// borne certifiée du nombre d'orbites périodiques **contenues** dans la zone ; None = inconnue
    pub borne: Option<u64>,
}

#[derive(Debug)]
pub struct Composante {
    pub zones: Vec<usize>,
    pub triviale: bool,
}

/// Composantes fortement connexes du graphe des passages non exclus (arcs (i, j), boucles permises).
pub fn composantes(n: usize, arcs: &[(usize, usize)]) -> Vec<Composante> {
    let mut a = vec![vec![0usize; n]; n];
    for &(i, j) in arcs {
        a[i][j] += 1;
    }
    crate::analyse::composantes(&a)
        .into_iter()
        .map(|c| {
            let triviale = c.len() == 1 && a[c[0]][c[0]] == 0;
            Composante { zones: c, triviale }
        })
        .collect()
}

/// MZ-2 : total = Σ bornes si toutes les composantes sont triviales et toutes les bornes connues.
pub fn total(zones: &[Zone], comps: &[Composante]) -> Option<u64> {
    if comps.iter().all(|c| c.triviale) && zones.iter().all(|z| z.borne.is_some()) {
        Some(zones.iter().map(|z| z.borne.unwrap()).sum())
    } else {
        None
    }
}

// ---------- MZ-R1 : section ----------

#[derive(Clone, Debug)]
pub struct Segment {
    pub lo: Rational,
    pub hi: Rational,
    pub compte: u64,
    /// signe certifié du déplacement aux bouts (+1, −1 ; 0 = non certifié)
    pub signe_lo: i8,
    pub signe_hi: i8,
}

/// Rend Ok(total) si les segments couvrent exactement [a, b], bout à bout, avec des signes non nuls et égaux aux
/// jonctions (aucun zéro du déplacement n'y est donc compté deux fois ni oublié).
pub fn raccord_section(segs: &[Segment], a: &Rational, b: &Rational) -> Result<u64, String> {
    let mut s = segs.to_vec();
    s.sort_by(|x, y| x.lo.cmp(&y.lo));
    if s.is_empty() || s[0].lo != *a || s.last().unwrap().hi != *b {
        return Err("les segments ne couvrent pas exactement [a, b]".into());
    }
    for w in s.windows(2) {
        if w[0].hi != w[1].lo {
            return Err(format!("trou ou chevauchement en {} / {}", w[0].hi, w[1].lo));
        }
        if w[0].signe_hi == 0 || w[1].signe_lo == 0 {
            return Err(format!("signe non certifié à la jonction {}", w[0].hi));
        }
        if w[0].signe_hi != w[1].signe_lo {
            return Err(format!("signes contradictoires à la jonction {} : certificats incohérents", w[0].hi));
        }
    }
    if s.iter().any(|x| x.lo >= x.hi) {
        return Err("segment vide ou renversé".into());
    }
    Ok(s.iter().map(|x| x.compte).sum())
}

// ---------- MZ-R2 : polygone sans contact ----------

/// Polynôme creux en (x, y) : liste de ((i, j), coefficient).
pub type Creux2 = Vec<((usize, usize), Rational)>;

fn u_mul(a: &[Rational], b: &[Rational]) -> Vec<Rational> {
    let mut c = vec![Rational::new(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            c[i + j] += Rational::from(x * y);
        }
    }
    c
}
fn u_add(a: &mut Vec<Rational>, b: &[Rational], f: &Rational) {
    if a.len() < b.len() {
        a.resize(b.len(), Rational::new());
    }
    for (i, y) in b.iter().enumerate() {
        a[i] += Rational::from(y * f);
    }
}
fn u_pow(a: &[Rational], k: usize) -> Vec<Rational> {
    let mut r = vec![Rational::from(1)];
    for _ in 0..k {
        r = u_mul(&r, a);
    }
    r
}

/// p(γ(t)) en t, γ(t) = (x0 + t ex, y0 + t ey), coefficients exacts.
fn sur_arete(p: &Creux2, x0: &Rational, y0: &Rational, ex: &Rational, ey: &Rational) -> Vec<Rational> {
    let lx = [x0.clone(), ex.clone()];
    let ly = [y0.clone(), ey.clone()];
    let mut s = vec![Rational::new()];
    for ((i, j), c) in p {
        u_add(&mut s, &u_mul(&u_pow(&lx, *i), &u_pow(&ly, *j)), c);
    }
    s
}

fn orient(a: &(Rational, Rational), b: &(Rational, Rational), c: &(Rational, Rational)) -> Ordering {
    let v = Rational::from(&b.0 - &a.0) * Rational::from(&c.1 - &a.1)
        - Rational::from(&b.1 - &a.1) * Rational::from(&c.0 - &a.0);
    v.cmp0()
}
fn sur_segment(a: &(Rational, Rational), b: &(Rational, Rational), c: &(Rational, Rational)) -> bool {
    let (x0, x1) = if a.0 <= b.0 { (&a.0, &b.0) } else { (&b.0, &a.0) };
    let (y0, y1) = if a.1 <= b.1 { (&a.1, &b.1) } else { (&b.1, &a.1) };
    *x0 <= c.0 && c.0 <= *x1 && *y0 <= c.1 && c.1 <= *y1
}
fn se_coupent(
    p1: &(Rational, Rational),
    p2: &(Rational, Rational),
    q1: &(Rational, Rational),
    q2: &(Rational, Rational),
) -> bool {
    let (d1, d2, d3, d4) = (orient(q1, q2, p1), orient(q1, q2, p2), orient(p1, p2, q1), orient(p1, p2, q2));
    if d1 != d2
        && d3 != d4
        && d1 != Ordering::Equal
        && d2 != Ordering::Equal
        && d3 != Ordering::Equal
        && d4 != Ordering::Equal
    {
        return true;
    }
    (d1 == Ordering::Equal && sur_segment(q1, q2, p1))
        || (d2 == Ordering::Equal && sur_segment(q1, q2, p2))
        || (d3 == Ordering::Equal && sur_segment(p1, p2, q1))
        || (d4 == Ordering::Equal && sur_segment(p1, p2, q2))
}

/// Polygone simple (arêtes non adjacentes disjointes, arêtes adjacentes non repliées), au moins 3 sommets.
pub fn polygone_simple(s: &[(Rational, Rational)]) -> bool {
    let n = s.len();
    if n < 3 {
        return false;
    }
    for i in 0..n {
        let (a, b) = (&s[i], &s[(i + 1) % n]);
        if a == b {
            return false;
        }
        // arête suivante non repliée sur celle-ci
        let c = &s[(i + 2) % n];
        if orient(a, b, c) == Ordering::Equal && !(sur_segment(a, c, b)) {
            return false;
        }
        for j in i + 1..n {
            if j == i || (j + 1) % n == i || (i + 1) % n == j {
                continue;
            }
            if se_coupent(a, b, &s[j], &s[(j + 1) % n]) {
                return false;
            }
        }
    }
    true
}

#[derive(Debug, PartialEq)]
pub enum Sens {
    Entrant,
    Sortant,
}

/// MZ-R2 : le champ V = (P, Q) traverse le polygone simple dans un seul sens, sommets compris.
/// Pour chaque arête e de a à b, f(t) = det(e, V(a + t e)) = e_x Q − e_y P doit garder un signe strict sur [0, 1]
/// (juge de Bernstein exact). Polygone parcouru dans le sens direct (aire > 0) : f > 0 partout ⇔ entrant.
pub fn polygone_transverse(
    p: &Creux2,
    q: &Creux2,
    s: &[(Rational, Rational)],
    prof: usize,
    prof_exact: usize,
) -> Result<Sens, String> {
    if !polygone_simple(s) {
        return Err("polygone non simple".into());
    }
    let n = s.len();
    let mut aire = Rational::new();
    for i in 0..n {
        let (a, b) = (&s[i], &s[(i + 1) % n]);
        aire += Rational::from(&a.0 * &b.1) - Rational::from(&b.0 * &a.1);
    }
    let direct = aire.cmp0() == Ordering::Greater;
    let mut signe: Option<bool> = None;
    for i in 0..n {
        let (a, b) = (&s[i], &s[(i + 1) % n]);
        let (ex, ey) = (Rational::from(&b.0 - &a.0), Rational::from(&b.1 - &a.1));
        let mut f = vec![Rational::new()];
        u_add(&mut f, &sur_arete(q, &a.0, &a.1, &ex, &ey), &ex);
        u_add(&mut f, &sur_arete(p, &a.0, &a.1, &ex, &ey), &Rational::from(-&ey));
        let poly = Poly { deg: vec![f.len() - 1], c: f.clone() };
        let negp = Poly { deg: vec![f.len() - 1], c: f.iter().map(|x| Rational::from(-x)).collect() };
        let b01: Boite = vec![(Rational::new(), Rational::from(1))];
        // une seule variable : juge exact direct (en intervalles seuls, une arête de contact se subdiviserait jusqu'à
        // la profondeur maximale sans jamais conclure ; l'exact rend « faux » au premier sommet de mauvais signe)
        let _ = prof_exact;
        let ok = |pp: &Poly<Rational>| positif(&Prepare::<Rational>::new(pp), &b01, prof).issue == Issue::Prouve;
        let s_arete = if ok(&poly) {
            true
        } else if ok(&negp) {
            false
        } else {
            return Err(format!("arête {i} : contact du champ (signe de det(e, V) non constant ou non prouvé)"));
        };
        if signe.is_some_and(|x| x != s_arete) {
            return Err(format!("arête {i} : sens de traversée différent des arêtes précédentes"));
        }
        signe = Some(s_arete);
    }
    let gauche = signe.unwrap();
    Ok(if gauche == direct { Sens::Entrant } else { Sens::Sortant })
}

// ---------- MZ-R3 : confinement ----------

/// Contrôle exact de j0 ≤ r_min · e^{−2πC} et r_max · e^{2πC} ≤ j1 (C ≥ 0).
pub fn raccord_confinement(
    c: &Rational,
    r_min: &Rational,
    r_max: &Rational,
    j0: &Rational,
    j1: &Rational,
) -> Result<(), String> {
    if c.cmp0() == Ordering::Less {
        return Err("C ≥ 0 attendu".into());
    }
    let (pi, err) = crate::degenere::pi_rationnel();
    let x = Rational::from(2) * Rational::from(&pi + &err) * c;
    let e = crate::degenere::exp_majorant(&x); // e ≥ e^{2πC}
    let bas = Rational::from(r_min / &e); // ≤ r_min e^{−2πC}
    let haut = Rational::from(r_max * &e); // ≥ r_max e^{2πC}
    if *j0 > bas {
        return Err(format!("j0 = {j0} dépasse r_min·e^(−2πC) ≥ {}", bas.to_f64()));
    }
    if haut > *j1 {
        return Err(format!("r_max·e^(2πC) ≤ {} dépasse j1 = {j1}", haut.to_f64()));
    }
    Ok(())
}

// ---------- entrée JSON (commande « recollement ») ----------

fn q(v: &Value) -> Result<Rational, String> {
    crate::api::q(v)
}
fn creux2(v: &Value) -> Result<Creux2, String> {
    v.as_array()
        .ok_or("polynôme (x, y) attendu")?
        .iter()
        .map(|t| {
            let e = t[0].as_array().ok_or("exposants")?;
            Ok(((e[0].as_u64().ok_or("exposant")? as usize, e[1].as_u64().ok_or("exposant")? as usize), q(&t[1])?))
        })
        .collect()
}
fn signe(v: &Value) -> i8 {
    v.as_i64().map_or(0, |x| x.signum() as i8)
}

pub fn appeler_json(d: &Value, prof: usize, prof_exact: usize) -> Result<Value, String> {
    let zones: Vec<Zone> = d["zones"]
        .as_array()
        .ok_or("zones absent")?
        .iter()
        .map(|z| Zone {
            nom: z["nom"].as_str().unwrap_or("?").to_string(),
            sorte: z["sorte"].as_str().unwrap_or("?").to_string(),
            borne: z["borne"].as_u64(),
        })
        .collect();
    let n = zones.len();
    let arcs: Vec<(usize, usize)> = d["arcs"].as_array().map_or(Ok(vec![]), |a| {
        a.iter()
            .map(|x| {
                let (i, j) = (x[0].as_u64().ok_or("arc")? as usize, x[1].as_u64().ok_or("arc")? as usize);
                if i >= n || j >= n {
                    Err("arc hors limites".to_string())
                } else {
                    Ok((i, j))
                }
            })
            .collect::<Result<Vec<_>, String>>()
    })?;
    let comps = composantes(n, &arcs);
    let tot = total(&zones, &comps);
    let mut raccords = vec![];
    for r in d["raccords"].as_array().map_or(&vec![], |a| a) {
        let sorte = r["sorte"].as_str().unwrap_or("?");
        let res: Result<Value, String> = match sorte {
            "section" => (|| {
                let segs: Vec<Segment> = r["segments"]
                    .as_array()
                    .ok_or("segments")?
                    .iter()
                    .map(|s| {
                        Ok(Segment {
                            lo: q(&s["lo"])?,
                            hi: q(&s["hi"])?,
                            compte: s["compte"].as_u64().ok_or("compte")?,
                            signe_lo: signe(&s["signe_lo"]),
                            signe_hi: signe(&s["signe_hi"]),
                        })
                    })
                    .collect::<Result<_, String>>()?;
                let c = r["couvre"].as_array().ok_or("couvre")?;
                raccord_section(&segs, &q(&c[0])?, &q(&c[1])?).map(|t| json!({"compte_total": t}))
            })(),
            "polygone" => (|| {
                let p = creux2(&r["champ"]["P"])?;
                let qq = creux2(&r["champ"]["Q"])?;
                let s: Vec<(Rational, Rational)> = r["sommets"]
                    .as_array()
                    .ok_or("sommets")?
                    .iter()
                    .map(|v| Ok((q(&v[0])?, q(&v[1])?)))
                    .collect::<Result<_, String>>()?;
                polygone_transverse(&p, &qq, &s, prof, prof_exact)
                    .map(|x| json!({"sens": if x == Sens::Entrant { "entrant" } else { "sortant" }}))
            })(),
            "confinement" => (|| {
                let seg = r["segment"].as_array().ok_or("segment")?;
                raccord_confinement(&q(&r["c"])?, &q(&r["r_min"])?, &q(&r["r_max"])?, &q(&seg[0])?, &q(&seg[1])?)
                    .map(|_| json!({}))
            })(),
            s => Err(format!("raccord inconnu « {s} »")),
        };
        raccords.push(match res {
            Ok(mut v) => {
                v["sorte"] = json!(sorte);
                v["issue"] = json!("prouve");
                v
            }
            Err(e) => json!({"sorte": sorte, "issue": "refus", "raison": e}),
        });
    }
    let raccords_ok = raccords.iter().all(|r| r["issue"] == "prouve");
    Ok(json!({
        "composantes": comps.iter().map(|c| json!({"zones": c.zones.iter().map(|&i| zones[i].nom.clone()).collect::<Vec<_>>(), "triviale": c.triviale})).collect::<Vec<_>>(),
        "total": if raccords_ok { tot } else { None },
        "hors_champ": comps.iter().filter(|c| !c.triviale).map(|c| c.zones.iter().map(|&i| zones[i].nom.clone()).collect::<Vec<_>>())
            .chain(zones.iter().filter(|z| z.borne.is_none()).map(|z| vec![z.nom.clone()])).collect::<Vec<_>>(),
        "raccords": raccords,
        "hypotheses_appelant": ["(H-U) aucune orbite entière dans le transit (certificat du module appelant)",
                                "chaque borne de zone compte les orbites périodiques contenues dans la zone (lemme d'attribution)",
                                "chaque arc absent est exclu par un certificat (théorème M, polygone MZ-R2, …)"],
        "enonce": "THEORIE-RZ, MZ-2 : toute orbite périodique de Z est contenue dans une zone d'une composante triviale ; total = Σ bornes",
    }))
}
