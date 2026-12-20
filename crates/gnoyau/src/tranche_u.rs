//! tranche_u : tranche de la théorie G à u directions de sortie (pistes/instables-multiples/THEORIE-U.md §1, §6).
//! Versé depuis la crate gu du fil instables-multiples (19 déc. 2026) ; gu devient une façade.
//! Variables (t, z_1, …, z_m) sur P = [0, 1] × [−1, 1]^m. z_1 … z_u sortent, z_{u+1} … z_m entrent.
//! - (D) det DΦ > 0 sur P ;  (T) Δ_0 > 0 sur P ;
//! - (U) pour 1 ≤ j ≤ u : ±Δ_j > 0 sur {z_j = ±1} ;  (S) pour u < j ≤ m : ∓Δ_j > 0 sur {z_j = ±1} ;
//! - (test 6, facultatif) Δ_0 − c · det DΦ > 0 sur P.
//! Les polynômes viennent de `gnoyau::tranche::Tranche::polynomes` (recalcul exact à partir de V, γ, E, a).
//! Pour u = 1, `verifier_u` fait exactement les mêmes tests que `gnoyau::tranche::verifier`.
use crate::algebre as al;
use crate::bernstein::Prepare;
use crate::poly::Boite;
use crate::tranche::Tranche;
use crate::verdict::{positif, positif_auto, Issue};
use rug::Rational;

/// Variable d'environnement GU_EXACT=1 : tout en rationnels exacts.
fn exact_seul() -> bool {
    std::env::var("GU_EXACT").is_ok_and(|v| v == "1")
}

#[derive(Debug)]
pub struct Resultat {
    pub nom: String,
    pub issue: Issue,
    pub cellules_intervalles: usize,
    pub cellules_exactes: usize,
}

fn boite_p(nv: usize) -> Boite {
    let mut b = vec![(Rational::new(), Rational::from(1))];
    for _ in 1..nv {
        b.push((Rational::from(-1), Rational::from(1)));
    }
    b
}

fn test(nom: String, p: &al::P, b: &Boite, prof: usize, prof_exact: usize) -> Resultat {
    let p = al::compacte(p);
    if exact_seul() {
        // tout en rationnels exacts, sans intervalles (prof_exact ignoré)
        let pq: Prepare<Rational> = Prepare::new(&p);
        let r = positif(&pq, b, prof);
        return Resultat { nom, issue: r.issue, cellules_intervalles: 0, cellules_exactes: r.cellules_testees };
    }
    let (ri, re) = positif_auto(&p, b, prof, prof_exact);
    let (issue, ce) = match re {
        None => (ri.issue, 0),
        Some(r) => (r.issue, r.cellules_testees),
    };
    Resultat { nom, issue, cellules_intervalles: ri.cellules_testees, cellules_exactes: ce }
}

/// Tests 1 à 4 (et 6) avec u directions de sortie z_1 … z_u.
pub fn verifier_u(tr: &Tranche, u: usize, prof: usize, prof_exact: usize) -> Vec<Resultat> {
    assert!(u >= 1 && u <= tr.m());
    let pol = tr.polynomes();
    let nv = tr.n;
    let b = boite_p(nv);
    let mut out = vec![
        test("D".into(), &pol.det_dphi, &b, prof, prof_exact),
        test("T".into(), &pol.delta[0], &b, prof, prof_exact),
    ];
    for j in 1..nv {
        for s in [1i64, -1] {
            let mut bf = b.clone();
            bf.remove(j);
            let p = al::fixe(&pol.delta[j], j, &Rational::from(s));
            let sortie = j <= u;
            let signe = if sortie { s } else { -s };
            let p = al::echelle(&p, &Rational::from(signe));
            let nom = format!("{}{}{}", if sortie { "U" } else { "S" }, j, if s > 0 { "+" } else { "-" });
            out.push(test(nom, &p, &bf, prof, prof_exact));
        }
    }
    if let Some(c) = &tr.c_min {
        let p = al::difference(&pol.delta[0], &al::echelle(&pol.det_dphi, c));
        out.push(test("W_t>=c".into(), &p, &b, prof, prof_exact));
    }
    out
}

pub fn tout_prouve(r: &[Resultat]) -> bool {
    r.iter().all(|x| x.issue == Issue::Prouve)
}

/// Faces rondes par blocs (THEORIE-U §6) : bloc U = z_1..z_u, bloc S = z_{u+1}..z_m, boules euclidiennes.
/// Tests sur la boîte entière P = [0,1] × [−1,1]^m (qui contient [0,1] × B_U × B_S) :
/// - D, T comme d'habitude ;
/// - FU : Σ_{j≤u} z_j Δ_j + σ_U (1 − |z_U|²) > 0  (donc d|z_U|²/dt > 0 sur |z_U| = 1 : sortie) ;
/// - FS : −Σ_{j>u} z_j Δ_j + σ_S (1 − |z_S|²) > 0 (donc d|z_S|²/dt < 0 sur |z_S| = 1 : entrée).
/// σ_U, σ_S rationnels quelconques (multiplicateurs de la S-procédure, constants) : le terme s'annule sur la sphère.
pub fn verifier_rond(
    tr: &Tranche,
    u: usize,
    sig_u: &Rational,
    sig_s: &Rational,
    prof: usize,
    prof_exact: usize,
) -> Vec<Resultat> {
    let pol = tr.polynomes();
    let nv = tr.n;
    let m = tr.m();
    assert!(u >= 1 && u < m);
    let b = boite_p(nv);
    let un = al::constante(nv, Rational::from(1));
    let bloc = |lo: usize, hi: usize, signe: i64, sig: &Rational| -> al::P {
        let mut s = al::constante(nv, Rational::new());
        let mut r2 = al::constante(nv, Rational::new());
        for j in lo..=hi {
            let zj = al::variable(nv, j);
            s = al::somme(&s, &al::produit(&zj, &pol.delta[j]));
            r2 = al::somme(&r2, &al::produit(&zj, &zj));
        }
        al::somme(&al::echelle(&s, &Rational::from(signe)), &al::echelle(&al::difference(&un, &r2), sig))
    };
    let fu = bloc(1, u, 1, sig_u);
    let fs = bloc(u + 1, m, -1, sig_s);
    vec![
        test("D".into(), &pol.det_dphi, &b, prof, prof_exact),
        test("T".into(), &pol.delta[0], &b, prof, prof_exact),
        test("FU".into(), &fu, &b, prof, prof_exact),
        test("FS".into(), &fs, &b, prof, prof_exact),
    ]
}
