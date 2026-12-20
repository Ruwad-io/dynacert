//! tranche_u: G-theory slice with u exit directions (THEORIE-U §1, §6).
//! Moved from an earlier crate (gu, 2026-12-19), which became a thin wrapper.
//! Variables (t, z_1, …, z_m) on P = [0, 1] × [−1, 1]^m. z_1 … z_u exit, z_{u+1} … z_m enter.
//! - (D) det DΦ > 0 on P;  (T) Δ_0 > 0 on P;
//! - (U) for 1 ≤ j ≤ u: ±Δ_j > 0 on {z_j = ±1};  (S) for u < j ≤ m: ∓Δ_j > 0 on {z_j = ±1};
//! - (test 6, optional) Δ_0 − c · det DΦ > 0 on P.
//! The polynomials come from `gnoyau::tranche::Tranche::polynomes` (exact recomputation from V, γ, E, a).
//! For u = 1, `verifier_u` runs exactly the same tests as `gnoyau::tranche::verifier`.
use crate::algebre as al;
use crate::bernstein::Prepare;
use crate::poly::Boite;
use crate::tranche::Tranche;
use crate::verdict::{positif, positif_auto, Issue};
use rug::Rational;

/// Environment variable GU_EXACT=1: everything in exact rationals.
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
        // everything in exact rationals, no intervals (prof_exact ignored)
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

/// Tests 1 to 4 (and 6) with u exit directions z_1 … z_u.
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

/// Round faces by blocks (THEORIE-U §6): block U = z_1..z_u, block S = z_{u+1}..z_m, Euclidean balls.
/// Tests on the whole box P = [0,1] × [−1,1]^m (which contains [0,1] × B_U × B_S):
/// - D, T as usual;
/// - FU: Σ_{j≤u} z_j Δ_j + σ_U (1 − |z_U|²) > 0  (so d|z_U|²/dt > 0 on |z_U| = 1: exit);
/// - FS: −Σ_{j>u} z_j Δ_j + σ_S (1 − |z_S|²) > 0 (so d|z_S|²/dt < 0 on |z_S| = 1: entry).
/// σ_U, σ_S arbitrary rationals (S-procedure multipliers, constant): the term vanishes on the sphere.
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
