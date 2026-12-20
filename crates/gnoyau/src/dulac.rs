//! Dulac–Cherkas paramétré : non-existence et borne supérieure du nombre de cycles limites, pour **tout** un pavé de
//! paramètres, avec une fonction V qui dépend elle-même des paramètres.
//!
//! Ajouté le 19 déc. 2026 par le fil « Doter G de bornes supérieures pour Hilbert 16 » (pistes/hilbert16-borne-sup).
//! Prolonge `pistes/5b-H2-explicite/dulac-cherkas/code/dcexact.py` (V fixe par boîte) : ici V(x, y; q) est un polynôme
//! en (x, y) dont les coefficients sont des polynômes en q = (q_1, …, q_m). Le champ X(x, y; q) est quelconque
//! (degré quelconque en x, y ; coefficients polynomiaux en q).
//!
//! Énoncé vérifié. Soit M(x, y; q) = ⟨∇V, X⟩ + κ V div X, κ ≠ 0 rationnel fixe. Le vérificateur prouve
//!   M(x, y; q) > 0 pour tout (x, y) ∈ Ω et tout q du pavé Π,
//! où Ω est le plan entier (carré central [−R0, R0]² et quatre cartes à l'infini, bord à l'infini compris : la forme
//! de plus haut degré de M est > 0 dans toutes les directions) ou le plan privé d'un carré ouvert |x|, |y| < ρ.
//! Théorème de Cherkas (5b THEORIE.md th. 1–3) appliqué pour chaque q : les cycles du nid de 0 qui évitent le trou
//! sont hyperboliques et en nombre ≤ ζ(V(·; q), θ) (+1 avec trou). La borne ζ est rendue **uniforme en q** par la
//! règle de Descartes : si chaque coefficient c_k(q) de r ↦ V(r0 + r·d; q) a un signe strict constant sur Π (ou est
//! identiquement nul), le nombre de changements de signe majore le nombre de zéros sur ]r0, ∞[ pour tout q ∈ Π.
//!
//! Cartes (u = s ∈ [0, 1], v = 2t − 1 ∈ [−1, 1]) :
//!   rectangle [x0, x1] × [y0, y1] : x = x0 + (x1 − x0) s, y = y0 + (y1 − y0) t ;
//!   à l'infini (axe x, signe σ) : x = σ R0 / u, y = R0 v / u, N = u^D M ; couvre {σx ≥ R0, |y| ≤ |x|} ;
//!   à l'infini (axe y, signe σ) : y = σ R0 / u, x = R0 v / u.
//! N > 0 sur [0, 1] × [−1, 1] (u = 0 compris) ⇔ M > 0 sur la région et forme dominante > 0.
//! Positivité : `verdict::positif_auto` (Bernstein tensoriel en (s, t, q), intervalles puis exact cellule par cellule).
use crate::poly::{Boite, Poly};
use crate::verdict::{positif_auto, Issue};
use rug::Rational;
use std::collections::BTreeMap;

/// Polynôme en (x, y) à coefficients polynomiaux en q : monôme (i, j, e) ↦ coefficient de x^i y^j q^e.
#[derive(Clone, Debug, Default)]
pub struct PolyXQ {
    pub m: usize,
    pub t: BTreeMap<(usize, usize, Vec<usize>), Rational>,
}

impl PolyXQ {
    pub fn new(m: usize) -> Self {
        PolyXQ { m, t: BTreeMap::new() }
    }
    /// Coefficient affine en q : c = [c0, c1, …, cm] ↦ c0 + Σ c_j q_j.
    pub fn depuis_affine(m: usize, mon: &[((usize, usize), Vec<Rational>)]) -> Self {
        let mut p = PolyXQ::new(m);
        for ((i, j), c) in mon {
            assert!(c.len() <= m + 1, "coefficient affine trop long");
            for (k, ck) in c.iter().enumerate() {
                let mut e = vec![0; m];
                if k > 0 {
                    e[k - 1] = 1;
                }
                p.ajoute((*i, *j, e), ck.clone());
            }
        }
        p
    }
    fn ajoute(&mut self, k: (usize, usize, Vec<usize>), c: Rational) {
        if c == 0 {
            return;
        }
        let ent = self.t.entry(k.clone()).or_default();
        *ent += c;
        if *ent == 0 {
            self.t.remove(&k);
        }
    }
    pub fn plus(&self, o: &PolyXQ) -> PolyXQ {
        let mut r = self.clone();
        for (k, c) in &o.t {
            r.ajoute(k.clone(), c.clone());
        }
        r
    }
    pub fn fois_q(&self, c: &Rational) -> PolyXQ {
        let mut r = PolyXQ::new(self.m);
        for (k, v) in &self.t {
            r.ajoute(k.clone(), Rational::from(v * c));
        }
        r
    }
    pub fn fois(&self, o: &PolyXQ) -> PolyXQ {
        let mut r = PolyXQ::new(self.m);
        for ((i, j, e), a) in &self.t {
            for ((k, l, f), b) in &o.t {
                let g: Vec<usize> = e.iter().zip(f).map(|(x, y)| x + y).collect();
                r.ajoute((i + k, j + l, g), Rational::from(a * b));
            }
        }
        r
    }
    pub fn derive(&self, var: usize) -> PolyXQ {
        let mut r = PolyXQ::new(self.m);
        for ((i, j, e), c) in &self.t {
            if var == 0 && *i > 0 {
                r.ajoute((i - 1, *j, e.clone()), Rational::from(c * (*i as u32)));
            }
            if var == 1 && *j > 0 {
                r.ajoute((*i, j - 1, e.clone()), Rational::from(c * (*j as u32)));
            }
        }
        r
    }
    pub fn degre_xy(&self) -> usize {
        self.t.keys().map(|(i, j, _)| i + j).max().unwrap_or(0)
    }
    pub fn degres_q(&self) -> Vec<usize> {
        let mut d = vec![0; self.m];
        for (_, _, e) in self.t.keys() {
            for (a, b) in d.iter_mut().zip(e) {
                *a = (*a).max(*b);
            }
        }
        d
    }
}

/// M = ⟨∇V, X⟩ + κ V div X.
pub fn cherkas(p: &PolyXQ, q: &PolyXQ, v: &PolyXQ, kappa: &Rational) -> PolyXQ {
    let div = p.derive(0).plus(&q.derive(1));
    v.derive(0).fois(p).plus(&v.derive(1).fois(q)).plus(&v.fois(&div).fois_q(kappa))
}

#[derive(Clone, Debug)]
pub enum Carte {
    Rect { x0: Rational, x1: Rational, y0: Rational, y1: Rational },
    Infini { axe_x: bool, signe: i32, r0: Rational },
}

/// Puissances 0..=n de (a + b s), coefficients en s.
fn puissances(a: &Rational, b: &Rational, n: usize) -> Vec<Vec<Rational>> {
    let mut out = vec![vec![Rational::from(1)]];
    for _ in 0..n {
        let prev = out.last().unwrap();
        let mut nx = vec![Rational::new(); prev.len() + 1];
        for (k, c) in prev.iter().enumerate() {
            nx[k] += Rational::from(c * a);
            nx[k + 1] += Rational::from(c * b);
        }
        out.push(nx);
    }
    out
}

/// Polynôme tensoriel en (s, t, q_1, …, q_m) de degrés (dd, dd, dq…) représentant M sur la carte.
pub fn sur_carte(mpoly: &PolyXQ, dd: usize, carte: &Carte) -> Poly<Rational> {
    let dq = mpoly.degres_q();
    let mut deg = vec![dd, dd];
    deg.extend(dq.iter().cloned());
    let mut mon: Vec<(Vec<usize>, Rational)> = vec![];
    match carte {
        Carte::Rect { x0, x1, y0, y1 } => {
            let px = puissances(x0, &Rational::from(x1 - x0), dd);
            let py = puissances(y0, &Rational::from(y1 - y0), dd);
            for ((i, j, e), c) in &mpoly.t {
                for (a, ca) in px[*i].iter().enumerate() {
                    if *ca == 0 {
                        continue;
                    }
                    for (b, cb) in py[*j].iter().enumerate() {
                        if *cb == 0 {
                            continue;
                        }
                        let mut ex = vec![a, b];
                        ex.extend(e.iter().cloned());
                        mon.push((ex, Rational::from(c * ca) * cb));
                    }
                }
            }
        }
        Carte::Infini { axe_x, signe, r0 } => {
            // v = 2t − 1
            let pv = puissances(&Rational::from(-1), &Rational::from(2), dd);
            for ((i, j, e), c) in &mpoly.t {
                let (e_inf, e_v) = if *axe_x { (*i, *j) } else { (*j, *i) };
                let mut coef = c.clone();
                for _ in 0..(i + j) {
                    coef *= r0;
                }
                if *signe < 0 && e_inf % 2 == 1 {
                    coef = -coef;
                }
                let eu = dd - i - j;
                for (b, cb) in pv[e_v].iter().enumerate() {
                    if *cb == 0 {
                        continue;
                    }
                    let mut ex = vec![eu, b];
                    ex.extend(e.iter().cloned());
                    mon.push((ex, Rational::from(&coef * cb)));
                }
            }
        }
    }
    Poly::depuis_monomes(deg, &mon)
}

/// Cartes du plan entier (trou = None) ou du plan privé du carré ouvert |x|, |y| < ρ (trou = Some(ρ), ρ < R0).
pub fn cartes_plan(r0: &Rational, trou: Option<&Rational>) -> Vec<(String, Carte)> {
    let mut v = vec![];
    let m = Rational::from(-r0);
    match trou {
        None => v.push(("centre".into(), Carte::Rect { x0: m.clone(), x1: r0.clone(), y0: m.clone(), y1: r0.clone() })),
        Some(rho) => {
            let mr = Rational::from(-rho);
            v.push(("bande_g".into(), Carte::Rect { x0: m.clone(), x1: mr.clone(), y0: m.clone(), y1: r0.clone() }));
            v.push(("bande_d".into(), Carte::Rect { x0: rho.clone(), x1: r0.clone(), y0: m.clone(), y1: r0.clone() }));
            v.push(("bande_b".into(), Carte::Rect { x0: mr.clone(), x1: rho.clone(), y0: m.clone(), y1: mr.clone() }));
            v.push((
                "bande_h".into(),
                Carte::Rect { x0: mr.clone(), x1: rho.clone(), y0: rho.clone(), y1: r0.clone() },
            ));
        }
    }
    for (nom, ax, sg) in [("inf_x+", true, 1), ("inf_x-", true, -1), ("inf_y+", false, 1), ("inf_y-", false, -1)] {
        v.push((nom.into(), Carte::Infini { axe_x: ax, signe: sg, r0: r0.clone() }));
    }
    v
}

#[derive(Debug)]
pub struct RapportCarte {
    pub nom: String,
    pub issue: Issue,
    pub cellules: usize,
}

/// Voie rapide quand M est affine en q (V indépendant de q) : M = M_c + Σ (q_j − c_j) M_j, et sur une cellule
/// en (s, t) les coefficients de Bernstein vérifient b(M_q) ≥ b(M_c) − Σ r_j |b(M_j)| (c_j centre, r_j demi-largeur).
/// Seules s et t sont coupées (même test que 5b `dcexact.certify_arrays`). Témoin de « faux » : en un coin de cellule,
/// M_c − Σ r_j |M_j| est exactement min_q M (atteint en un sommet du pavé). Rationnels exacts.
fn verifier_affine(mpoly: &PolyXQ, dd: usize, pave: &Boite, carte: &Carte, prof: usize) -> (Issue, usize) {
    use crate::bernstein::Prepare;
    let m = mpoly.m;
    let centre: Vec<Rational> = pave.iter().map(|(a, b)| Rational::from(a + b) / 2u32).collect();
    let rayon: Vec<Rational> = pave.iter().map(|(a, b)| Rational::from(b - a) / 2u32).collect();
    // morceaux : M_c (en q = centre) et M_j
    let mut mc = PolyXQ::new(0);
    let mut mj = vec![PolyXQ::new(0); m];
    for ((i, j, e), c) in &mpoly.t {
        let k = e.iter().position(|&x| x == 1);
        let mut base = c.clone();
        match k {
            None => {}
            Some(k) => {
                mj[k].ajoute((*i, *j, vec![]), c.clone());
                base *= &centre[k];
            }
        }
        mc.ajoute((*i, *j, vec![]), base);
    }
    let prep: Vec<Prepare<Rational>> =
        std::iter::once(&mc).chain(mj.iter()).map(|q| Prepare::new(&sur_carte(q, dd, carte))).collect();
    let mut pile: Vec<(Boite, usize)> =
        vec![(vec![(Rational::new(), Rational::from(1)), (Rational::new(), Rational::from(1))], 0)];
    let mut n = 0;
    while let Some((b, d)) = pile.pop() {
        n += 1;
        let cs: Vec<Poly<Rational>> = prep.iter().map(|p| p.coefficients(&b)).collect();
        let nb = cs[0].c.len();
        let borne = |k: usize| {
            let mut l = cs[0].c[k].clone();
            for j in 0..m {
                l -= &rayon[j] * cs[j + 1].c[k].clone().abs();
            }
            l
        };
        if (0..nb).all(|k| borne(k) > 0) {
            continue;
        }
        let dg = &cs[0].deg;
        for (idx, choix) in crate::bernstein::sommets(dg) {
            if borne(idx) <= 0 {
                let mut t: Vec<Rational> =
                    b.iter().zip(&choix).map(|((lo, hi), &c)| if c { hi.clone() } else { lo.clone() }).collect();
                // sommet du pavé où M est minimal en ce point (q_j = c_j − r_j sgn M_j)
                for j in 0..m {
                    let sg = cs[j + 1].c[idx].clone();
                    let mut qj = centre[j].clone();
                    if sg > 0 {
                        qj -= &rayon[j];
                    } else {
                        qj += &rayon[j];
                    }
                    t.push(qj);
                }
                return (Issue::Faux { temoin: t }, n);
            }
        }
        if d >= prof {
            return (Issue::NonConclu, n);
        }
        let (g, dr) = crate::verdict::coupe(&b, dg);
        pile.push((g, d + 1));
        pile.push((dr, d + 1));
    }
    (Issue::Prouve, n)
}

/// Prouve M > 0 sur chaque carte pour tout q ∈ pavé. Le degré dd des cartes est le degré total de M en (x, y).
pub fn verifier_m(
    mpoly: &PolyXQ,
    pave: &Boite,
    cartes: &[(String, Carte)],
    prof: usize,
    prof_exact: usize,
) -> (usize, Vec<RapportCarte>) {
    let dd = mpoly.degre_xy();
    let mut out = vec![];
    // voie rapide seulement si chaque monôme est de degré TOTAL ≤ 1 en q (un terme q_j q_k exclut la voie affine ;
    // correction C1 du rapporteur, pistes/hilbert16-borne-sup/referee/REPORT.md)
    let affine = mpoly.t.keys().all(|(_, _, e)| e.iter().sum::<usize>() <= 1);
    for (nom, c) in cartes {
        if affine && mpoly.m > 0 {
            let (issue, cel) = verifier_affine(mpoly, dd, pave, c, prof);
            out.push(RapportCarte { nom: nom.clone(), issue, cellules: cel });
            continue;
        }
        let p = sur_carte(mpoly, dd, c);
        let mut b: Boite = vec![(Rational::new(), Rational::from(1)), (Rational::new(), Rational::from(1))];
        b.extend(pave.iter().cloned());
        let (ri, re) = positif_auto(&p, &b, prof, prof_exact);
        let (issue, cel) = match re {
            None => (ri.issue, ri.cellules_testees),
            Some(r) => (r.issue, ri.cellules_testees + r.cellules_testees),
        };
        out.push(RapportCarte { nom: nom.clone(), issue, cellules: cel });
    }
    (dd, out)
}

/// Exact d'emblée : un coefficient de signe opposé est réfuté au premier sommet (les intervalles, eux, ne concluent
/// jamais « faux » et subdiviseraient jusqu'à 2^prof cellules).
fn prouve_positif(p: &Poly<Rational>, pave: &Boite, prof: usize) -> bool {
    let pr: crate::bernstein::Prepare<Rational> = crate::bernstein::Prepare::new(p);
    crate::verdict::positif(&pr, pave, prof).issue == Issue::Prouve
}

/// Borne de Descartes uniforme sur le pavé pour le nombre de zéros de r ↦ V(x0 + r dx, y0 + r dy; q) sur ]0, ∞[.
/// None si le signe d'un coefficient n'est pas constant (prouvé) sur le pavé.
pub fn descartes_uniforme(
    v: &PolyXQ,
    depart: (&Rational, &Rational),
    dir: (&Rational, &Rational),
    pave: &Boite,
    prof: usize,
) -> Option<usize> {
    // coefficients en r : polynômes en q
    let n = v.degre_xy();
    let mut coefs: Vec<BTreeMap<Vec<usize>, Rational>> = vec![BTreeMap::new(); n + 1];
    for ((i, j, e), c) in &v.t {
        let px = puissances(depart.0, dir.0, *i);
        let py = puissances(depart.1, dir.1, *j);
        for (a, ca) in px[*i].iter().enumerate() {
            for (b, cb) in py[*j].iter().enumerate() {
                let val = Rational::from(c * ca) * cb;
                if val != 0 {
                    let ent = coefs[a + b].entry(e.clone()).or_default();
                    *ent += val;
                }
            }
        }
    }
    let dq = v.degres_q();
    let mut signes = vec![];
    for ck in &coefs {
        let mon: Vec<(Vec<usize>, Rational)> =
            ck.iter().filter(|(_, c)| **c != 0).map(|(e, c)| (e.clone(), c.clone())).collect();
        if mon.is_empty() {
            continue; // identiquement nul
        }
        if v.m == 0 {
            signes.push(if mon[0].1 > 0 { 1 } else { -1 });
            continue;
        }
        let p = Poly::depuis_monomes(dq.clone(), &mon);
        let moins = Poly { deg: p.deg.clone(), c: p.c.iter().map(|x| Rational::from(-x)).collect() };
        if prouve_positif(&p, pave, prof) {
            signes.push(1);
            continue;
        }
        if prouve_positif(&moins, pave, prof) {
            signes.push(-1);
            continue;
        }
        return None;
    }
    Some(signes.windows(2).filter(|w| w[0] != w[1]).count())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn q(a: i64, b: i64) -> Rational {
        Rational::from((a, b))
    }

    /// Champ linéaire ẋ = λx − y, ẏ = x + λy (λ ∈ [1/2, 1]), V = 1 : M = 2κλ > 0 si κ = 1. Pas de cycle.
    /// Avec λ ∈ [−1/2, 1/2] le vérificateur doit refuser (M s'annule en λ = 0).
    #[test]
    fn foyer_lineaire() {
        let p = PolyXQ::depuis_affine(1, &[((1, 0), vec![q(0, 1), q(1, 1)]), ((0, 1), vec![q(-1, 1)])]);
        let qq = PolyXQ::depuis_affine(1, &[((1, 0), vec![q(1, 1)]), ((0, 1), vec![q(0, 1), q(1, 1)])]);
        let v = PolyXQ::depuis_affine(1, &[((0, 0), vec![q(1, 1)])]);
        let m = cherkas(&p, &qq, &v, &q(1, 1));
        // M = 2λ, constant en (x, y) : degré 0, les cartes à l'infini sont de degré 0 aussi.
        let cartes = cartes_plan(&q(1, 1), None);
        let (_, r) = verifier_m(&m, &vec![(q(1, 2), q(1, 1))], &cartes, 20, 4);
        assert!(r.iter().all(|c| c.issue == Issue::Prouve));
        let (_, r2) = verifier_m(&m, &vec![(q(-1, 2), q(1, 2))], &cartes, 20, 4);
        assert!(r2.iter().any(|c| matches!(c.issue, Issue::Faux { .. })));
    }

    /// Van der Pol ẋ = y, ẏ = −x + μ(1 − x²)y a exactement un cycle : avec V = x² + y² − c (Cherkas) on ne doit
    /// jamais prouver M > 0 sur le plan entier pour tout V de degré 2 essayé ici (il existe un cycle et ζ ≥ 1 :
    /// une réussite avec ζ = 0 serait une contradiction). Test de cohérence : V = 1 (Bendixson) doit échouer.
    #[test]
    fn van_der_pol_bendixson_refuse() {
        let p = PolyXQ::depuis_affine(1, &[((0, 1), vec![q(1, 1)])]);
        let qq = PolyXQ::depuis_affine(
            1,
            &[((1, 0), vec![q(-1, 1)]), ((0, 1), vec![q(0, 1), q(1, 1)]), ((2, 1), vec![q(0, 1), q(-1, 1)])],
        );
        let v = PolyXQ::depuis_affine(1, &[((0, 0), vec![q(1, 1)])]);
        let m = cherkas(&p, &qq, &v, &q(1, 1));
        let (_, r) = verifier_m(&m, &vec![(q(1, 2), q(1, 1))], &cartes_plan(&q(1, 1), None), 12, 2);
        assert!(r.iter().any(|c| c.issue != Issue::Prouve));
    }

    /// Descartes uniforme : V = (x − 1 − q)(x − 3) sur le rayon y = 0, q ∈ [0, 1/2] : deux zéros positifs.
    /// Correction C1 : M = 2 q2 (1 + q1) a un terme croisé ; sur q ∈ [−2, 2] × [1, 3] il vaut −6 en (−2, 3).
    #[test]
    fn terme_croise_refuse() {
        let mut m = PolyXQ::new(2);
        m.ajoute((0, 0, vec![0, 1]), q(2, 1));
        m.ajoute((0, 0, vec![1, 1]), q(2, 1));
        let (_, r) =
            verifier_m(&m, &vec![(q(-2, 1), q(2, 1)), (q(1, 1), q(3, 1))], &cartes_plan(&q(1, 1), None), 12, 4);
        assert!(r.iter().all(|c| c.issue != Issue::Prouve));
    }

    #[test]
    fn descartes() {
        // V = x² − (4 + q) x + 3(1 + q)
        let v = PolyXQ::depuis_affine(
            1,
            &[((2, 0), vec![q(1, 1)]), ((1, 0), vec![q(-4, 1), q(-1, 1)]), ((0, 0), vec![q(3, 1), q(3, 1)])],
        );
        let z = Rational::new();
        let un = Rational::from(1);
        let b = descartes_uniforme(&v, (&z, &z), (&un, &z), &vec![(q(0, 1), q(1, 2))], 10);
        assert_eq!(b, Some(2));
    }
}
