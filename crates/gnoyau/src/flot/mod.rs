//! Intégrateur validé de gnoyau (interface : pistes/harmonisation-g/INTERFACE-INTEGRATEUR.md).
//!
//! Méthode de Taylor en intervalles de Moore pour un système autonome u' = N_i(u) / D_i(u) (polynômes `Poly<Iv>`) :
//! (a) enveloppe a priori E telle que u0 + [0, h]·F(E) ⊆ E (lemme de Picard : la solution issue de u0 existe sur
//! [0, h] et reste dans E) ; (b) u(t) ∈ Σ_{k<p} c_k(u0) t^k + c_p(E) t^p, où c_k sont les coefficients de Taylor
//! calculés par différentiation automatique (u_{k+1} = F(u)_k / (k + 1)) et c_p(E) majore le coefficient d'ordre p
//! le long de tout chemin dans E (reste de Lagrange ; système autonome). Arithmétique Iv (arrondi vers l'extérieur).
//! Pas de contrôle de l'emballage (Lohner, à écrire : `Ensemble::Doubleton`) : réservé aux petits systèmes.
//!
//! Modules : `jet` (jets de Taylor), `picard` (un pas validé), `polaire` (premier retour près d'un foyer plan).
//! Aucun réglage dans l'API : `Regles::defaut()`. Une panique d'arithmétique (intervalle non fini) devient NonConclu.
//! Écrit le 20 déc. 2026 par le fil dégénérescences (pistes/degenerescences-g) ; non relu.
mod jet;
mod picard;
pub mod polaire;

use crate::arith::{Iv, Num};
use crate::poly::Poly;
pub use polaire::{Compte, Deplacement, Retour};

/// Règles fixes du module (une valeur, une raison).
#[derive(Clone, Debug)]
pub struct Regles {
    /// ordre de Taylor p : 10 suffit pour des pas ≈ 1/40 en double précision (reste ≈ h^p)
    pub ordre: usize,
    /// longueur maximale d'un pas : 1/40 garde le surplus de dépendance O(h²) sous la largeur du tube
    pub pas_max: f64,
    /// pas par tour pour le retour polaire (2π / 256 ≈ 0,0245, même raison)
    pub pas_tour: usize,
    /// itérations de Picard avant de renoncer
    pub iter_picard: usize,
    /// élargissement relatif d'une composante qui déborde
    pub gonfle: f64,
    /// au-delà de ces tailles l'enclos ne sert plus : refus au lieu d'un débordement flottant
    pub largeur_max: f64,
    pub abs_max: f64,
    /// profondeur de découpage de `compte`
    pub prof_compte: usize,
    /// si un pas échoue, on double le nombre de pas, au plus ce nombre de fois (champs raides : Lorenz)
    pub doublements: usize,
}
impl Regles {
    pub fn defaut() -> Self {
        Regles {
            ordre: 10,
            pas_max: 1.0 / 40.0,
            pas_tour: 256,
            iter_picard: 30,
            gonfle: 0.2,
            largeur_max: 1e3,
            abs_max: 1e6,
            prof_compte: 16,
            doublements: 8,
        }
    }
}

/// Verdict d'un intégrateur : il prouve un enclos ou ne conclut pas ; il ne réfute jamais.
#[derive(Clone, Debug)]
pub enum Issue<T> {
    Prouve(T),
    NonConclu(String),
}

/// Champ u'_i = num_i / den_i (den_i = None : 1). Tous les polynômes ont `n` variables.
#[derive(Clone, Debug)]
pub struct Champ {
    pub n: usize,
    pub num: Vec<Poly<Iv>>,
    pub den: Vec<Option<Poly<Iv>>>,
}
impl Champ {
    pub(crate) fn f(&self, u: &[Iv]) -> Option<Vec<Iv>> {
        (0..self.n)
            .map(|i| {
                let a = jet::eval(&self.num[i], u);
                match &self.den[i] {
                    None => Some(a),
                    Some(d) => jet::div(&a, &jet::eval(d, u)),
                }
            })
            .collect()
    }
}

/// Ensemble de conditions initiales.
#[derive(Clone, Debug)]
pub enum Ensemble {
    Boite(Vec<Iv>),
    /// c + B·r (Lohner) : pas encore implémenté (NonConclu)
    Doubleton {
        centre: Vec<Iv>,
        b: Vec<Vec<f64>>,
        r: Vec<Iv>,
    },
}

#[derive(Clone, Debug)]
pub struct Enclos {
    pub fin: Ensemble,
    /// (boîte qui contient la solution sur le pas, durée exacte du pas)
    pub tubes: Vec<(Vec<Iv>, Iv)>,
    pub dphi: Option<Vec<Vec<Iv>>>,
}

pub(crate) fn sans_panique<T>(f: impl FnOnce() -> Option<T>) -> Option<T> {
    let h = std::panic::take_hook();
    std::panic::set_hook(Box::new(|_| {}));
    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
    std::panic::set_hook(h);
    r.unwrap_or(None)
}

/// Intègre sur la durée `duree` (intervalle, duree.lo > 0) en pas égaux ≤ pas_max (le dernier absorbe l'incertitude).
pub(crate) fn integrer_boite(c: &Champ, x0: &[Iv], duree: &Iv, n_pas: usize, r: &Regles) -> Option<Enclos> {
    let h = (duree.lo / n_pas as f64).next_down();
    let mut u = x0.to_vec();
    let mut tubes = vec![];
    for k in 0..n_pas {
        let hk = if k + 1 < n_pas {
            Iv { lo: h, hi: h }
        } else {
            duree.sub(&Iv { lo: h, hi: h }.mul(&Iv { lo: (n_pas - 1) as f64, hi: (n_pas - 1) as f64 }))
        };
        if hk.lo < 0.0 {
            return None;
        }
        let (fin, e) = picard::pas(c, &u, &hk, r)?;
        tubes.push((e, hk));
        u = fin;
    }
    Some(Enclos { fin: Ensemble::Boite(u), tubes, dphi: None })
}

/// API publique : enclos de Φ_t(X0) pour t ∈ duree.
pub fn integrer(c: &Champ, x0: &Ensemble, duree: &Iv, avec_dphi: bool) -> Issue<Enclos> {
    let r = Regles::defaut();
    if avec_dphi {
        return Issue::NonConclu("DΦ (variationnel.rs) pas encore écrit".into());
    }
    let x = match x0 {
        Ensemble::Boite(x) => x,
        Ensemble::Doubleton { .. } => return Issue::NonConclu("Doubleton (lohner.rs) pas encore écrit".into()),
    };
    if !(duree.lo > 0.0) {
        return Issue::NonConclu("durée non positive".into());
    }
    let mut n_pas = ((duree.hi / r.pas_max).ceil() as usize).max(1);
    for _ in 0..=r.doublements {
        if let Some(e) = sans_panique(|| integrer_boite(c, x, duree, n_pas, &r)) {
            return Issue::Prouve(e);
        }
        n_pas *= 2;
    }
    Issue::NonConclu("enveloppe de Picard introuvable ou enclos trop large".into())
}

/// Encadrement de 2π (π à 1e−50 près, cf. degenere::pi_rationnel).
pub fn deux_pi() -> Iv {
    let (v, e) = crate::degenere::pi_rationnel();
    let lo = rug::Rational::from(&v - &e) * 2u32;
    let hi = rug::Rational::from(&v + &e) * 2u32;
    Iv { lo: Iv::from_q(&lo).lo, hi: Iv::from_q(&hi).hi }
}

#[cfg(test)]
mod tests {
    use super::jet::{depuis, pt};
    use super::*;

    fn rotation() -> Champ {
        // u' = (u2, −u1)
        Champ {
            n: 2,
            num: vec![depuis(2, &[(vec![0, 1], pt(1.0))]), depuis(2, &[(vec![1, 0], pt(-1.0))])],
            den: vec![None, None],
        }
    }
    fn fin(e: Issue<Enclos>) -> Vec<Iv> {
        match e {
            Issue::Prouve(Enclos { fin: Ensemble::Boite(u), .. }) => u,
            other => panic!("{:?}", other.err()),
        }
    }
    impl<T> Issue<T> {
        fn err(&self) -> String {
            match self {
                Issue::NonConclu(s) => s.clone(),
                _ => "prouvé".into(),
            }
        }
    }

    /// test 1 : système linéaire, enclos ∋ exp(tA)u0 = (cos 1, −sin 1)
    #[test]
    fn lineaire() {
        let u = fin(integrer(&rotation(), &Ensemble::Boite(vec![pt(1.0), pt(0.0)]), &pt(1.0), false));
        let (c, s) = (1f64.cos(), -(1f64.sin()));
        assert!(u[0].lo <= c + 1e-15 && c - 1e-15 <= u[0].hi, "{:?}", u[0]);
        assert!(u[1].lo <= s + 1e-15 && s - 1e-15 <= u[1].hi, "{:?}", u[1]);
        assert!(u[0].hi - u[0].lo < 1e-12);
    }

    /// test 5 : mutation d'un coefficient de Taylor → le test 1 doit échouer
    #[test]
    fn mutation() {
        jet::MUTATION.with(|m| m.set(1e-6));
        let u = fin(integrer(&rotation(), &Ensemble::Boite(vec![pt(1.0), pt(0.0)]), &pt(1.0), false));
        jet::MUTATION.with(|m| m.set(0.0));
        let (c, s) = (1f64.cos(), -(1f64.sin()));
        let contient = u[0].lo <= c && c <= u[0].hi && u[1].lo <= s && s <= u[1].hi;
        assert!(!contient, "la mutation n'est pas détectée : {:?}", u);
    }

    /// test 4 : Lorenz r = 28 depuis (1, 1, 1), t = 1/2 ; référence mpmath (30 chiffres)
    #[test]
    fn lorenz_court() {
        let c = Champ {
            n: 3,
            num: vec![
                depuis(3, &[(vec![0, 1, 0], pt(10.0)), (vec![1, 0, 0], pt(-10.0))]),
                depuis(3, &[(vec![1, 0, 0], pt(28.0)), (vec![1, 0, 1], pt(-1.0)), (vec![0, 1, 0], pt(-1.0))]),
                depuis(3, &[(vec![1, 1, 0], pt(1.0)), (vec![0, 0, 1], Iv::from_q(&rug::Rational::from((-8, 3))))]),
            ],
            den: vec![None, None, None],
        };
        let u = fin(integrer(&c, &Ensemble::Boite(vec![pt(1.0); 3]), &pt(0.5), false));
        let r = [1.198_272_968_049_544_8, -8.867_197_729_737_15, 32.454_740_211_503_754];
        for i in 0..3 {
            assert!(u[i].lo <= r[i] + 1e-14 && r[i] - 1e-14 <= u[i].hi, "{} {:?}", i, u[i]);
            // sans Lohner l'emballage élargit l'enclos (≈ 7e−4 ici) ; lohner.rs doit le resserrer (test 3)
            assert!(u[i].hi - u[i].lo < 1e-2, "{} {:?}", i, u[i]);
        }
    }

    /// test 3 : emballage (rotation sur 100 tours) — attend lohner.rs
    #[test]
    #[ignore]
    fn emballage() {}
}
