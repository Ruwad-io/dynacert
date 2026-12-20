//! Validated integrator of gnoyau.
//!
//! Taylor method in Moore intervals for an autonomous system u' = N_i(u) / D_i(u) (`Poly<Iv>` polynomials):
//! (a) a priori enclosure E such that u0 + [0, h]·F(E) ⊆ E (Picard lemma: the solution from u0 exists on
//! [0, h] and stays in E); (b) u(t) ∈ Σ_{k<p} c_k(u0) t^k + c_p(E) t^p, where c_k are the Taylor coefficients
//! computed by automatic differentiation (u_{k+1} = F(u)_k / (k + 1)) and c_p(E) bounds the order-p coefficient
//! along any path in E (Lagrange remainder; autonomous system). Iv arithmetic (outward rounding).
//! No wrapping control yet (Lohner, to be written: `Ensemble::Doubleton`): small systems only.
//!
//! Modules: `jet` (Taylor jets), `picard` (one validated step), `polaire` (first return near a planar focus).
//! No setting in the API: `Regles::defaut()`. An arithmetic panic (non-finite interval) becomes NonConclu.
//! Written on 2026-12-20; not yet reviewed.
mod jet;
mod picard;
pub mod polaire;

use crate::arith::{Iv, Num};
use crate::poly::Poly;
pub use polaire::{Compte, Deplacement, Retour};

/// Fixed rules of the module (one value, one reason).
#[derive(Clone, Debug)]
pub struct Regles {
    /// Taylor order p: 10 is enough for steps ≈ 1/40 in double precision (remainder ≈ h^p)
    pub ordre: usize,
    /// maximum step length: 1/40 keeps the O(h²) dependency excess below the tube width
    pub pas_max: f64,
    /// steps per turn for the polar return (2π / 256 ≈ 0.0245, same reason)
    pub pas_tour: usize,
    /// Picard iterations before giving up
    pub iter_picard: usize,
    /// relative widening of a component that overflows
    pub gonfle: f64,
    /// beyond these sizes the enclosure is useless: refuse instead of a floating-point overflow
    pub largeur_max: f64,
    pub abs_max: f64,
    /// splitting depth of `compte`
    pub prof_compte: usize,
    /// if a step fails, double the number of steps, at most this many times (stiff fields: Lorenz)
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

/// Verdict of an integrator: it proves an enclosure or does not conclude; it never refutes.
#[derive(Clone, Debug)]
pub enum Issue<T> {
    Prouve(T),
    NonConclu(String),
}

/// Field u'_i = num_i / den_i (den_i = None: 1). All polynomials have `n` variables.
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

/// Set of initial conditions.
#[derive(Clone, Debug)]
pub enum Ensemble {
    Boite(Vec<Iv>),
    /// c + B·r (Lohner): not implemented yet (NonConclu)
    Doubleton {
        centre: Vec<Iv>,
        b: Vec<Vec<f64>>,
        r: Vec<Iv>,
    },
}

#[derive(Clone, Debug)]
pub struct Enclos {
    pub fin: Ensemble,
    /// (box containing the solution over the step, exact duration of the step)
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

/// Integrate over `duree` (interval, duree.lo > 0) with equal steps ≤ pas_max (the last one absorbs the uncertainty).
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

/// Public API: enclosure of Φ_t(X0) for t ∈ duree.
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

/// Enclosure of 2π (π to within 1e−50, see degenere::pi_rationnel).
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

    /// test 1: linear system, enclosure ∋ exp(tA)u0 = (cos 1, −sin 1)
    #[test]
    fn lineaire() {
        let u = fin(integrer(&rotation(), &Ensemble::Boite(vec![pt(1.0), pt(0.0)]), &pt(1.0), false));
        let (c, s) = (1f64.cos(), -(1f64.sin()));
        assert!(u[0].lo <= c + 1e-15 && c - 1e-15 <= u[0].hi, "{:?}", u[0]);
        assert!(u[1].lo <= s + 1e-15 && s - 1e-15 <= u[1].hi, "{:?}", u[1]);
        assert!(u[0].hi - u[0].lo < 1e-12);
    }

    /// test 5: mutation of a Taylor coefficient → test 1 must fail
    #[test]
    fn mutation() {
        jet::MUTATION.with(|m| m.set(1e-6));
        let u = fin(integrer(&rotation(), &Ensemble::Boite(vec![pt(1.0), pt(0.0)]), &pt(1.0), false));
        jet::MUTATION.with(|m| m.set(0.0));
        let (c, s) = (1f64.cos(), -(1f64.sin()));
        let contient = u[0].lo <= c && c <= u[0].hi && u[1].lo <= s && s <= u[1].hi;
        assert!(!contient, "la mutation n'est pas détectée : {:?}", u);
    }

    /// test 4: Lorenz r = 28 from (1, 1, 1), t = 1/2; mpmath reference (30 digits)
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
            // without Lohner the wrapping widens the enclosure (≈ 7e−4 here); lohner.rs must tighten it (test 3)
            assert!(u[i].hi - u[i].lo < 1e-2, "{} {:?}", i, u[i]);
        }
    }

    /// test 3: wrapping (rotation over 100 turns) — waits for lohner.rs
    #[test]
    #[ignore]
    fn emballage() {}
}
