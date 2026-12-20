//! Premier retour certifié autour d'un foyer d'un champ plan polynomial ẋ = P, ẏ = Q (partie linéaire de rotation
//! positive). Variables (c, s, r) = (cos θ, sin θ, r), temps θ : c' = −s, s' = c, r' = R / T avec
//! R = (xP + yQ)/r, T = (xQ − yP)/r² (polynômes en c, s, r). Exige T > 0 sur chaque tube (sinon NonConclu).
//! Déplacement d(r0) = r(2π; r0) − r0 sur le rayon θ = 0 ; d'(r0) = exp(∫_0^{2π} ∂_r(R/T) dθ) − 1, intégrale
//! encadrée sur les tubes (équation variationnelle scalaire, résolue explicitement).
//! `compte` : nombre exact de zéros de d sur [a, b] (cycles qui coupent ce segment du rayon, tous simples), par
//! découpage : morceau sans zéro (0 ∉ d(J)), ou morceau monotone strict avec Newton par intervalles
//! (N = m − d(m)/d'(J) ⊂ J : un zéro et un seul ; N ∩ J = ∅ : aucun), ou signes certains aux deux bouts.
use super::jet::{depuis, derive, div, eval, pt};
use super::{deux_pi, integrer_boite, sans_panique, Champ, Regles};
use crate::arith::{Iv, Num};
use crate::poly::Poly;

pub struct Retour {
    champ: Champ,
    r: Poly<Iv>,
    t: Poly<Iv>,
    dr: Poly<Iv>,
    dt: Poly<Iv>,
    regles: Regles,
}

#[derive(Clone, Debug)]
pub struct Deplacement {
    /// r(2π) − r0, pour r0 dans l'intervalle de départ
    pub d: Iv,
    /// ∫ ∂_r(R/T) dθ ; d' = exp(ln_v) − 1
    pub ln_v: Iv,
}

#[derive(Clone, Debug)]
pub struct Compte {
    /// nombre exact de zéros (None si des morceaux restent non résolus)
    pub zeros: Option<usize>,
    pub morceaux: usize,
    pub non_resolus: Vec<(f64, f64)>,
}

impl Retour {
    /// p, q : monômes ((i, j), coefficient) de P et Q, i + j ≥ 1 (foyer en 0).
    pub fn nouveau(p: &[((usize, usize), Iv)], q: &[((usize, usize), Iv)]) -> Result<Self, String> {
        let mut rr = vec![];
        let mut tt = vec![];
        for (src, est_p) in [(p, true), (q, false)] {
            for &((i, j), c) in src {
                if i + j == 0 {
                    return Err("monôme constant : le foyer doit être en 0".into());
                }
                let d = i + j;
                // x^i y^j = r^{i+j} c^i s^j ; R += r^d c^i s^j (c P_ij | s Q_ij) ; T += r^{d−1} c^i s^j (c Q_ij | −s P_ij)
                if est_p {
                    rr.push((vec![i + 1, j, d], c));
                    tt.push((vec![i, j + 1, d - 1], c.neg()));
                } else {
                    rr.push((vec![i, j + 1, d], c));
                    tt.push((vec![i + 1, j, d - 1], c));
                }
            }
        }
        let (r, t) = (depuis(3, &rr), depuis(3, &tt));
        let mc = depuis(3, &[(vec![0, 1, 0], pt(-1.0))]);
        let ms = depuis(3, &[(vec![1, 0, 0], pt(1.0))]);
        let champ = Champ { n: 3, num: vec![mc, ms, r.clone()], den: vec![None, None, Some(t.clone())] };
        Ok(Retour { dr: derive(&r, 2), dt: derive(&t, 2), champ, r, t, regles: Regles::defaut() })
    }

    pub fn deplacement(&self, j: &Iv) -> Option<Deplacement> {
        sans_panique(|| self.deplacement_brut(j))
    }

    fn deplacement_brut(&self, j: &Iv) -> Option<Deplacement> {
        let u0 = vec![pt(1.0), pt(0.0), *j];
        let tr = integrer_boite(&self.champ, &u0, &deux_pi(), self.regles.pas_tour, &self.regles)?;
        let mut ln_v = Iv::zero();
        for (e, h) in &tr.tubes {
            let tv = eval(&self.t, e);
            if tv.lo <= 0.0 {
                return None;
            }
            let num = eval(&self.dr, e).mul(&tv).sub(&eval(&self.r, e).mul(&eval(&self.dt, e)));
            ln_v = ln_v.add(&div(&num, &tv.mul(&tv))?.mul(h));
        }
        let fin = match tr.fin {
            super::Ensemble::Boite(u) => u,
            _ => return None,
        };
        Some(Deplacement { d: fin[2].sub(j), ln_v })
    }

    fn signe(&self, x: f64) -> Option<i32> {
        let d = self.deplacement(&pt(x))?.d;
        if d.lo > 0.0 {
            Some(1)
        } else if d.hi < 0.0 {
            Some(-1)
        } else {
            None
        }
    }

    /// Nombre exact de zéros de d sur [a, b] (0 < a < b), ou sur ]0, b] si a = 0 (le foyer lui-même exclu).
    pub fn compte(&self, a: f64, b: f64) -> Compte {
        let mut pile = vec![(a, b, 0usize)];
        let (mut zeros, mut morceaux, mut reste) = (0usize, 0usize, vec![]);
        while let Some((lo, hi, k)) = pile.pop() {
            let mut fait = false;
            if let Some(dp) = self.deplacement(&Iv { lo, hi }) {
                if lo == 0.0 {
                    // le foyer : d(0) = 0 ; si d' a un signe strict sur [0, hi], d ≠ 0 sur ]0, hi] (aucun cycle)
                    fait = dp.ln_v.lo > 0.0 || dp.ln_v.hi < 0.0;
                } else if dp.d.lo > 0.0 || dp.d.hi < 0.0 {
                    fait = true;
                } else if (dp.ln_v.lo > 0.0 || dp.ln_v.hi < 0.0) && dp.ln_v.hi < 0.5 {
                    // d' = e^{ln v} − 1 ∈ [ln.lo, ln.hi / (1 − ln.hi)] (x ≤ e^x − 1 ≤ x/(1 − x) pour x < 1)
                    let dmax = div(&pt(dp.ln_v.hi), &pt(1.0).sub(&pt(dp.ln_v.hi))).map(|x| x.hi);
                    let m = 0.5 * (lo + hi);
                    if let (Some(dmax), Some(dm)) = (dmax, self.deplacement(&pt(m))) {
                        let dpr = Iv { lo: dp.ln_v.lo.next_down(), hi: dmax };
                        if dpr.lo > 0.0 || dpr.hi < 0.0 {
                            if let Some(qt) = div(&dm.d, &dpr) {
                                let n = pt(m).sub(&qt);
                                if n.hi < lo || n.lo > hi {
                                    fait = true;
                                } else if lo < n.lo && n.hi < hi {
                                    zeros += 1;
                                    fait = true;
                                }
                            }
                        }
                    }
                    if !fait {
                        if let (Some(sa), Some(sb)) = (self.signe(lo), self.signe(hi)) {
                            if sa != sb {
                                zeros += 1;
                            }
                            fait = true;
                        }
                    }
                }
            }
            if fait {
                morceaux += 1;
            } else if k >= self.regles.prof_compte {
                reste.push((lo, hi));
            } else {
                let m = 0.5 * (lo + hi);
                pile.push((m, hi, k + 1));
                pile.push((lo, m, k + 1));
            }
        }
        Compte { zeros: if reste.is_empty() { Some(zeros) } else { None }, morceaux, non_resolus: reste }
    }
}
