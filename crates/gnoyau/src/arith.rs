//! Arithmétiques du noyau. Repris de `blocs-automatiques/perf/verif_rs/src/main.rs` (19 déc. 2026), copié et non
//! déplacé : le fil auto/ v1.1 contrôle le hachage de perf/.
//!
//! Deux arithmétiques, le même code générique :
//! - `Rational` (GMP, crate rug) : exact, aucun flottant ;
//! - `Iv` : intervalle de doubles à arrondi dirigé (chaque borne élargie d'un ulp, `next_down` / `next_up`).
//!   Un débordement (inf, NaN) arrête le calcul au lieu d'être avalé.
//!
//! Règle des trois issues : `Iv` peut seulement prouver (`pos`) ; il ne déclare jamais « faux ». Seul l'exact conclut
//! « faux » (voir `verdict.rs`).
use rug::Rational;
use std::cmp::Ordering;

pub trait Num: Clone + Send + Sync + std::fmt::Debug {
    /// vrai pour l'arithmétique exacte (seule autorisée à conclure « faux »)
    const EXACT: bool;
    fn from_q(q: &Rational) -> Self;
    fn from_i64(i: i64) -> Self {
        Self::from_q(&Rational::from(i))
    }
    fn add(&self, o: &Self) -> Self;
    fn sub(&self, o: &Self) -> Self;
    fn mul(&self, o: &Self) -> Self;
    fn neg(&self) -> Self;
    fn zero() -> Self;
    /// vrai seulement si la valeur est certainement > 0
    fn pos(&self) -> bool;
    /// vrai seulement si la valeur est certainement ≤ 0
    fn nonpos(&self) -> bool;
    /// borne inférieure (en f64, arrondie vers le bas) : pour le journal et les marges, jamais pour la preuve
    fn lo_f64(&self) -> f64;
}

impl Num for Rational {
    const EXACT: bool = true;
    fn from_q(q: &Rational) -> Self {
        q.clone()
    }
    fn add(&self, o: &Self) -> Self {
        Rational::from(self + o)
    }
    fn sub(&self, o: &Self) -> Self {
        Rational::from(self - o)
    }
    fn mul(&self, o: &Self) -> Self {
        Rational::from(self * o)
    }
    fn neg(&self) -> Self {
        Rational::from(-self)
    }
    fn zero() -> Self {
        Rational::new()
    }
    fn pos(&self) -> bool {
        self.cmp0() == Ordering::Greater
    }
    fn nonpos(&self) -> bool {
        self.cmp0() != Ordering::Greater
    }
    fn lo_f64(&self) -> f64 {
        let f = self.to_f64();
        if Rational::from_f64(f).map_or(false, |r| r > *self) {
            f.next_down()
        } else {
            f
        }
    }
}

/// Intervalle [lo, hi] de doubles, arrondi vers l'extérieur.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Iv {
    pub lo: f64,
    pub hi: f64,
}

#[inline]
fn fini(v: Iv) -> Iv {
    assert!(v.lo.is_finite() && v.hi.is_finite() && v.lo <= v.hi, "intervalle non fini");
    v
}

impl Iv {
    pub fn contient(&self, q: &Rational) -> bool {
        Rational::from_f64(self.lo).unwrap() <= *q && *q <= Rational::from_f64(self.hi).unwrap()
    }
}

impl Num for Iv {
    const EXACT: bool = false;
    fn from_q(q: &Rational) -> Self {
        if q.cmp0() == Ordering::Equal {
            return Iv { lo: 0.0, hi: 0.0 };
        }
        // to_f64 : erreur < 1 ulp ; on élargit d'un ulp de chaque côté, puis contrôle exact de l'encadrement
        let f = q.to_f64();
        let v = fini(Iv { lo: f.next_down(), hi: f.next_up() });
        assert!(
            Rational::from_f64(v.lo).unwrap() < *q && *q < Rational::from_f64(v.hi).unwrap(),
            "encadrement"
        );
        v
    }
    fn from_i64(i: i64) -> Self {
        let f = i as f64;
        if f as i64 == i && f.abs() < 9.0e15 {
            Iv { lo: f, hi: f }
        } else {
            Self::from_q(&Rational::from(i))
        }
    }
    #[inline]
    fn add(&self, o: &Self) -> Self {
        fini(Iv { lo: (self.lo + o.lo).next_down(), hi: (self.hi + o.hi).next_up() })
    }
    #[inline]
    fn sub(&self, o: &Self) -> Self {
        fini(Iv { lo: (self.lo - o.hi).next_down(), hi: (self.hi - o.lo).next_up() })
    }
    #[inline]
    fn mul(&self, o: &Self) -> Self {
        let a = self.lo * o.lo;
        let b = self.lo * o.hi;
        let c = self.hi * o.lo;
        let d = self.hi * o.hi;
        assert!(!(a.is_nan() || b.is_nan() || c.is_nan() || d.is_nan()), "NaN");
        fini(Iv { lo: a.min(b).min(c).min(d).next_down(), hi: a.max(b).max(c).max(d).next_up() })
    }
    fn neg(&self) -> Self {
        Iv { lo: -self.hi, hi: -self.lo }
    }
    fn zero() -> Self {
        Iv { lo: 0.0, hi: 0.0 }
    }
    fn pos(&self) -> bool {
        self.lo > 0.0
    }
    fn nonpos(&self) -> bool {
        self.hi <= 0.0
    }
    fn lo_f64(&self) -> f64 {
        self.lo
    }
}

/// Coefficient binomial exact.
pub fn binom(n: usize, k: usize) -> rug::Integer {
    rug::Integer::from(rug::Integer::binomial_u(n as u32, k as u32))
}
