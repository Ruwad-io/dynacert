//! Local Rolle wall near a weak focus: "at most k limit cycles in an explicit disc" for **a whole**
//! parameter box, including a box that crosses the weak focus (zero trace), in any degree.
//!
//! Added on 2026-12-19 (THEORIE-ROLLE).
//! This module is the second kind of wall required by the D-N dual of THEORIE-B (obstacle (a), weak focus): where no
//! Dulac–Cherkas function can exist, small cycles are counted through the displacement function.
//!
//! Field: ẋ = λx − y + p(x, y; q), ẏ = x + λy + s(x, y; q), p and s without terms of degree < 2 in (x, y), coefficients
//! polynomial in q = (q_1, …, q_m). λ ∈ [λ_lo, λ_hi] is a separate parameter (variable ℓ, expanded around 0);
//! q is expanded around the centre q_c of the box (variables ε = q − q_c).
//!
//! Polar coordinates (signed r): ṙ = λ r + Σ_{k≥2} r^k a_k(θ), θ̇ = 1 + Σ_{k≥2} r^{k−1} b_k(θ), dr/dθ = F(r, θ) = Σ_k f_k(θ) r^k.
//! Approximation p(θ, r0) = Σ_{j ≤ N} u_j(θ) r0^j, u_j ∈ Q[ℓ, q][θ, cos bθ, sin bθ] computed **exactly**
//! (integrals of θ^a cos bθ, θ^a sin bθ); truncated at j ≤ N in r0 and n ≤ Nℓ in ℓ; exact (not truncated) in q.
//! v1 (remainder "defect + Grönwall on the error + Cauchy", THEORIE-ROLLE §2): the defect δ = B(p) ∂_θ p − A(p) only has
//! terms outside the kept set; it is bounded on complex |r0| ≤ R'; the error e = r − p satisfies
//! |e(2π)| ≤ ε (Grönwall, bootstrap); e is holomorphic in r0, hence |∂^s e| ≤ s! ε / (R' − ρ)^s on [−ρ, ρ].
//! (v0, Cauchy remainder on the whole displacement: radius only 6·10⁻⁶ on case 63.)
//! Wall: σ ∂_r^s d_N(r, ℓ, q) − s! ε/(R' − ρ)^s − E_π > 0 on [−ρ, ρ] × [λ_lo, λ_hi] × ∏[qc_i − h_i, qc_i + h_i]
//! (exact Bernstein), s = 2k + 1, d_N = p(2π, ·) − r0.
//! Consequence (THEORIE-ROLLE, theorem R): every periodic orbit meeting the open disc of radius ρ0 = ρ e^{−2πC}
//! is a limit cycle contained in the disc of radius ρ; there are at most k of them (sum of multiplicities ≤ k).
use crate::arith::{Iv, Num};
use crate::poly::{Boite, Poly};
use crate::verdict::{positif_auto, Issue};
use rug::ops::Pow;
use rug::{Integer, Rational};
use std::collections::{BTreeMap, HashMap};

/// Monomial in (ℓ, ε_1, …, ε_m): exponents, ℓ first.
pub type Al = Vec<u8>;

/// Element of R[ℓ, ε][θ, cos bθ, sin bθ]: (a, kind, b, α) ↦ coefficient of θ^a · (cos bθ if kind 0, sin bθ if 1)
/// · ℓ^α0 ε^α'. Coefficients: intervals of doubles with directed rounding (`Iv`), so every computed value **contains**
/// the exact value; the widths go into the wall's margin. Key packed in a u64 (a: 8 bits, kind: 1,
/// b: 8, then 6 bits per exponent, at most 7 variables).
#[derive(Clone, Debug, Default)]
pub struct Trig {
    pub t: HashMap<u64, Iv>,
}

#[inline]
fn tasse(a: u16, g: u8, b: u16, al: &[u8]) -> u64 {
    debug_assert!(a < 256 && b < 256 && al.len() <= 7);
    let mut k = (a as u64) | ((g as u64) << 8) | ((b as u64) << 9);
    for (i, e) in al.iter().enumerate() {
        debug_assert!(*e < 64);
        k |= (*e as u64) << (17 + 6 * i);
    }
    k
}
#[inline]
fn detasse(k: u64, nal: usize) -> (u16, u8, u16, Al) {
    let a = (k & 0xff) as u16;
    let g = ((k >> 8) & 1) as u8;
    let b = ((k >> 9) & 0xff) as u16;
    let al = (0..nal).map(|i| ((k >> (17 + 6 * i)) & 63) as u8).collect();
    (a, g, b, al)
}
const MASQUE_AL: u64 = !((1u64 << 17) - 1);

/// Truncation limits: degree in ℓ ≤ lim.0, total degree in ε = q − q_c ≤ lim.1. The kept set is closed
/// downwards, so the defect of the series vanishes on it (THEORIE-ROLLE §2).
pub type Lim = (usize, usize);
pub const SANS: Lim = (usize::MAX, usize::MAX);
#[allow(dead_code)] // readable version of garde_k (THEORIE-ROLLE §2)
fn garde(al: &Al, lim: Lim) -> bool {
    (al[0] as usize) <= lim.0 && al[1..].iter().map(|&e| e as usize).sum::<usize>() <= lim.1
}
#[inline]
fn garde_k(k: u64, nal: usize, lim: Lim) -> bool {
    let l = ((k >> 17) & 63) as usize;
    let mut e = 0usize;
    for i in 1..nal {
        e += ((k >> (17 + 6 * i)) & 63) as usize;
    }
    l <= lim.0 && e <= lim.1
}

fn iv(q: &Rational) -> Iv {
    Iv::from_q(q)
}
fn iv_abs_haut(x: &Iv) -> Rational {
    Rational::from_f64(x.lo.abs().max(x.hi.abs())).unwrap()
}

impl Trig {
    pub fn zero() -> Self {
        Trig { t: HashMap::new() }
    }
    pub fn est_nul(&self) -> bool {
        self.t.is_empty()
    }
    pub fn nal(&self) -> usize {
        // number of variables (ℓ, ε): fixed by the caller; inferred if needed
        7
    }
    #[inline]
    fn ajoute_k(&mut self, k: u64, c: Iv) {
        if c.lo == 0.0 && c.hi == 0.0 {
            return;
        }
        let e = self.t.entry(k).or_insert(Iv { lo: 0.0, hi: 0.0 });
        *e = e.add(&c);
    }
    pub fn ajoute(&mut self, a: u16, g: u8, b: u16, al: Al, c: Iv) {
        if g == 1 && b == 0 {
            return;
        }
        self.ajoute_k(tasse(a, g, b, &al), c);
    }
    pub fn ajoute_q(&mut self, a: u16, g: u8, b: u16, al: Al, c: Rational) {
        if c != 0 {
            self.ajoute(a, g, b, al, iv(&c));
        }
    }
    pub fn constante(al: Al, c: Rational) -> Self {
        let mut z = Trig::zero();
        z.ajoute_q(0, 0, 0, al, c);
        z
    }
    pub fn plus(&mut self, o: &Trig) {
        for (k, c) in &o.t {
            self.ajoute_k(*k, *c);
        }
    }
    pub fn fois_q(&self, c: &Rational) -> Trig {
        let ci = iv(c);
        Trig { t: self.t.iter().map(|(k, x)| (*k, x.mul(&ci))).collect() }
    }
    /// Product truncated to the kept set `lim` (nal = number of variables ℓ, ε).
    pub fn fois_n(&self, o: &Trig, lim: Lim, nal: usize) -> Trig {
        let mut z = Trig::zero();
        let demi = Iv { lo: 0.5, hi: 0.5 };
        let v1: Vec<(u64, Iv)> = self.t.iter().map(|(k, c)| (*k, c.mul(&demi))).collect();
        let v2: Vec<(u64, Iv)> = o.t.iter().map(|(k, c)| (*k, *c)).collect();
        for (k1, c1) in &v1 {
            let (a1, g1, b1) = ((k1 & 0xff) as u16, ((k1 >> 8) & 1) as u8, ((k1 >> 9) & 0xff) as u16);
            let al1 = k1 & MASQUE_AL;
            for (k2, c2) in &v2 {
                let al = al1 + (k2 & MASQUE_AL); // no carry: exponents < 64 checked by garde
                if !garde_k(al, nal, lim) {
                    continue;
                }
                let (a2, g2, b2) = ((k2 & 0xff) as u16, ((k2 >> 8) & 1) as u8, ((k2 >> 9) & 0xff) as u16);
                let a = a1 + a2;
                let c = c1.mul(c2);
                let (s, d) = (b1 + b2, b1 as i32 - b2 as i32);
                let (dabs, neg) = (d.unsigned_abs() as u16, d < 0);
                let base = |g: u8, b: u16| -> u64 { (a as u64) | ((g as u64) << 8) | ((b as u64) << 9) | al };
                match (g1, g2) {
                    (0, 0) => {
                        z.ajoute_k(base(0, dabs), c);
                        z.ajoute_k(base(0, s), c);
                    }
                    (1, 1) => {
                        z.ajoute_k(base(0, dabs), c);
                        z.ajoute_k(base(0, s), c.neg());
                    }
                    (1, 0) => {
                        // sin b1 cos b2 = ½[sin(b1+b2) + sin(b1−b2)]
                        z.ajoute_k(base(1, s), c);
                        if dabs > 0 {
                            z.ajoute_k(base(1, dabs), if neg { c.neg() } else { c });
                        }
                    }
                    _ => {
                        // cos b1 sin b2 = ½[sin(b1+b2) − sin(b1−b2)]
                        z.ajoute_k(base(1, s), c);
                        if dabs > 0 {
                            z.ajoute_k(base(1, dabs), if neg { c } else { c.neg() });
                        }
                    }
                }
            }
        }
        z
    }
    /// ∫_0^θ, with intervals.
    pub fn integre(&self, nal: usize) -> Trig {
        let mut z = Trig::zero();
        for (k, c) in &self.t {
            let (a, g, b, al) = detasse(*k, nal);
            if b == 0 {
                z.ajoute(a + 1, 0, 0, al, c.mul(&iv(&Rational::from((1, a as u32 + 1)))));
                continue;
            }
            let mut prim = vec![];
            primitive(a, g, b, &Rational::from(1), &mut prim);
            for (a2, g2, b2, c2) in prim {
                let v = iv(&c2).mul(c);
                if a2 == 0 && g2 == 0 {
                    z.ajoute(0, 0, 0, al.clone(), v.neg());
                }
                z.ajoute(a2, g2, b2, al.clone(), v);
            }
        }
        z
    }
    /// Derivative in θ.
    pub fn derive(&self, nal: usize) -> Trig {
        let mut z = Trig::zero();
        for (k, c) in &self.t {
            let (a, g, b, al) = detasse(*k, nal);
            if a > 0 {
                z.ajoute(a - 1, g, b, al.clone(), c.mul(&Iv::from_i64(a as i64)));
            }
            if b > 0 {
                let cb = c.mul(&Iv::from_i64(b as i64));
                if g == 0 {
                    z.ajoute(a, 1, b, al, cb.neg());
                } else {
                    z.ajoute(a, 0, b, al, cb);
                }
            }
        }
        z
    }
    /// Bounds per (degree in ℓ, degree in ε): sup_{θ ∈ [0, 2π], |ε_i| ≤ h_i} |homogeneous part| (θ^a ≤ (2π̄)^a,
    /// |cos|, |sin| ≤ 1, |ε^α| ≤ h^α).
    pub fn normes(
        &self,
        nal: usize,
        nl: usize,
        nq: usize,
        deux_pi_haut: &Rational,
        h: &[Rational],
    ) -> Vec<Vec<Rational>> {
        let mut v = vec![vec![Rational::new(); nq + 1]; nl + 1];
        for (k, c) in &self.t {
            let (a, _g, _b, al) = detasse(*k, nal);
            let mut t = iv_abs_haut(c) * deux_pi_haut.clone().pow(a as i32);
            let mut de = 0usize;
            for (i, e) in al[1..].iter().enumerate() {
                t *= h[i].clone().pow(*e as i32);
                de += *e as usize;
            }
            v[al[0] as usize][de] += t;
        }
        v
    }
    /// Value at θ = 2π: (power of 2π, α) ↦ coefficient (interval).
    pub fn en_2pi(&self, nal: usize) -> BTreeMap<(u16, Al), Iv> {
        let mut z: BTreeMap<(u16, Al), Iv> = BTreeMap::new();
        for (k, c) in &self.t {
            let (a, g, _b, al) = detasse(*k, nal);
            if g == 1 {
                continue;
            }
            let e = z.entry((a, al)).or_insert(Iv { lo: 0.0, hi: 0.0 });
            *e = e.add(c);
        }
        z
    }
}

/// Antiderivative of θ^a (cos | sin)(bθ), b > 0, multiplied by `fac`.
fn primitive(a: u16, g: u8, b: u16, fac: &Rational, out: &mut Vec<(u16, u8, u16, Rational)>) {
    let bq = Rational::from(b as u32);
    if g == 0 {
        out.push((a, 1, b, Rational::from(fac / &bq)));
        if a > 0 {
            let f2 = -(fac * Rational::from(a as u32)) / &bq;
            primitive(a - 1, 1, b, &f2, out);
        }
    } else {
        out.push((a, 0, b, -Rational::from(fac / &bq)));
        if a > 0 {
            let f2 = fac * Rational::from(a as u32) / &bq;
            primitive(a - 1, 0, b, &f2, out);
        }
    }
}

/// Polynomial in q (exponents ↦ coefficient).
pub type PolQ = BTreeMap<Vec<usize>, Rational>;

/// Field: p, s as (i, j) ↦ polynomial in q (terms of degree i + j ≥ 2).
#[derive(Clone, Debug)]
pub struct Champ {
    pub m: usize,
    pub p: BTreeMap<(usize, usize), PolQ>,
    pub s: BTreeMap<(usize, usize), PolQ>,
}

/// c(q_c + ε) expanded in ε, stored as Al monomials (ℓ-exponent 0).
fn decale(c: &PolQ, qc: &[Rational], m: usize) -> Vec<(Al, Rational)> {
    let mut z: BTreeMap<Al, Rational> = BTreeMap::new();
    for (e, coef) in c {
        // Π (qc_i + ε_i)^{e_i}
        let mut termes: Vec<(Vec<u8>, Rational)> = vec![(vec![0; m], coef.clone())];
        for i in 0..m {
            let mut nv = vec![];
            for (al, x) in &termes {
                for k in 0..=e[i] {
                    let bin = Rational::from(crate::arith::binom(e[i], k));
                    let pw = qc[i].clone().pow((e[i] - k) as i32);
                    let mut al2 = al.clone();
                    al2[i] += k as u8;
                    nv.push((al2, Rational::from(x * &bin) * pw));
                }
            }
            termes = nv;
        }
        for (al, x) in termes {
            let mut k: Al = vec![0];
            k.extend(al);
            *z.entry(k).or_default() += x;
        }
    }
    z.into_iter().filter(|(_, c)| *c != 0).collect()
}

fn cos_sin_puissance(i: usize, j: usize, nal: usize) -> Trig {
    let z0: Al = vec![0; nal];
    let mut cs = Trig::zero();
    cs.ajoute_q(0, 0, 1, z0.clone(), Rational::from(1));
    let mut sn = Trig::zero();
    sn.ajoute_q(0, 1, 1, z0.clone(), Rational::from(1));
    let mut r = Trig::constante(z0, Rational::from(1));
    for _ in 0..i {
        r = r.fois_n(&cs, SANS, nal);
    }
    for _ in 0..j {
        r = r.fois_n(&sn, SANS, nal);
    }
    r
}

/// Exact expansion: u_j (j = 1..=N), polynomials in (ℓ ≤ Nℓ, ε ≤ Nq) with coefficients in (θ, cos, sin).
pub struct Developpement {
    pub n: usize,
    pub lim: Lim,
    pub nal: usize,
    pub kmax: usize,
    pub u: Vec<Trig>,
    /// a_k, b_k (polar, expanded in ε, not truncated)
    pub a: Vec<Trig>,
    pub b: Vec<Trig>,
    /// D_j (j = 0..=N): (power of 2π, α) ↦ rational, d_N = Σ D_j r0^j = p(2π, r0) − r0.
    pub d: Vec<BTreeMap<(u16, Al), Iv>>,
    /// g of the normal form (zero otherwise)
    pub g: Trig,
}

/// Exact expansion of the return map: r0-degree ≤ N, ℓ-degree ≤ Nℓ, ε-degree ≤ Nq (ε = q − q_c).
pub fn developper(ch: &Champ, qc: &[Rational], n: usize, nl: usize, nq: usize) -> Developpement {
    developper_fn(ch, qc, n, nl, nq, false)
}

/// Normal form of order 2. With r = s + g s², g' = a_2, g(0) = 0 and g(2π) = 0 (a_2 only has odd
/// harmonics), B(r) r' = A(r) becomes B̃(s) s' = Ã(s) with
///   B̃(s) = B(r)(1 + 2 g s),   Ã(s) = ℓ r + Σ a_k r^k − B(r) g' s².
/// The s² term of Ã equals ℓ g (order ℓ). The section θ = 0 is unchanged (s = r at θ = 0 and 2π): same
/// return map, hence the same displacement d.
fn forme_normale(a: &[Trig], b: &[Trig], nal: usize) -> (Vec<Trig>, Vec<Trig>, Trig) {
    let kmax = a.len() - 1;
    let g = a[2].integre(nal);
    for k in g.t.keys() {
        assert!(k & 0xff == 0, "a_2 de moyenne non nulle : terme séculaire");
    }
    // rk[k][i] = coefficient of s^i in r^k, r = s + g s²
    let deg = 2 * kmax;
    let mut rk: Vec<Vec<Trig>> = vec![vec![Trig::zero(); deg + 1]; kmax + 1];
    rk[0][0] = Trig::zero();
    rk[0][0].ajoute_q(0, 0, 0, vec![0; nal], Rational::from(1));
    for k in 1..=kmax {
        for i in 0..deg {
            if rk[k - 1][i].est_nul() {
                continue;
            }
            let x = rk[k - 1][i].clone();
            rk[k][i + 1].plus(&x);
            if i + 2 <= deg {
                let y = x.fois_n(&g, SANS, nal);
                rk[k][i + 2].plus(&y);
            }
        }
    }
    // B(r) = 1 + Σ b_k r^{k−1} in powers of s
    let mut bs: Vec<Trig> = vec![Trig::zero(); deg + 2];
    bs[0] = rk[0][0].clone();
    for k in 2..=kmax {
        if b[k].est_nul() {
            continue;
        }
        for i in 0..=deg {
            if !rk[k - 1][i].est_nul() {
                bs[i].plus(&b[k].fois_n(&rk[k - 1][i], SANS, nal));
            }
        }
    }
    // B̃ = B (1 + 2 g s)
    let deux_g = g.fois_q(&Rational::from(2));
    let mut bt: Vec<Trig> = bs.clone();
    for i in 0..=deg {
        if !bs[i].est_nul() {
            bt[i + 1].plus(&bs[i].fois_n(&deux_g, SANS, nal));
        }
    }
    // Ã = ℓ (s + g s²) + Σ a_k r^k − a_2 s² B(r)
    let mut at: Vec<Trig> = vec![Trig::zero(); deg + 3];
    {
        let mut lg = Trig::zero();
        for (k, c) in &g.t {
            lg.ajoute_k(k + (1u64 << 17), *c);
        }
        at[2].plus(&lg);
    }
    for k in 2..=kmax {
        if a[k].est_nul() {
            continue;
        }
        for i in 0..=deg {
            if !rk[k][i].est_nul() {
                at[i].plus(&a[k].fois_n(&rk[k][i], SANS, nal));
            }
        }
    }
    let ma2 = a[2].fois_q(&Rational::from(-1));
    for i in 0..=deg {
        if !bs[i].est_nul() {
            at[i + 2].plus(&ma2.fois_n(&bs[i], SANS, nal));
        }
    }
    // cleanup: zero coefficients (intervals containing 0 of width ~0) kept, harmless
    let mut kn = 2;
    for i in 2..at.len() {
        if !at[i].est_nul() {
            kn = kn.max(i);
        }
    }
    for i in 2..bt.len() {
        if !bt[i - 1].est_nul() {
            kn = kn.max(i);
        }
    }
    let mut a2v = vec![Trig::zero(); kn + 1];
    let mut b2v = vec![Trig::zero(); kn + 1];
    for k in 2..=kn {
        if k < at.len() {
            a2v[k] = at[k].clone();
        }
        if k - 1 < bt.len() {
            b2v[k] = bt[k - 1].clone();
        }
    }
    (a2v, b2v, g)
}

pub fn developper_fn(ch: &Champ, qc: &[Rational], n: usize, nl: usize, nq: usize, fn2: bool) -> Developpement {
    let m = ch.m;
    let nal = m + 1;
    let lim: Lim = (nl, nq);
    let z0: Al = vec![0; nal];
    let (a, b, g) = {
        let (a, b) = polaires(ch, qc);
        if fn2 && a.len() > 2 && !a[2].est_nul() {
            forme_normale(&a, &b, nal)
        } else {
            (a, b, Trig::zero())
        }
    };
    let kmax = a.len() - 1;
    // Recurrence on B(r) r' = A(r), B = 1 + Σ_k b_k r^{k−1}, A = ℓ r + Σ_k a_k r^k (only the powers r^k,
    // k ≤ kmax, occur: cost O(N² kmax) products). At order j:
    //   u_j' = ℓ u_j + Σ_k a_k [r^k]_j − Σ_k b_k [r^{k−1} r']_j, the brackets only using u_i, i < j.
    let mut u: Vec<Trig> = vec![Trig::zero(); n + 1];
    let mut up: Vec<Trig> = vec![Trig::zero(); n + 1];
    {
        let mut fact = Rational::from(1);
        for k in 0..=nl {
            if k > 0 {
                fact *= Rational::from(k as u32);
            }
            let mut al = z0.clone();
            al[0] = k as u8;
            u[1].ajoute_q(k as u16, 0, 0, al, Rational::from(1) / &fact);
        }
        up[1] = u[1].derive(nal);
    }
    // pw[k][j] = [r^k]_{r0^j}, k = 1..kmax
    let mut pw: Vec<Vec<Trig>> = vec![vec![Trig::zero(); n + 1]; kmax + 1];
    pw[1][1] = u[1].clone();
    for j in 2..=n {
        for k in 2..=kmax {
            if j < k {
                continue;
            }
            let mut s = Trig::zero();
            for i in 1..=(j - k + 1) {
                if !u[i].est_nul() && !pw[k - 1][j - i].est_nul() {
                    s.plus(&u[i].fois_n(&pw[k - 1][j - i], lim, nal));
                }
            }
            pw[k][j] = s;
        }
        let mut h = Trig::zero();
        for k in 2..=kmax {
            if !a[k].est_nul() && !pw[k][j].est_nul() {
                h.plus(&a[k].fois_n(&pw[k][j], lim, nal));
            }
            if !b[k].est_nul() && j >= k {
                // [r^{k−1} r']_j = Σ_i [r^{k−1}]_{j−i} u_i'
                let mut s = Trig::zero();
                for i in 1..=(j - (k - 1)) {
                    if !up[i].est_nul() && !pw[k - 1][j - i].est_nul() {
                        s.plus(&up[i].fois_n(&pw[k - 1][j - i], lim, nal));
                    }
                }
                if !s.est_nul() {
                    h.plus(&b[k].fois_n(&s, lim, nal).fois_q(&Rational::from(-1)));
                }
            }
        }
        // u_j' = ℓ u_j + h, u_j(0) = 0, by degree in ℓ
        let mut uj = Trig::zero();
        for dl in 0..=nl {
            let mut integrande = Trig::zero();
            for (k, c) in &h.t {
                if ((k >> 17) & 63) as usize == dl {
                    integrande.t.insert(*k, *c);
                }
            }
            if dl > 0 {
                for (k, c) in &uj.t {
                    if ((k >> 17) & 63) as usize == dl - 1 {
                        let k2 = k + (1u64 << 17);
                        let e = integrande.t.entry(k2).or_insert(Iv { lo: 0.0, hi: 0.0 });
                        *e = e.add(c);
                    }
                }
            }
            uj.plus(&integrande.integre(nal));
        }
        if std::env::var("GDEG_DEBUG").is_ok() {
            let tmax = uj.t.keys().map(|k| k & 0xff).max().unwrap_or(0);
            let larg = uj.t.values().map(|c| c.hi - c.lo).fold(0.0f64, f64::max);
            eprintln!("j {} termes {} theta^max {} largeur max {:e} h {}", j, uj.t.len(), tmax, larg, h.t.len());
        }
        up[j] = uj.derive(nal);
        u[j] = uj;
        pw[1][j] = u[j].clone();
    }
    let mut d: Vec<BTreeMap<(u16, Al), Iv>> = vec![BTreeMap::new(); n + 1];
    for j in 1..=n {
        d[j] = u[j].en_2pi(nal);
    }
    let e = d[1].entry((0, z0)).or_insert(Iv { lo: 0.0, hi: 0.0 });
    *e = e.sub(&Iv::from_i64(1));
    Developpement { n, lim, nal, kmax, u, a, b, d, g }
}

/// a_k = cos p_k + sin s_k; b_k = cos s_k − sin p_k (homogeneous of degree k in (cos, sin)), coefficients in ε = q − q_c.
fn polaires(ch: &Champ, qc: &[Rational]) -> (Vec<Trig>, Vec<Trig>) {
    let m = ch.m;
    let nal = m + 1;
    let kmax = ch.p.keys().chain(ch.s.keys()).map(|(i, j)| i + j).max().unwrap_or(2);
    let mut a: Vec<Trig> = vec![Trig::zero(); kmax + 1];
    let mut b: Vec<Trig> = vec![Trig::zero(); kmax + 1];
    let cs = cos_sin_puissance(1, 0, nal);
    let sn = cos_sin_puissance(0, 1, nal);
    for (lequel, poly) in [(0, &ch.p), (1, &ch.s)] {
        for ((i, j), c) in poly {
            assert!(i + j >= 2, "termes de degré ≥ 2 seulement (partie linéaire fixée)");
            let mut mon = Trig::zero();
            for (al, x) in decale(c, qc, m) {
                mon.ajoute_q(0, 0, 0, al, x);
            }
            let base = cos_sin_puissance(*i, *j, nal).fois_n(&mon, SANS, nal);
            let k = i + j;
            if lequel == 0 {
                a[k].plus(&base.fois_n(&cs, SANS, nal));
                b[k].plus(&base.fois_n(&sn, SANS, nal).fois_q(&Rational::from(-1)));
            } else {
                a[k].plus(&base.fois_n(&sn, SANS, nal));
                b[k].plus(&base.fois_n(&cs, SANS, nal));
            }
        }
    }
    (a, b)
}

/// π to within 10⁻⁵⁰ (rational value and error bound).
pub fn pi_rationnel() -> (Rational, Rational) {
    let s = "314159265358979323846264338327950288419716939937510";
    let num: Integer = s.parse().unwrap();
    let den = Integer::from(10).pow(50);
    (Rational::from((num, den)), Rational::from((1, Integer::from(10).pow(50))))
}

/// Rational upper bound of e^x, x ≥ 0.
pub fn exp_majorant(x: &Rational) -> Rational {
    assert!(*x >= 0);
    let mut s = Rational::from(1);
    let mut t = Rational::from(1);
    let mut k = 1u32;
    loop {
        t = t * x / Rational::from(k);
        s += &t;
        k += 1;
        if k + 1 > x.clone() * Rational::from(2) && t < Rational::from((1, 1_000_000_000_000u64)) {
            let reste = Rational::from(&t * x) / Rational::from(k) / (Rational::from(1) - (x / Rational::from(k + 1)));
            return s + reste;
        }
    }
}

/// Upward rounding of a positive rational to a denominator 2^40 (keeps sizes small; upper bounds only).
fn haut(x: &Rational) -> Rational {
    // upper bound of x with 48 significant bits (relative): an absolute 2^−40 grid created an error floor ≈ 1e−11
    if x.cmp0() == std::cmp::Ordering::Equal {
        return Rational::new();
    }
    let e = x.numer().significant_bits() as i64 - x.denom().significant_bits() as i64;
    let s = 48 - e;
    let (num, den) = if s >= 0 {
        (Integer::from(x.numer() << (s as u32)), x.denom().clone())
    } else {
        (x.numer().clone(), Integer::from(x.denom() << ((-s) as u32)))
    };
    let (q, r) = num.div_rem_floor(den);
    let q = if r == 0 { q } else { q + 1 };
    if s >= 0 {
        Rational::from((q, Integer::from(1) << (s as u32)))
    } else {
        Rational::from(q << ((-s) as u32))
    }
}

/// Table of upper bounds indexed by (power of r0, power of ℓ, degree in ε); h^α already included.
type Tab = Vec<Vec<Vec<Rational>>>;

fn tab_zero(j: usize, l: usize, e: usize) -> Tab {
    vec![vec![vec![Rational::new(); e]; l]; j]
}

fn conv(x: &Tab, y: &Tab) -> Tab {
    let (j1, l1, e1) = (x.len(), x[0].len(), x[0][0].len());
    let (j2, l2, e2) = (y.len(), y[0].len(), y[0][0].len());
    let mut z = tab_zero(j1 + j2 - 1, l1 + l2 - 1, e1 + e2 - 1);
    for a in 0..j1 {
        for b in 0..l1 {
            for c in 0..e1 {
                if x[a][b][c] == 0 {
                    continue;
                }
                for a2 in 0..j2 {
                    for b2 in 0..l2 {
                        for c2 in 0..e2 {
                            if y[a2][b2][c2] != 0 {
                                z[a + a2][b + b2][c + c2] += Rational::from(&x[a][b][c] * &y[a2][b2][c2]);
                            }
                        }
                    }
                }
            }
        }
    }
    for p in z.iter_mut() {
        for q in p.iter_mut() {
            for v in q.iter_mut() {
                if *v != 0 {
                    *v = haut(v);
                }
            }
        }
    }
    z
}

/// Σ T[j][n][e] R'^j λmax^n (or, if `derivee`, Σ j T[j][n][e] R'^{j−1} λmax^n), over the kept indices
/// (hors = false) or outside the kept set (hors = true).
fn evalue_d(
    t: &Tab,
    r: &Rational,
    l: &Rational,
    garde3: Option<(usize, usize, usize)>,
    hors: bool,
    derivee: bool,
) -> Rational {
    let mut s = Rational::new();
    for (j, p) in t.iter().enumerate() {
        for (nn, q) in p.iter().enumerate() {
            for (e, v) in q.iter().enumerate() {
                if *v == 0 {
                    continue;
                }
                if let Some((n, nl, nq)) = garde3 {
                    let g = j <= n && nn <= nl && e <= nq;
                    if g == hors {
                        continue;
                    }
                }
                let lp = l.clone().pow(nn as i32);
                if derivee {
                    if j > 0 {
                        s += (v * r.clone().pow((j - 1) as i32)) * lp * Rational::from(j as u32);
                    }
                } else {
                    s += (v * r.clone().pow(j as i32)) * lp;
                }
            }
        }
    }
    s
}
fn evalue(t: &Tab, r: &Rational, l: &Rational, garde3: Option<(usize, usize, usize)>, hors: bool) -> Rational {
    evalue_d(t, r, l, garde3, hors, false)
}

fn ajoute_tab(acc: &mut Tab, t: &Tab) {
    let (j, l, e) = (acc.len().max(t.len()), acc[0].len().max(t[0].len()), acc[0][0].len().max(t[0][0].len()));
    acc.resize(j, vec![vec![Rational::new(); e]; l]);
    for p in acc.iter_mut() {
        p.resize(l, vec![Rational::new(); e]);
        for q in p.iter_mut() {
            q.resize(e, Rational::new());
        }
    }
    for (a, p) in t.iter().enumerate() {
        for (b, q) in p.iter().enumerate() {
            for (c, v) in q.iter().enumerate() {
                acc[a][b][c] += v;
            }
        }
    }
}

/// Upper bound of the error |r(2π; r0) − p(2π, r0)| for complex |r0| ≤ R', real λ, |λ| ≤ λmax, real q in the box.
pub struct Erreur {
    pub eps: Rational,
    pub defaut: Rational,
    pub pbar: Rational,
    pub rbar: Rational,
    pub l_g: Rational,
    pub b_min: Rational,
}

/// Table (j = 0, ℓ = 0, ε) of a polar coefficient a_k or b_k.
fn tab_coef(t: &Trig, nal: usize, nqmax: usize, deux_pi_haut: &Rational, h: &[Rational]) -> Tab {
    let nlm = t.t.keys().map(|k| ((k >> 17) & 63) as usize).max().unwrap_or(0);
    let v = t.normes(nal, nlm, nqmax, deux_pi_haut, h);
    let mut z = tab_zero(1, nlm + 1, nqmax + 1);
    for l in 0..=nlm {
        for e in 0..=nqmax {
            z[0][l][e] = haut(&v[l][e]);
        }
    }
    z
}

/// Σ_{ℓ, e} T[0][ℓ][e] λmax^ℓ (scalar norm on the box).
fn somme_tab(t: &Tab, lmax: &Rational) -> Rational {
    let mut s = Rational::new();
    for (l, q) in t[0].iter().enumerate() {
        let w = lmax.clone().pow(l as i32);
        for v in q {
            s += Rational::from(v * &w);
        }
    }
    s
}

fn degre_eps(t: &Trig, nal: usize) -> usize {
    t.t.keys().map(|k| (1..nal).map(|i| ((k >> (17 + 6 * i)) & 63) as usize).sum::<usize>()).max().unwrap_or(0)
}

pub fn borne_erreur(dev: &Developpement, h: &[Rational], lmax: &Rational, rc: &Rational) -> Option<Erreur> {
    let (n, (nl, nq), kmax, nal) = (dev.n, dev.lim, dev.kmax, dev.nal);
    let (pi, epi) = pi_rationnel();
    let deux_pi_haut = Rational::from(2) * Rational::from(&pi + &epi);
    // upper bounds of p and ∂_θ p
    let mut tp: Tab = tab_zero(n + 1, nl + 1, nq + 1);
    let mut tpp: Tab = tab_zero(n + 1, nl + 1, nq + 1);
    for j in 1..=n {
        let v = dev.u[j].normes(nal, nl, nq, &deux_pi_haut, h);
        let vp = dev.u[j].derive(nal).normes(nal, nl, nq, &deux_pi_haut, h);
        for k in 0..=nl {
            for e in 0..=nq {
                tp[j][k][e] = haut(&v[k][e]);
                tpp[j][k][e] = haut(&vp[k][e]);
            }
        }
    }
    // a_k, b_k: tables in ε (not truncated) and scalar sup norms on the box
    let mut ta: Vec<Tab> = vec![];
    let mut tb: Vec<Tab> = vec![];
    let mut ak = vec![Rational::new(); kmax + 1];
    let mut bk = vec![Rational::new(); kmax + 1];
    for k in 0..=kmax {
        ta.push(tab_coef(&dev.a[k], nal, degre_eps(&dev.a[k], nal), &deux_pi_haut, h));
        tb.push(tab_coef(&dev.b[k], nal, degre_eps(&dev.b[k], nal), &deux_pi_haut, h));
        ak[k] = somme_tab(&ta[k], lmax);
        bk[k] = somme_tab(&tb[k], lmax);
    }
    let g3 = Some((n, nl, nq));
    // defect δ = p' + Σ_k b_k p^{k−1} p' − ℓ p − Σ_k a_k p^k: only the indices outside the kept set count
    let mut puiss: Vec<Tab> = vec![{
        let mut u = tab_zero(1, 1, 1);
        u[0][0][0] = Rational::from(1);
        u
    }];
    for k in 1..=kmax {
        let x = conv(&puiss[k - 1], &tp);
        puiss.push(x);
    }
    let mut tdef: Tab = tab_zero(n + 1, nl + 2, nq + 1);
    for j in 0..=n {
        for k in 0..=nl {
            for e in 0..=nq {
                tdef[j][k + 1][e] = tp[j][k][e].clone();
            }
        }
    }
    for k in 2..=kmax {
        if ak[k] != 0 {
            ajoute_tab(&mut tdef, &conv(&ta[k], &puiss[k]));
        }
        if bk[k] != 0 {
            ajoute_tab(&mut tdef, &conv(&tb[k], &conv(&puiss[k - 1], &tpp)));
        }
    }
    let defaut = haut(&evalue_d(&tdef, rc, lmax, g3, true, false));
    let defaut_r = haut(&evalue_d(&tdef, rc, lmax, g3, true, true));
    let pbar = haut(&evalue(&tp, rc, lmax, None, false));
    let ppbar = haut(&evalue(&tpp, rc, lmax, None, false));
    // Φ̃ = ∂_{r0} p = u_1 + Σ_{j≥2} j u_j r0^{j−1}; |u_1 − 1| ≤ η = Σ_{k=1}^{Nℓ} (2π λmax)^k / k!
    let mut eta = Rational::new();
    {
        let x = Rational::from(&deux_pi_haut * lmax);
        let mut t = Rational::from(1);
        for k in 1..=nl {
            t = t * &x / Rational::from(k as u32);
            eta += &t;
        }
    }
    if std::env::var("GDEG_DEBUG").is_ok() {
        for j in 2..=n.min(6) {
            let nu: f64 = tp[j][0][0].to_f64();
            let mut sup = 0.0f64;
            for i in 0..=2000 {
                let th = 2.0 * std::f64::consts::PI * (i as f64) / 2000.0;
                let mut v = 0.0;
                for (k, c) in &dev.u[j].t {
                    let (a, g, b, al) = detasse(*k, nal);
                    if al.iter().any(|&x| x != 0) {
                        continue;
                    }
                    let tr = if g == 0 { (b as f64 * th).cos() } else { (b as f64 * th).sin() };
                    v += 0.5 * (c.lo + c.hi) * th.powi(a as i32) * tr;
                }
                sup = sup.max(v.abs());
            }
            eprintln!("norme j {} : somme {:e} (tous ℓ, ε) ; sup θ à ℓ = ε = 0 : {:e}", j, nu, sup);
        }
    }
    let mut tp2 = tp.clone();
    tp2[1] = vec![vec![Rational::new(); nq + 1]; nl + 1];
    let queue_phi = haut(&evalue_d(&tp2, rc, lmax, None, false, true));
    let phimin = Rational::from(1) - &eta - &queue_phi;
    let phimax = haut(&(Rational::from(1) + &eta + &queue_phi));
    if std::env::var("GDEG_DEBUG").is_ok() {
        eprintln!(
            "eta {:e} queue_phi {:e} defaut {:e} defaut_r {:e} pbar {:e} ppbar {:e}",
            eta.to_f64(),
            queue_phi.to_f64(),
            defaut.to_f64(),
            defaut_r.to_f64(),
            pbar.to_f64(),
            ppbar.to_f64()
        );
    }
    if phimin <= Rational::from((1, 10)) {
        return None;
    }
    // Variation of constants (THEORIE-ROLLE §2): e = Φ̃ w, w(0) = 0,
    //   |w'| ≤ [K |e|² + δ̄/b_min + δ̄_r |w|/b_min] / φ_min,  |e| ≤ Φ_max |w|,
    //   K = (½ A'' + ½ B'' P̄')/b_min + L_G B'/b_min² on |r| ≤ R̄ = P̄ + Φ_max W.
    // Bootstrap: f(W) = 2π/φ_min [K Φ_max² W² + (δ̄ + δ̄_r W)/b_min] < W ⇒ |w| ≤ W on [0, 2π].
    let f = |w: &Rational| -> Option<(Rational, Rational, Rational, Rational)> {
        let rbar = &pbar + Rational::from(&phimax * w);
        let (mut beta, mut lg, mut b1, mut a2, mut b2) =
            (Rational::new(), lmax.clone(), Rational::new(), Rational::new(), Rational::new());
        for k in 2..=kmax {
            let rk = |e: i32| -> Rational {
                if e < 0 {
                    Rational::new()
                } else {
                    rbar.clone().pow(e)
                }
            };
            beta += &bk[k] * rk(k as i32 - 1);
            lg += (&ak[k] * Rational::from(k as u32)) * rk(k as i32 - 1);
            b1 += (&bk[k] * Rational::from((k - 1) as u32)) * rk(k as i32 - 2);
            a2 += (&ak[k] * Rational::from((k * (k - 1)) as u32)) * rk(k as i32 - 2);
            if k >= 3 {
                b2 += (&bk[k] * Rational::from(((k - 1) * (k - 2)) as u32)) * rk(k as i32 - 3);
            }
        }
        lg += Rational::from(&ppbar * &b1);
        if beta >= 1 {
            return None;
        }
        let bmin = Rational::from(1) - &beta;
        let kk = (Rational::from(&a2 / 2) + Rational::from(&b2 * &ppbar) / 2) / &bmin
            + Rational::from(&lg * &b1) / Rational::from(&bmin * &bmin);
        let e = Rational::from(&phimax * w);
        let val = Rational::from(&deux_pi_haut / &phimin)
            * (Rational::from(&kk * &e) * &e + (&defaut + Rational::from(&defaut_r * w)) / &bmin);
        Some((haut(&val), rbar, lg, bmin))
    };
    let mut w = Rational::new();
    for _ in 0..80 {
        let (nouveau, rbar, lg, bmin) = f(&w)?;
        if std::env::var("GDEG_DEBUG").is_ok() {
            eprintln!(
                "defaut {:e} defaut_r {:e} pbar {:e} ppbar {:e} phi [{:e}, {:e}] rbar {:e} lg {:e} W {:e} -> {:e}",
                defaut.to_f64(),
                defaut_r.to_f64(),
                pbar.to_f64(),
                ppbar.to_f64(),
                phimin.to_f64(),
                phimax.to_f64(),
                rbar.to_f64(),
                lg.to_f64(),
                w.to_f64(),
                nouveau.to_f64()
            );
        }
        if w > 0 && nouveau < w {
            // f increasing in W: from f(W) < W we get |w| ≤ f(W) on [0, 2π]. Tighten while f(W') < W'
            // remains true for W' = f(W) (each W' is then a valid a priori bound), then ε = Φ_max f(W').
            let (mut wb, mut fb, mut extra) = (w.clone(), nouveau, (rbar, lg, bmin));
            for _ in 0..30 {
                match f(&fb) {
                    Some((f2, r2, l2, b2)) if f2 < fb => {
                        wb = fb;
                        fb = f2;
                        extra = (r2, l2, b2);
                    }
                    _ => break,
                }
            }
            let _ = wb;
            let eps = haut(&Rational::from(&phimax * &fb));
            return Some(Erreur { eps, defaut, pbar, rbar: extra.0, l_g: extra.1, b_min: extra.2 });
        }
        w = haut(&(nouveau * Rational::from(2)));
        if w > 1 {
            return None;
        }
    }
    None
}

/// Wall parameters.
pub struct Mur {
    pub k: usize,
    pub n: usize,
    pub nl: usize,
    pub nq: usize,
    pub rc: Rational,  // R': complex radius in r0
    pub rho: Rational, // ρ < R'
    pub prof: usize,
    pub prof_exact: usize,
    /// normal form of order 2: r = s + g(θ) s², g = ∫_0^θ a_2 (a_2 has zero mean)
    pub fn2: bool,
}

pub struct RapportMur {
    pub ok: bool,
    pub signe: i32,
    pub rho: Rational,
    pub rho0: Rational,
    /// G ≥ sup|g| (normal form) and radius of the guaranteed disc in the original coordinate r: ρ0 (1 − G ρ0)
    pub gsup: Rational,
    pub rho0_r: Rational,
    pub c: Rational,
    pub eps: Rational,
    pub defaut: Rational,
    pub reste: Rational,
    pub erreur_pi: Rational,
    pub issue: String,
    pub cellules: usize,
    pub valeur_centre: f64,
    pub coeffs: Vec<String>,
    pub secondes_serie: f64,
}

fn vide(issue: &str) -> RapportMur {
    RapportMur {
        ok: false,
        signe: 0,
        rho: Rational::new(),
        rho0: Rational::new(),
        gsup: Rational::new(),
        rho0_r: Rational::new(),
        c: Rational::new(),
        eps: Rational::new(),
        defaut: Rational::new(),
        reste: Rational::new(),
        erreur_pi: Rational::new(),
        issue: issue.into(),
        cellules: 0,
        valeur_centre: 0.0,
        coeffs: vec![],
        secondes_serie: 0.0,
    }
}

/// Check the wall on the box: λ ∈ [lam.0, lam.1], q ∈ ∏[qc_i − h_i, qc_i + h_i].
pub fn verifier(ch: &Champ, qc: &[Rational], h: &[Rational], lam: (&Rational, &Rational), mur: &Mur) -> RapportMur {
    let m = ch.m;
    let s = 2 * mur.k + 1;
    assert!(mur.n >= s, "N ≥ 2k + 1");
    assert!(mur.rho < mur.rc, "ρ < R'");
    let lmax = std::cmp::max(lam.0.clone().abs(), lam.1.clone().abs());
    let t0 = std::time::Instant::now();
    let dev = developper_fn(ch, qc, mur.n, mur.nl, mur.nq, mur.fn2);
    let secondes_serie = t0.elapsed().as_secs_f64();
    let err = match borne_erreur(&dev, h, &lmax, &mur.rc) {
        Some(e) => e,
        None => {
            let mut r = vide("amorçage de l'erreur impossible : R' trop grand ou N trop petit");
            r.secondes_serie = secondes_serie;
            return r;
        }
    };
    let mut fs = Integer::from(1);
    for i in 1..=s {
        fs *= i as u64;
    }
    let reste = haut(&((&err.eps * Rational::from(fs)) / Rational::from(&mur.rc - &mur.rho).pow(s as i32)));
    let (pi, epi) = pi_rationnel();
    let (pi_lo, pi_hi) = (Rational::from(&pi - &epi), Rational::from(&pi + &epi));
    let rho = mur.rho.clone();
    let nvar = m + 2;
    let mut mons: BTreeMap<Vec<usize>, Rational> = BTreeMap::new();
    let mut erreur_pi = Rational::new();
    let bornes: Vec<Rational> =
        std::iter::once(rho.clone()).chain(std::iter::once(lmax.clone())).chain(h.iter().cloned()).collect();
    let mut coeffs_txt = vec![];
    for j in s..=mur.n {
        let mut fac = Integer::from(1);
        for i in (j - s + 1)..=j {
            fac *= i as u64;
        }
        for ((a, al), c) in &dev.d[j] {
            let pa = Rational::from(2 * &pi).pow(*a as i32);
            let p_lo = Rational::from(2 * &pi_lo).pow(*a as i32);
            let p_hi = Rational::from(2 * &pi_hi).pow(*a as i32);
            let errp = std::cmp::max(Rational::from(&p_hi - &pa), Rational::from(&pa - &p_lo));
            // c ∈ [lo, hi]: exact midpoint + radius in the margin
            let (lo, hi) = (Rational::from_f64(c.lo).unwrap(), Rational::from_f64(c.hi).unwrap());
            let mil = Rational::from(&lo + &hi) / 2;
            let ray = Rational::from(&hi - &lo) / 2;
            let coef = Rational::from(&mil * &pa) * Rational::from(fac.clone());
            let mut e = vec![j - s];
            e.extend(al.iter().map(|&x| x as usize));
            let mut bm = Rational::from(1);
            for (v, ex) in bornes.iter().zip(&e) {
                bm *= v.clone().pow(*ex as i32);
            }
            erreur_pi += (iv_abs_haut(c) * &errp + ray * &p_hi) * Rational::from(fac.clone()) * bm;
            *mons.entry(e).or_default() += coef;
        }
        if j == s {
            for ((a, al), c) in &dev.d[j] {
                if al.iter().all(|&x| x == 0) {
                    coeffs_txt.push(format!("D_{} : (2π)^{} · [{:e}, {:e}]", j, a, c.lo, c.hi));
                }
            }
        }
    }
    mons.retain(|_, c| *c != 0);
    let v0 = mons.get(&vec![0; nvar]).cloned().unwrap_or_default();
    let signe = if v0 > 0 {
        1
    } else if v0 < 0 {
        -1
    } else {
        0
    };
    // real confinement: C = (λmax + Σ A_k ρ^{k−1}) / (1 − Σ B_k ρ^{k−1}); ρ0 = ρ e^{−2πC}
    let deux_pi_haut = Rational::from(2) * Rational::from(&pi + &epi);
    let (mut beta, mut num) = (Rational::new(), lmax.clone());
    for k in 2..=dev.kmax {
        let pk = rho.clone().pow((k - 1) as i32);
        let na = somme_tab(&tab_coef(&dev.a[k], dev.nal, degre_eps(&dev.a[k], dev.nal), &deux_pi_haut, h), &lmax);
        let nb = somme_tab(&tab_coef(&dev.b[k], dev.nal, degre_eps(&dev.b[k], dev.nal), &deux_pi_haut, h), &lmax);
        beta += Rational::from(&nb * &pk);
        num += Rational::from(&na * &pk);
    }
    let mut rap = vide("");
    rap.secondes_serie = secondes_serie;
    rap.signe = signe;
    rap.rho = rho.clone();
    rap.eps = err.eps.clone();
    rap.defaut = err.defaut.clone();
    rap.reste = reste.clone();
    rap.erreur_pi = erreur_pi.clone();
    rap.valeur_centre = v0.to_f64();
    rap.coeffs = coeffs_txt;
    if beta >= Rational::from((1, 2)) {
        rap.issue = "θ̇ non minoré sur le disque ρ (β ≥ 1/2)".into();
        return rap;
    }
    let c = haut(&(num / (Rational::from(1) - beta)));
    rap.c = c.clone();
    let x = Rational::from(&deux_pi_haut * &c);
    rap.rho0 = &rho / exp_majorant(&x);
    // Original coordinate (normal form r = s + g s²): |r| ≥ |s|(1 − G|s|), increasing for |s| ≤ 1/(2G).
    // If 2Gρ < 1, every point of D_r(ρ0 (1 − G ρ0)) has its preimage in D_s(ρ0).
    {
        let gs = dev.g.normes(dev.nal, 0, degre_eps(&dev.g, dev.nal), &deux_pi_haut, h)[0]
            .iter()
            .fold(Rational::new(), |a, x| a + x);
        let gs = haut(&gs);
        if (2 * Rational::from(&gs * &rho)) >= 1 {
            rap.issue = "forme normale : 2 G ρ ≥ 1".into();
            return rap;
        }
        rap.rho0_r = &rap.rho0 * (1 - Rational::from(&gs * &rap.rho0));
        rap.gsup = gs;
    }
    if signe == 0 {
        rap.issue = "valeur nulle au centre : k trop petit (ou centre)".into();
        return rap;
    }
    let mut degv = vec![0usize; nvar];
    for e in mons.keys() {
        for (i, x) in e.iter().enumerate() {
            degv[i] = degv[i].max(*x);
        }
    }
    let marge = Rational::from(&reste + &erreur_pi);
    let mut liste: Vec<(Vec<usize>, Rational)> =
        mons.iter().map(|(e, c)| (e.clone(), Rational::from(c * signe))).collect();
    liste.push((vec![0; nvar], -marge));
    let poly = Poly::<Rational>::depuis_monomes(degv, &liste);
    let mut boite: Boite = vec![(-rho.clone(), rho.clone()), (lam.0.clone(), lam.1.clone())];
    for hi in h {
        boite.push((-hi.clone(), hi.clone()));
    }
    let (ri, re) = positif_auto(&poly, &boite, mur.prof, mur.prof_exact);
    let fin = re.as_ref().unwrap_or(&ri);
    rap.cellules = ri.cellules_testees + re.as_ref().map_or(0, |r| r.cellules_testees);
    rap.ok = fin.issue == Issue::Prouve;
    rap.issue = match &fin.issue {
        Issue::Prouve => "prouve".into(),
        Issue::NonConclu => "non_conclu".into(),
        Issue::Faux { temoin } => format!("faux en {:?}", temoin.iter().map(|x| x.to_f64()).collect::<Vec<_>>()),
    };
    rap
}

/// Staircase hole inscribed in the disc of radius `rh`: H = ∪_i [−a_i, a_i] × [−b_i, b_i], (a_i, b_i) rounded
/// down (rationals with denominator 2^20) on the circle at angles φ_i = (i + ½)(π/2)/(K + 1). Returns the
/// closed rectangular charts whose union is [−R0, R0]² minus the interior of H, plus the four charts at infinity,
/// and the corners (a_i, b_i). H is connected, contains 0 and lies in the closed disc of radius rh.
pub fn cartes_escalier(
    r0: &Rational,
    rh: f64,
    marches: usize,
) -> (Vec<(String, crate::dulac::Carte)>, Vec<(Rational, Rational)>) {
    use crate::dulac::Carte;
    let den = (1u64 << 20) as f64;
    let bas = |x: f64| Rational::from(((x * den).floor() as i64, 1u64 << 20));
    let k1 = marches + 1;
    let mut coins = vec![];
    for i in 0..k1 {
        let phi = (i as f64 + 0.5) * std::f64::consts::FRAC_PI_2 / k1 as f64;
        // relative margin 1e-9 for the floating-point rounding of cos, sin
        coins.push((bas(rh * phi.cos() * (1.0 - 1e-9)), bas(rh * phi.sin() * (1.0 - 1e-9))));
    }
    for (a, b) in &coins {
        let r2 = Rational::from(a * a) + Rational::from(b * b);
        let rq = Rational::from_f64(rh).unwrap();
        assert!(r2 <= Rational::from(&rq * &rq), "coin hors du disque");
    }
    let m = Rational::from(-r0);
    let neg = |x: &Rational| Rational::from(-x);
    let mut v: Vec<(String, Carte)> = vec![];
    let a0 = coins[0].0.clone();
    v.push(("bande_g".into(), Carte::Rect { x0: m.clone(), x1: neg(&a0), y0: m.clone(), y1: r0.clone() }));
    v.push(("bande_d".into(), Carte::Rect { x0: a0.clone(), x1: r0.clone(), y0: m.clone(), y1: r0.clone() }));
    for i in 0..k1 {
        let (ai, bi) = &coins[i];
        let lo = if i + 1 < k1 { coins[i + 1].0.clone() } else { Rational::new() };
        // columns |x| ∈ [lo, a_i], |y| ≥ b_i (the central column x ∈ [−a_K, a_K] in one piece)
        let cols: Vec<(Rational, Rational)> =
            if i + 1 < k1 { vec![(lo.clone(), ai.clone()), (neg(ai), neg(&lo))] } else { vec![(neg(ai), ai.clone())] };
        for (j, (x0, x1)) in cols.into_iter().enumerate() {
            v.push((
                format!("marche_{}_{}_h", i, j),
                Carte::Rect { x0: x0.clone(), x1: x1.clone(), y0: bi.clone(), y1: r0.clone() },
            ));
            v.push((format!("marche_{}_{}_b", i, j), Carte::Rect { x0, x1, y0: m.clone(), y1: neg(bi) }));
        }
    }
    for (nom, ax, sg) in [("inf_x+", true, 1), ("inf_x-", true, -1), ("inf_y+", false, 1), ("inf_y-", false, -1)] {
        v.push((nom.into(), Carte::Infini { axe_x: ax, signe: sg, r0: r0.clone() }));
    }
    (v, coins)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn champ_hopf() -> Champ {
        // ẋ = λx − y − x(x² + y²), ẏ = x + λy − y(x² + y²): ṙ = λr − r³, θ̇ = 1
        let mut p = BTreeMap::new();
        let mut s = BTreeMap::new();
        let un = |c: i64| -> PolQ {
            let mut z = PolQ::new();
            z.insert(vec![], Rational::from(c));
            z
        };
        p.insert((3, 0), un(-1));
        p.insert((1, 2), un(-1));
        s.insert((2, 1), un(-1));
        s.insert((0, 3), un(-1));
        Champ { m: 0, p, s }
    }

    #[test]
    fn integrale_et_derivee_trig() {
        // ∫_0^θ t cos t = θ sin θ + cos θ − 1
        let mut x = Trig::zero();
        x.ajoute_q(1, 0, 1, vec![0], Rational::from(1));
        let i = x.integre(1);
        let att = [((1u16, 1u8, 1u16), 1.0), ((0, 0, 1), 1.0), ((0, 0, 0), -1.0)];
        assert_eq!(i.t.len(), 3);
        for ((a, g, b), v) in att {
            let c = i.t[&tasse(a, g, b, &[0])];
            assert!(c.lo <= v && v <= c.hi);
        }
        let d = i.derive(1);
        let c = d.t[&tasse(1, 0, 1, &[0])];
        assert!(c.lo <= 1.0 && 1.0 <= c.hi);
    }

    #[test]
    fn hopf_series() {
        // ṙ = λr − r³ at λ = 0: r = r0 / sqrt(1 + 2 r0² θ) ⇒ P = r0 − 2π r0³ + 6π² r0⁵ − …
        let ch = champ_hopf();
        let d = developper(&ch, &[], 7, 3, 0);
        let c3 = d.d[3][&(1, vec![0])];
        assert!(c3.lo <= -1.0 && -1.0 <= c3.hi);
        let c5 = d.d[5][&(2, vec![0])];
        assert!(c5.lo <= 1.5 && 1.5 <= c5.hi);
        let c1 = d.d[1][&(1, vec![1])];
        assert!(c1.lo <= 1.0 && 1.0 <= c1.hi);
        for j in [2usize, 4, 6] {
            assert!(d.d[j].values().all(|c| c.lo <= 0.0 && 0.0 <= c.hi));
        }
    }

    #[test]
    fn mur_hopf_k1() {
        let ch = champ_hopf();
        let lam = (Rational::from((-1, 100)), Rational::from((1, 100)));
        let mur = Mur {
            k: 1,
            n: 15,
            nl: 4,
            nq: 0,
            rc: Rational::from((1, 8)),
            rho: Rational::from((1, 20)),
            prof: 18,
            prof_exact: 4,
            fn2: false,
        };
        let r = verifier(&ch, &[], &[], (&lam.0, &lam.1), &mur);
        assert!(r.ok, "{} eps {}", r.issue, r.eps.to_f64());
        assert_eq!(r.signe, -1);
        let mur0 = Mur { k: 0, ..mur };
        let r0 = verifier(&ch, &[], &[], (&lam.0, &lam.1), &mur0);
        assert!(!r0.ok);
    }

    #[test]
    fn forme_normale_meme_deplacement() {
        // generic quadratic, one parameter ε on one coefficient: identical d (overlapping intervals)
        let mut p = BTreeMap::new();
        let mut q = BTreeMap::new();
        let pq = |c0: (i64, i64), c1: (i64, i64)| -> PolQ {
            let mut z = PolQ::new();
            z.insert(vec![0], Rational::from(c0));
            if c1.0 != 0 {
                z.insert(vec![1], Rational::from(c1));
            }
            z
        };
        p.insert((2, 0), pq((1, 3), (1, 1)));
        p.insert((1, 1), pq((-1, 2), (0, 1)));
        p.insert((0, 2), pq((1, 5), (0, 1)));
        q.insert((2, 0), pq((2, 7), (0, 1)));
        q.insert((1, 1), pq((1, 4), (0, 1)));
        q.insert((0, 2), pq((-1, 3), (0, 1)));
        let ch = Champ { m: 1, p, s: q };
        let qc = vec![Rational::new()];
        let d0 = developper_fn(&ch, &qc, 7, 2, 2, false);
        let d1 = developper_fn(&ch, &qc, 7, 2, 2, true);
        assert!(!d1.g.est_nul());
        for j in 1..=7 {
            let cles: std::collections::BTreeSet<_> = d0.d[j].keys().chain(d1.d[j].keys()).cloned().collect();
            for c in cles {
                let z = Iv { lo: 0.0, hi: 0.0 };
                let x = d0.d[j].get(&c).copied().unwrap_or(z);
                let y = d1.d[j].get(&c).copied().unwrap_or(z);
                assert!(
                    x.lo <= y.hi + 1e-12 && y.lo <= x.hi + 1e-12,
                    "j {} clé {:?} : [{}, {}] contre [{}, {}]",
                    j,
                    c,
                    x.lo,
                    x.hi,
                    y.lo,
                    y.hi
                );
            }
        }
    }

    #[test]
    fn escalier_pave_le_complementaire() {
        use crate::dulac::Carte;
        let r0 = Rational::from(1);
        let (cartes, coins) = cartes_escalier(&r0, 0.0375, 12);
        let cf: Vec<(f64, f64)> = coins.iter().map(|(a, b)| (a.to_f64(), b.to_f64())).collect();
        for (a, b) in &cf {
            assert!(a * a + b * b <= 0.0375f64 * 0.0375);
        }
        let rects: Vec<(f64, f64, f64, f64)> = cartes
            .iter()
            .filter_map(|(_, c)| match c {
                Carte::Rect { x0, x1, y0, y1 } => Some((x0.to_f64(), x1.to_f64(), y0.to_f64(), y1.to_f64())),
                _ => None,
            })
            .collect();
        let mut graine: u64 = 12345;
        let mut alea = || {
            graine = graine.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((graine >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0
        };
        let mut hors = 0;
        for k in 0..200000 {
            let e = if k % 2 == 0 { 1.0 } else { 0.06 };
            let (x, y) = (alea() * e, alea() * e);
            let dans_h = cf.iter().any(|(a, b)| x.abs() < *a && y.abs() < *b);
            if dans_h {
                continue;
            }
            hors += 1;
            let couvert = rects.iter().any(|(x0, x1, y0, y1)| *x0 <= x && x <= *x1 && *y0 <= y && y <= *y1);
            assert!(couvert, "point ({}, {}) hors du trou et non couvert", x, y);
        }
        assert!(hors > 100000);
    }
}
