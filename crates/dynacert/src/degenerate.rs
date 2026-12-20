//! Local Rolle wall near a weak focus: "at most k limit cycles in an explicit disc" for **a whole**
//! parameter box, including a box that crosses the weak focus (zero trace), in any degree.
//!
//! Added on 2026-12-19 (degenerescences-g, THEORIE-D.md).
//! This module is the second kind of wall required by the D-N dual of THEORIE-B (obstacle (a), weak focus): where no
//! Dulac–Cherkas function can exist, small cycles are counted through the displacement function.
//!
//! Field: ẋ = λx − y + p(x, y; q), ẏ = x + λy + s(x, y; q), coefficients polynomial in q = (q_1, …, q_m); p and s
//! have no constant term, and their linear terms vanish at q = q_c (perturbations of the fixed linear part, added on
//! 2026-12-20: polar coefficients a_1, b_1 of ε-degree ≥ 1, solved order by order in ε). Up to 21 parameters; above 6,
//! the ε-dependent monomials of the wall go into the margin by an absolute bound (Bernstein on (r, ℓ) only). λ ∈ [λ_lo, λ_hi] is a separate parameter (variable ℓ, expanded around 0);
//! q is expanded around the centre q_c of the box (variables ε = q − q_c).
//!
//! Polar coordinates (signed r): ṙ = λ r + Σ_{k≥2} r^k a_k(θ), θ̇ = 1 + Σ_{k≥2} r^{k−1} b_k(θ), dr/dθ = F(r, θ) = Σ_k f_k(θ) r^k.
//! Approximation p(θ, r0) = Σ_{j ≤ N} u_j(θ) r0^j, u_j ∈ Q[ℓ, q][θ, cos bθ, sin bθ] computed **exactly**
//! (integrals of θ^a cos bθ, θ^a sin bθ); truncated at j ≤ N in r0 and n ≤ Nℓ in ℓ; exact (not truncated) in q.
//! v1 (remainder "defect + Grönwall on the error + Cauchy", THEORIE-D §2): the defect δ = B(p) ∂_θ p − A(p) only has
//! terms outside the kept set; it is bounded on complex |r0| ≤ R'; the error e = r − p satisfies
//! |e(2π)| ≤ ε (Grönwall, bootstrap); e is holomorphic in r0, hence |∂^s e| ≤ s! ε / (R' − ρ)^s on [−ρ, ρ].
//! (v0, Cauchy remainder on the whole displacement: radius only 6·10⁻⁶ on case 63.)
//! Wall: σ ∂_r^s d_N(r, ℓ, q) − s! ε/(R' − ρ)^s − E_π > 0 on [−ρ, ρ] × [λ_lo, λ_hi] × ∏[qc_i − h_i, qc_i + h_i]
//! (exact Bernstein), s = 2k + 1, d_N = p(2π, ·) − r0.
//! Consequence (THEORIE-D, theorem R): every periodic orbit meeting the open disc of radius ρ0 = ρ e^{−2πC}
//! is a limit cycle contained in the disc of radius ρ; there are at most k of them (sum of multiplicities ≤ k).
use crate::arith::{Iv, Num};
use crate::poly::{BoxDomain, Poly};
use crate::verdict::{positive_auto, Issue};
use rug::ops::Pow;
use rug::{Integer, Rational};
use std::collections::{BTreeMap, HashMap};

/// Monomial in (ℓ, ε_1, …, ε_m): exponents, ℓ first.
pub type Al = Vec<u8>;

/// Element of R[ℓ, ε][θ, cos bθ, sin bθ]: (a, kind, b, α) ↦ coefficient of θ^a · (cos bθ if kind 0, sin bθ if 1)
/// · ℓ^α0 ε^α'. Coefficients: intervals of doubles with directed rounding (`Iv`), so every computed value **contains**
/// the exact value; the widths go into the wall's margin. Key packed in a u128 (a: 8 bits, kind: 1,
/// b: 8, then 5 bits per exponent, at most 22 variables ℓ, ε; exponents < 32).
#[derive(Clone, Debug, Default)]
pub struct Trig {
    pub t: HashMap<u128, Iv>,
}

/// Bits per exponent of (ℓ, ε) in the key, and maximal number of variables.
const EB: usize = 5;
const EMASK: u128 = (1 << EB) - 1;
pub const MAX_VARS: usize = (128 - 17) / EB;
#[inline]
fn expo(k: u128, i: usize) -> usize {
    ((k >> (17 + EB * i)) & EMASK) as usize
}
#[inline]
fn packed(a: u16, g: u8, b: u16, al: &[u8]) -> u128 {
    assert!(a < 256 && b < 256 && al.len() <= MAX_VARS);
    let mut k = (a as u128) | ((g as u128) << 8) | ((b as u128) << 9);
    for (i, e) in al.iter().enumerate() {
        assert!((*e as u128) <= EMASK, "exponent ≥ 32 in the key");
        k |= (*e as u128) << (17 + EB * i);
    }
    k
}
#[inline]
fn unpack(k: u128, nal: usize) -> (u16, u8, u16, Al) {
    let a = (k & 0xff) as u16;
    let g = ((k >> 8) & 1) as u8;
    let b = ((k >> 9) & 0xff) as u16;
    let al = (0..nal).map(|i| expo(k, i) as u8).collect();
    (a, g, b, al)
}
const MASK_AL: u128 = !((1u128 << 17) - 1);

/// Truncation limits: degree in ℓ ≤ lim.0, total degree in ε = q − q_c ≤ lim.1. The kept set is closed
/// downwards, so the defect of the series vanishes on it (THEORIE-D §2).
pub type Lim = (usize, usize);
pub const WITHOUT: Lim = (usize::MAX, usize::MAX);
#[allow(dead_code)] // readable version of `keep_k` (THEORIE-D §2)
fn keep(al: &Al, lim: Lim) -> bool {
    (al[0] as usize) <= lim.0 && al[1..].iter().map(|&e| e as usize).sum::<usize>() <= lim.1
}
#[inline]
fn keep_k(k: u128, nal: usize, lim: Lim) -> bool {
    let l = expo(k, 0);
    let mut e = 0usize;
    for i in 1..nal {
        e += expo(k, i);
    }
    l <= lim.0 && e <= lim.1
}

fn iv(q: &Rational) -> Iv {
    Iv::from_q(q)
}
fn iv_abs_upper(x: &Iv) -> Rational {
    Rational::from_f64(x.lo.abs().max(x.hi.abs())).unwrap()
}

impl Trig {
    pub fn zero() -> Self {
        Trig { t: HashMap::new() }
    }
    pub fn is_null(&self) -> bool {
        self.t.is_empty()
    }
    pub fn nal(&self) -> usize {
        // number of variables (ℓ, ε): fixed by the caller; inferred if needed
        7
    }
    #[inline]
    fn add_k(&mut self, k: u128, c: Iv) {
        if c.lo == 0.0 && c.hi == 0.0 {
            return;
        }
        let e = self.t.entry(k).or_insert(Iv { lo: 0.0, hi: 0.0 });
        *e = e.add(&c);
    }
    pub fn add_to(&mut self, a: u16, g: u8, b: u16, al: Al, c: Iv) {
        if g == 1 && b == 0 {
            return;
        }
        self.add_k(packed(a, g, b, &al), c);
    }
    pub fn add_q(&mut self, a: u16, g: u8, b: u16, al: Al, c: Rational) {
        if c != 0 {
            self.add_to(a, g, b, al, iv(&c));
        }
    }
    pub fn constant(al: Al, c: Rational) -> Self {
        let mut z = Trig::zero();
        z.add_q(0, 0, 0, al, c);
        z
    }
    pub fn plus(&mut self, o: &Trig) {
        for (k, c) in &o.t {
            self.add_k(*k, *c);
        }
    }
    pub fn times_q(&self, c: &Rational) -> Trig {
        let ci = iv(c);
        Trig { t: self.t.iter().map(|(k, x)| (*k, x.mul(&ci))).collect() }
    }
    /// Product truncated to the kept set `lim` (nal = number of variables ℓ, ε).
    pub fn times_n(&self, o: &Trig, lim: Lim, nal: usize) -> Trig {
        // Group by parameter monomial before taking any trigonometric products.
        // For a linear perturbation jet, every epsilon-epsilon block vanishes
        // in the quotient. A dense scratch array is only needed for a single
        // pair of blocks, indexed by theta degree, frequency and sine/cosine.
        let blocks = |p: &Trig, half: bool| {
            let mut out = BTreeMap::<u128, Vec<(usize, usize, bool, Iv)>>::new();
            for (&key, &value) in &p.t {
                let v = if half { value.mul(&Iv::point(0.5)) } else { value };
                out.entry(key & MASK_AL).or_default().push((
                    (key & 255) as usize,
                    ((key >> 9) & 255) as usize,
                    key & 256 != 0,
                    v,
                ));
            }
            for block in out.values_mut() {
                block.sort_unstable_by_key(|&(a, b, g, _)| (a, b, g));
            }
            out
        };
        let left = blocks(self, true);
        let right = blocks(o, false);
        let mut z = Trig::zero();
        let mut sums = vec![];
        for (&l, xs) in &left {
            for (&r, ys) in &right {
                assert!((0..nal).all(|i| expo(l, i) + expo(r, i) <= EMASK as usize), "parameter exponent exceeds key");
                let al = l + r;
                if !keep_k(al, nal, lim) {
                    continue;
                }
                let height = xs.last().unwrap().0 + ys.last().unwrap().0 + 1;
                let width = xs.iter().map(|x| x.1).max().unwrap() + ys.iter().map(|y| y.1).max().unwrap() + 1;
                assert!(height <= 256 && width <= 256, "trigonometric degree exceeds key");
                let stride = 2 * width;
                sums.clear();
                sums.resize(height * stride, Iv::zero());
                for &(a, b, sin_x, x) in xs {
                    for &(c, d, sin_y, y) in ys {
                        let row = (a + c) * stride;
                        let v = x.mul(&y);
                        let sine = sin_x != sin_y;
                        let sum = row + 2 * (b + d) + usize::from(sine);
                        sums[sum] = if sin_x && sin_y { sums[sum].sub(&v) } else { sums[sum].add(&v) };
                        if !sine || b != d {
                            let diff = row + 2 * b.abs_diff(d) + usize::from(sine);
                            sums[diff] =
                                if sine && ((b < d) == sin_x) { sums[diff].sub(&v) } else { sums[diff].add(&v) };
                        }
                    }
                }
                for (idx, &value) in sums.iter().enumerate() {
                    if value.lo != 0.0 || value.hi != 0.0 {
                        let key = al | ((idx / stride) as u128) | (((idx % stride) as u128) << 8);
                        z.add_k(key, value);
                    }
                }
            }
        }
        z
    }
    // Do not let randomized hash iteration order change the endpoints of
    // interval sums in a certificate or a replay through a different frontend.
    fn ordered(&self) -> Vec<(&u128, &Iv)> {
        let mut terms: Vec<_> = self.t.iter().collect();
        terms.sort_unstable_by_key(|&(key, _)| *key);
        terms
    }

    /// ∫_0^θ, with intervals.
    pub fn integrate(&self, nal: usize) -> Trig {
        let mut z = Trig::zero();
        let mut primitives = HashMap::new();
        for (k, c) in self.ordered() {
            let (a, g, b, al) = unpack(*k, nal);
            if b == 0 {
                z.add_to(a + 1, 0, 0, al, c.mul(&iv(&Rational::from((1, a as u32 + 1)))));
                continue;
            }
            let prim = primitives.entry((a, g, b)).or_insert_with(|| {
                let mut terms = vec![];
                primitive(a, g, b, &Rational::from(1), &mut terms);
                terms.into_iter().map(|(a2, g2, b2, c2)| (a2, g2, b2, iv(&c2))).collect::<Vec<_>>()
            });
            for &(a2, g2, b2, c2) in prim.iter() {
                let v = c2.mul(c);
                if a2 == 0 && g2 == 0 {
                    z.add_to(0, 0, 0, al.clone(), v.neg());
                }
                z.add_to(a2, g2, b2, al.clone(), v);
            }
        }
        z
    }
    /// Derivative in θ.
    pub fn derive(&self, nal: usize) -> Trig {
        let mut z = Trig::zero();
        for (k, c) in self.ordered() {
            let (a, g, b, al) = unpack(*k, nal);
            if a > 0 {
                z.add_to(a - 1, g, b, al.clone(), c.mul(&Iv::from_i64(a as i64)));
            }
            if b > 0 {
                let cb = c.mul(&Iv::from_i64(b as i64));
                if g == 0 {
                    z.add_to(a, 1, b, al, cb.neg());
                } else {
                    z.add_to(a, 0, b, al, cb);
                }
            }
        }
        z
    }
    /// Bounds per (degree in ℓ, degree in ε): sup_{θ ∈ [0, 2π], |ε_i| ≤ h_i} |homogeneous part| (θ^a ≤ (2π̄)^a,
    /// |cos|, |sin| ≤ 1, |ε^α| ≤ h^α).
    pub fn norms(&self, nal: usize, nl: usize, nq: usize, two_pi_hi: &Rational, h: &[Rational]) -> Vec<Vec<Rational>> {
        let mut v = vec![vec![Rational::new(); nq + 1]; nl + 1];
        for (k, c) in &self.t {
            let (a, _g, _b, al) = unpack(*k, nal);
            let mut t = iv_abs_upper(c) * two_pi_hi.clone().pow(a as i32);
            let mut de = 0usize;
            for (i, e) in al[1..].iter().enumerate() {
                if *e == 0 {
                    continue;
                }
                t *= h[i].clone().pow(*e as i32);
                de += *e as usize;
            }
            v[al[0] as usize][de] += t;
        }
        v
    }
    /// Value at θ = 2π: (power of 2π, α) ↦ coefficient (interval).
    pub fn at_2pi(&self, nal: usize) -> BTreeMap<(u16, Al), Iv> {
        let mut z: BTreeMap<(u16, Al), Iv> = BTreeMap::new();
        for (k, c) in self.ordered() {
            let (a, g, _b, al) = unpack(*k, nal);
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
pub struct Field {
    pub m: usize,
    pub p: BTreeMap<(usize, usize), PolQ>,
    pub s: BTreeMap<(usize, usize), PolQ>,
}

/// c(q_c + ε) expanded in ε, stored as Al monomials (ℓ-exponent 0).
fn shifted(c: &PolQ, qc: &[Rational], m: usize) -> Vec<(Al, Rational)> {
    let mut z: BTreeMap<Al, Rational> = BTreeMap::new();
    for (e, coef) in c {
        assert!(e.iter().all(|&a| a <= EMASK as usize), "parameter exponent exceeds key");
        // Π (qc_i + ε_i)^{e_i}
        let mut terms: Vec<(Vec<u8>, Rational)> = vec![(vec![0; m], coef.clone())];
        for i in 0..m {
            let mut nv = vec![];
            for (al, x) in &terms {
                for k in 0..=e[i] {
                    let bin = Rational::from(crate::arith::binom(e[i], k));
                    let pw = qc[i].clone().pow((e[i] - k) as i32);
                    let mut al2 = al.clone();
                    al2[i] += k as u8;
                    nv.push((al2, Rational::from(x * &bin) * pw));
                }
            }
            terms = nv;
        }
        for (al, x) in terms {
            let mut k: Al = vec![0];
            k.extend(al);
            *z.entry(k).or_default() += x;
        }
    }
    z.into_iter().filter(|(_, c)| *c != 0).collect()
}

fn cos_sin_power(i: usize, j: usize, nal: usize) -> Trig {
    let z0: Al = vec![0; nal];
    let mut cs = Trig::zero();
    cs.add_q(0, 0, 1, z0.clone(), Rational::from(1));
    let mut sn = Trig::zero();
    sn.add_q(0, 1, 1, z0.clone(), Rational::from(1));
    let mut r = Trig::constant(z0, Rational::from(1));
    for _ in 0..i {
        r = r.times_n(&cs, WITHOUT, nal);
    }
    for _ in 0..j {
        r = r.times_n(&sn, WITHOUT, nal);
    }
    r
}

/// Exact expansion: u_j (j = 1..=N), polynomials in (ℓ ≤ Nℓ, ε ≤ Nq) with coefficients in (θ, cos, sin).
pub struct Expansion {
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
pub fn expand(ch: &Field, qc: &[Rational], n: usize, nl: usize, nq: usize) -> Expansion {
    expand_fn(ch, qc, n, nl, nq, false)
}

/// Normal form of order 2. With r = s + g s², g' = a_2, g(0) = 0 and g(2π) = 0 (a_2 only has odd
/// harmonics), B(r) r' = A(r) becomes B̃(s) s' = Ã(s) with
///   B̃(s) = B(r)(1 + 2 g s),   Ã(s) = ℓ r + Σ a_k r^k − B(r) g' s².
/// The s² term of Ã equals ℓ g (order ℓ). The section θ = 0 is unchanged (s = r at θ = 0 and 2π): same
/// return map, hence the same displacement d.
fn normal_form(a: &[Trig], b: &[Trig], nal: usize) -> (Vec<Trig>, Vec<Trig>, Trig) {
    let kmax = a.len() - 1;
    let g = a[2].integrate(nal);
    for k in g.t.keys() {
        assert!(k & 0xff == 0, "a_2 has non-zero mean: secular term");
    }
    // rk[k][i] = coefficient of s^i in r^k, r = s + g s²
    let deg = 2 * kmax;
    let mut rk: Vec<Vec<Trig>> = vec![vec![Trig::zero(); deg + 1]; kmax + 1];
    rk[0][0] = Trig::zero();
    rk[0][0].add_q(0, 0, 0, vec![0; nal], Rational::from(1));
    for k in 1..=kmax {
        for i in 0..deg {
            if rk[k - 1][i].is_null() {
                continue;
            }
            let x = rk[k - 1][i].clone();
            rk[k][i + 1].plus(&x);
            if i + 2 <= deg {
                let y = x.times_n(&g, WITHOUT, nal);
                rk[k][i + 2].plus(&y);
            }
        }
    }
    // B(r) = 1 + Σ b_k r^{k−1} in powers of s
    let mut bs: Vec<Trig> = vec![Trig::zero(); deg + 2];
    bs[0] = rk[0][0].clone();
    for k in 2..=kmax {
        if b[k].is_null() {
            continue;
        }
        for i in 0..=deg {
            if !rk[k - 1][i].is_null() {
                bs[i].plus(&b[k].times_n(&rk[k - 1][i], WITHOUT, nal));
            }
        }
    }
    // B̃ = B (1 + 2 g s)
    let two_g = g.times_q(&Rational::from(2));
    let mut bt: Vec<Trig> = bs.clone();
    for i in 0..=deg {
        if !bs[i].is_null() {
            bt[i + 1].plus(&bs[i].times_n(&two_g, WITHOUT, nal));
        }
    }
    // Ã = ℓ (s + g s²) + Σ a_k r^k − a_2 s² B(r)
    let mut at: Vec<Trig> = vec![Trig::zero(); deg + 3];
    {
        let mut lg = Trig::zero();
        for (k, c) in &g.t {
            lg.add_k(k + (1u128 << 17), *c);
        }
        at[2].plus(&lg);
    }
    for k in 2..=kmax {
        if a[k].is_null() {
            continue;
        }
        for i in 0..=deg {
            if !rk[k][i].is_null() {
                at[i].plus(&a[k].times_n(&rk[k][i], WITHOUT, nal));
            }
        }
    }
    let ma2 = a[2].times_q(&Rational::from(-1));
    for i in 0..=deg {
        if !bs[i].is_null() {
            at[i + 2].plus(&ma2.times_n(&bs[i], WITHOUT, nal));
        }
    }
    // cleanup: zero coefficients (intervals containing 0 of width ~0) kept, harmless
    let mut kn = 2;
    for i in 2..at.len() {
        if !at[i].is_null() {
            kn = kn.max(i);
        }
    }
    for i in 2..bt.len() {
        if !bt[i - 1].is_null() {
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

pub fn expand_fn(ch: &Field, qc: &[Rational], n: usize, nl: usize, nq: usize, fn2: bool) -> Expansion {
    let m = ch.m;
    let nal = m + 1;
    let lim: Lim = (nl, nq);
    let z0: Al = vec![0; nal];
    assert!(nal <= MAX_VARS, "at most {} parameters", MAX_VARS - 1);
    let (a, b, g) = {
        let (a, b) = polars(ch, qc);
        // carry_free: a kept product adds two exponents, each ≤ max(nl, nq, degree of the coefficients in ε)
        let dc = a.iter().chain(b.iter()).map(|t| eps_degree(t, nal)).max().unwrap_or(0);
        assert!(2 * nl.max(nq).max(dc) < (1 << EB), "exponents too large for the key");
        let lin = !a[1].is_null() || !b[1].is_null();
        assert!(!(fn2 && lin), "normal form of order 2 with linear ε terms: not supported");
        if fn2 && a.len() > 2 && !a[2].is_null() {
            normal_form(&a, &b, nal)
        } else {
            (a, b, Trig::zero())
        }
    };
    let kmax = a.len() - 1;
    let lin = !a[1].is_null() || !b[1].is_null();
    // Recurrence on B(r) r' = A(r), B = 1 + Σ_k b_k r^{k−1}, A = ℓ r + Σ_k a_k r^k (only the powers r^k,
    // k ≤ kmax, occur: cost O(N² kmax) products). At order j:
    //   u_j' = ℓ u_j + Σ_k a_k [r^k]_j − Σ_k b_k [r^{k−1} r']_j, the brackets only using u_i, i < j.
    // Linear ε terms (k = 1): u_j' = ℓ u_j + a_1 u_j − b_1 u_j' + h_j. a_1, b_1 have ε-degree ≥ 1, so the fixed
    // point is reached after nq passes u ← solve(h + a_1 u − b_1 u') inside the kept set.
    let correct = |h: &Trig, init: Option<&Trig>, mut uj: Trig| -> Trig {
        if !lin {
            return uj;
        }
        for _ in 0..nq {
            let mut h2 = h.clone();
            if !a[1].is_null() {
                h2.plus(&a[1].times_n(&uj, lim, nal));
            }
            if !b[1].is_null() {
                h2.plus(&b[1].times_n(&uj.derive(nal), lim, nal).times_q(&Rational::from(-1)));
            }
            uj = solve_order(&h2, init, nl, nal);
        }
        uj
    };
    let mut u: Vec<Trig> = vec![Trig::zero(); n + 1];
    {
        let mut fact = Rational::from(1);
        for k in 0..=nl {
            if k > 0 {
                fact *= Rational::from(k as u32);
            }
            let mut al = z0.clone();
            al[0] = k as u8;
            u[1].add_q(k as u16, 0, 0, al, Rational::from(1) / &fact);
        }
        if lin {
            let one = Trig::constant(z0.clone(), Rational::from(1));
            let u1 = solve_order(&Trig::zero(), Some(&one), nl, nal);
            u[1] = correct(&Trig::zero(), Some(&one), u1);
        }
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
                if k == 2 && i > j - i {
                    break;
                }
                if !u[i].is_null() && !pw[k - 1][j - i].is_null() {
                    let product = u[i].times_n(&pw[k - 1][j - i], lim, nal);
                    s.plus(&product);
                    if k == 2 && i < j - i {
                        s.plus(&product);
                    }
                }
            }
            pw[k][j] = s;
        }
        let mut h = Trig::zero();
        for k in 2..=kmax {
            if !a[k].is_null() && !pw[k][j].is_null() {
                h.plus(&a[k].times_n(&pw[k][j], lim, nal));
            }
            if !b[k].is_null() && j >= k {
                // [r^{k−1} r']_j = ([r^k]_j)' / k, also in the truncated parameter algebra.
                let s = pw[k][j].derive(nal).times_q(&Rational::from((1, k)));
                if !s.is_null() {
                    h.plus(&b[k].times_n(&s, lim, nal).times_q(&Rational::from(-1)));
                }
            }
        }
        // u_j' = ℓ u_j + h, u_j(0) = 0, by degree in ℓ
        let uj = solve_order(&h, None, nl, nal);
        let uj = correct(&h, None, uj);
        if std::env::var("DYNACERT_DEBUG_DEGENERATE").is_ok() {
            let tmax = uj.t.keys().map(|k| k & 0xff).max().unwrap_or(0);
            let width = uj.t.values().map(|c| c.hi - c.lo).fold(0.0f64, f64::max);
            eprintln!("j {} terms {} theta^max {} max width {:e} h {}", j, uj.t.len(), tmax, width, h.t.len());
        }
        u[j] = uj;
        pw[1][j] = u[j].clone();
    }
    let mut d: Vec<BTreeMap<(u16, Al), Iv>> = vec![BTreeMap::new(); n + 1];
    for j in 1..=n {
        d[j] = u[j].at_2pi(nal);
    }
    let e = d[1].entry((0, z0)).or_insert(Iv { lo: 0.0, hi: 0.0 });
    *e = e.sub(&Iv::from_i64(1));
    Expansion { n, lim, nal, kmax, u, a, b, d, g }
}

/// Solution of u' = ℓ u + h, u(0) = init (constant in θ), by degree in ℓ: u_dl = init_dl + ∫_0^θ (h_dl + u_{dl−1}).
fn solve_order(h: &Trig, init: Option<&Trig>, nl: usize, nal: usize) -> Trig {
    let mut uj = Trig::zero();
    for dl in 0..=nl {
        let mut integrand = Trig::zero();
        for (k, c) in &h.t {
            if expo(*k, 0) == dl {
                integrand.t.insert(*k, *c);
            }
        }
        if dl > 0 {
            for (k, c) in &uj.t {
                if expo(*k, 0) == dl - 1 {
                    let k2 = k + (1u128 << 17);
                    let e = integrand.t.entry(k2).or_insert(Iv { lo: 0.0, hi: 0.0 });
                    *e = e.add(c);
                }
            }
        }
        uj.plus(&integrand.integrate(nal));
        if let Some(i0) = init {
            for (k, c) in &i0.t {
                if expo(*k, 0) == dl {
                    uj.add_k(*k, *c);
                }
            }
        }
    }
    uj
}

/// a_k = cos p_k + sin s_k; b_k = cos s_k − sin p_k (homogeneous of degree k in (cos, sin)), coefficients in ε = q − q_c.
fn polars(ch: &Field, qc: &[Rational]) -> (Vec<Trig>, Vec<Trig>) {
    let m = ch.m;
    let nal = m + 1;
    let kmax = ch.p.keys().chain(ch.s.keys()).map(|(i, j)| i + j).max().unwrap_or(2).max(2);
    let mut a: Vec<Trig> = vec![Trig::zero(); kmax + 1];
    let mut b: Vec<Trig> = vec![Trig::zero(); kmax + 1];
    let cs = cos_sin_power(1, 0, nal);
    let sn = cos_sin_power(0, 1, nal);
    for (which, poly) in [(0, &ch.p), (1, &ch.s)] {
        for ((i, j), c) in poly {
            assert!(i + j >= 1, "no constant term");
            let mut mon = Trig::zero();
            for (al, x) in shifted(c, qc, m) {
                // linear terms: perturbation of the fixed linear part only (no ε-free part at q_c)
                assert!(i + j >= 2 || al[1..].iter().any(|&e| e > 0), "linear terms must vanish at q_c");
                mon.add_q(0, 0, 0, al, x);
            }
            let base = cos_sin_power(*i, *j, nal).times_n(&mon, WITHOUT, nal);
            let k = i + j;
            if which == 0 {
                a[k].plus(&base.times_n(&cs, WITHOUT, nal));
                b[k].plus(&base.times_n(&sn, WITHOUT, nal).times_q(&Rational::from(-1)));
            } else {
                a[k].plus(&base.times_n(&sn, WITHOUT, nal));
                b[k].plus(&base.times_n(&cs, WITHOUT, nal));
            }
        }
    }
    (a, b)
}

/// π to within 10⁻⁵⁰ (rational value and error bound).
pub fn rational_pi() -> (Rational, Rational) {
    let s = "314159265358979323846264338327950288419716939937510";
    let num: Integer = s.parse().unwrap();
    let den = Integer::from(10).pow(50);
    (Rational::from((num, den)), Rational::from((1, Integer::from(10).pow(50))))
}

/// Rational upper bound of e^x, x ≥ 0.
pub fn exp_upper(x: &Rational) -> Rational {
    assert!(*x >= 0);
    let mut s = Rational::from(1);
    let mut t = Rational::from(1);
    let mut k = 1u32;
    loop {
        t = t * x / Rational::from(k);
        s += &t;
        k += 1;
        if k + 1 > x.clone() * Rational::from(2) && t < Rational::from((1, 1_000_000_000_000u64)) {
            let remainder =
                Rational::from(&t * x) / Rational::from(k) / (Rational::from(1) - (x / Rational::from(k + 1)));
            return s + remainder;
        }
    }
}

/// Upward rounding of a positive rational to a denominator 2^40 (keeps sizes small; upper bounds only).
fn high(x: &Rational) -> Rational {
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

fn zero_table(j: usize, l: usize, e: usize) -> Tab {
    vec![vec![vec![Rational::new(); e]; l]; j]
}

fn conv(x: &Tab, y: &Tab) -> Tab {
    let (j1, l1, e1) = (x.len(), x[0].len(), x[0][0].len());
    let (j2, l2, e2) = (y.len(), y[0].len(), y[0][0].len());
    let mut z = zero_table(j1 + j2 - 1, l1 + l2 - 1, e1 + e2 - 1);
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
                    *v = high(v);
                }
            }
        }
    }
    z
}

/// Σ T[j][n][e] R'^j λmax^n (or, if `derivative`, Σ j T[j][n][e] R'^{j−1} λmax^n), over the kept indices
/// (hors = false) or outside the kept set (hors = true).
fn evaluate_d(
    t: &Tab,
    r: &Rational,
    l: &Rational,
    keep3: Option<(usize, usize, usize)>,
    outside_: bool,
    derivative: bool,
) -> Rational {
    let mut s = Rational::new();
    for (j, p) in t.iter().enumerate() {
        for (nn, q) in p.iter().enumerate() {
            for (e, v) in q.iter().enumerate() {
                if *v == 0 {
                    continue;
                }
                if let Some((n, nl, nq)) = keep3 {
                    let g = j <= n && nn <= nl && e <= nq;
                    if g == outside_ {
                        continue;
                    }
                }
                let lp = l.clone().pow(nn as i32);
                if derivative {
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
fn evaluate_iv(t: &Tab, r: &Rational, l: &Rational, keep3: Option<(usize, usize, usize)>, outside_: bool) -> Rational {
    evaluate_d(t, r, l, keep3, outside_, false)
}

fn add_table(acc: &mut Tab, t: &Tab) {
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
pub struct Error {
    pub eps: Rational,
    pub defect: Rational,
    pub pbar: Rational,
    pub rbar: Rational,
    pub l_g: Rational,
    pub b_min: Rational,
}

/// Table (j = 0, ℓ = 0, ε) of a polar coefficient a_k or b_k.
fn coef_table(t: &Trig, nal: usize, nqmax: usize, two_pi_hi: &Rational, h: &[Rational]) -> Tab {
    let nlm = t.t.keys().map(|k| expo(*k, 0)).max().unwrap_or(0);
    let v = t.norms(nal, nlm, nqmax, two_pi_hi, h);
    let mut z = zero_table(1, nlm + 1, nqmax + 1);
    for l in 0..=nlm {
        for e in 0..=nqmax {
            z[0][l][e] = high(&v[l][e]);
        }
    }
    z
}

/// Σ_{ℓ, e} T[0][ℓ][e] λmax^ℓ (scalar norm on the box).
fn table_sum(t: &Tab, lmax: &Rational) -> Rational {
    let mut s = Rational::new();
    for (l, q) in t[0].iter().enumerate() {
        let w = lmax.clone().pow(l as i32);
        for v in q {
            s += Rational::from(v * &w);
        }
    }
    s
}

fn eps_degree(t: &Trig, nal: usize) -> usize {
    t.t.keys().map(|k| (1..nal).map(|i| expo(*k, i)).sum::<usize>()).max().unwrap_or(0)
}

pub fn error_bound(dev: &Expansion, h: &[Rational], lmax: &Rational, rc: &Rational) -> Option<Error> {
    let (n, (nl, nq), kmax, nal) = (dev.n, dev.lim, dev.kmax, dev.nal);
    let (pi, epi) = rational_pi();
    let two_pi_hi = Rational::from(2) * Rational::from(&pi + &epi);
    // upper bounds of p and ∂_θ p
    let mut tp: Tab = zero_table(n + 1, nl + 1, nq + 1);
    let mut tpp: Tab = zero_table(n + 1, nl + 1, nq + 1);
    for j in 1..=n {
        let v = dev.u[j].norms(nal, nl, nq, &two_pi_hi, h);
        let vp = dev.u[j].derive(nal).norms(nal, nl, nq, &two_pi_hi, h);
        for k in 0..=nl {
            for e in 0..=nq {
                tp[j][k][e] = high(&v[k][e]);
                tpp[j][k][e] = high(&vp[k][e]);
            }
        }
    }
    // a_k, b_k: tables in ε (not truncated) and scalar sup norms on the box
    let mut ta: Vec<Tab> = vec![];
    let mut tb: Vec<Tab> = vec![];
    let mut ak = vec![Rational::new(); kmax + 1];
    let mut bk = vec![Rational::new(); kmax + 1];
    for k in 0..=kmax {
        ta.push(coef_table(&dev.a[k], nal, eps_degree(&dev.a[k], nal), &two_pi_hi, h));
        tb.push(coef_table(&dev.b[k], nal, eps_degree(&dev.b[k], nal), &two_pi_hi, h));
        ak[k] = table_sum(&ta[k], lmax);
        bk[k] = table_sum(&tb[k], lmax);
    }
    let g3 = Some((n, nl, nq));
    // defect δ = p' + Σ_k b_k p^{k−1} p' − ℓ p − Σ_k a_k p^k: only the indices outside the kept set count
    let mut pow_: Vec<Tab> = vec![{
        let mut u = zero_table(1, 1, 1);
        u[0][0][0] = Rational::from(1);
        u
    }];
    for k in 1..=kmax {
        let x = conv(&pow_[k - 1], &tp);
        pow_.push(x);
    }
    let mut tdef: Tab = zero_table(n + 1, nl + 2, nq + 1);
    for j in 0..=n {
        for k in 0..=nl {
            for e in 0..=nq {
                tdef[j][k + 1][e] = tp[j][k][e].clone();
            }
        }
    }
    for k in 1..=kmax {
        if ak[k] != 0 {
            add_table(&mut tdef, &conv(&ta[k], &pow_[k]));
        }
        if bk[k] != 0 {
            add_table(&mut tdef, &conv(&tb[k], &conv(&pow_[k - 1], &tpp)));
        }
    }
    let defect = high(&evaluate_d(&tdef, rc, lmax, g3, true, false));
    let defect_r = high(&evaluate_d(&tdef, rc, lmax, g3, true, true));
    let pbar = high(&evaluate_iv(&tp, rc, lmax, None, false));
    let ppbar = high(&evaluate_iv(&tpp, rc, lmax, None, false));
    // Φ̃ = ∂_{r0} p = u_1 + Σ_{j≥2} j u_j r0^{j−1}; |u_1 − 1| ≤ η = Σ_{k=1}^{Nℓ} (2π λmax)^k / k!
    let mut eta = Rational::new();
    {
        let x = Rational::from(&two_pi_hi * lmax);
        let mut t = Rational::from(1);
        for k in 1..=nl {
            t = t * &x / Rational::from(k as u32);
            eta += &t;
        }
        // linear ε terms: the ε-dependent part of u_1 (zero otherwise)
        for (k, row) in tp[1].iter().enumerate() {
            for v in row.iter().skip(1) {
                eta += Rational::from(v * &lmax.clone().pow(k as i32));
            }
        }
    }
    if std::env::var("DYNACERT_DEBUG_DEGENERATE").is_ok() {
        for j in 2..=n.min(6) {
            let nu: f64 = tp[j][0][0].to_f64();
            let mut sup = 0.0f64;
            for i in 0..=2000 {
                let th = 2.0 * std::f64::consts::PI * (i as f64) / 2000.0;
                let mut v = 0.0;
                for (k, c) in &dev.u[j].t {
                    let (a, g, b, al) = unpack(*k, nal);
                    if al.iter().any(|&x| x != 0) {
                        continue;
                    }
                    let tr = if g == 0 { (b as f64 * th).cos() } else { (b as f64 * th).sin() };
                    v += 0.5 * (c.lo + c.hi) * th.powi(a as i32) * tr;
                }
                sup = sup.max(v.abs());
            }
            eprintln!("norm j {}: sum {:e} (all ℓ, ε); sup θ at ℓ = ε = 0: {:e}", j, nu, sup);
        }
    }
    let mut tp2 = tp.clone();
    tp2[1] = vec![vec![Rational::new(); nq + 1]; nl + 1];
    let tail_phi = high(&evaluate_d(&tp2, rc, lmax, None, false, true));
    let phimin = Rational::from(1) - &eta - &tail_phi;
    let phimax = high(&(Rational::from(1) + &eta + &tail_phi));
    if std::env::var("DYNACERT_DEBUG_DEGENERATE").is_ok() {
        eprintln!(
            "eta {:e} tail_phi {:e} defect {:e} defect_r {:e} pbar {:e} ppbar {:e}",
            eta.to_f64(),
            tail_phi.to_f64(),
            defect.to_f64(),
            defect_r.to_f64(),
            pbar.to_f64(),
            ppbar.to_f64()
        );
    }
    if phimin <= Rational::from((1, 10)) {
        return None;
    }
    // Variation of constants (THEORIE-D §2): e = Φ̃ w, w(0) = 0,
    //   |w'| ≤ [K |e|² + δ̄/b_min + δ̄_r |w|/b_min] / φ_min,  |e| ≤ Φ_max |w|,
    //   K = (½ A'' + ½ B'' P̄')/b_min + L_G B'/b_min² on |r| ≤ R̄ = P̄ + Φ_max W.
    // Bootstrap: f(W) = 2π/φ_min [K Φ_max² W² + (δ̄ + δ̄_r W)/b_min] < W ⇒ |w| ≤ W on [0, 2π].
    let f = |w: &Rational| -> Option<(Rational, Rational, Rational, Rational)> {
        let rbar = &pbar + Rational::from(&phimax * w);
        let (mut beta, mut lg, mut b1, mut a2, mut b2) =
            (Rational::new(), lmax.clone(), Rational::new(), Rational::new(), Rational::new());
        for k in 1..=kmax {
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
        let val = Rational::from(&two_pi_hi / &phimin)
            * (Rational::from(&kk * &e) * &e + (&defect + Rational::from(&defect_r * w)) / &bmin);
        Some((high(&val), rbar, lg, bmin))
    };
    let mut w = Rational::new();
    for _ in 0..80 {
        let (new_one, rbar, lg, bmin) = f(&w)?;
        if std::env::var("DYNACERT_DEBUG_DEGENERATE").is_ok() {
            eprintln!(
                "defect {:e} defect_r {:e} pbar {:e} ppbar {:e} phi [{:e}, {:e}] rbar {:e} lg {:e} W {:e} -> {:e}",
                defect.to_f64(),
                defect_r.to_f64(),
                pbar.to_f64(),
                ppbar.to_f64(),
                phimin.to_f64(),
                phimax.to_f64(),
                rbar.to_f64(),
                lg.to_f64(),
                w.to_f64(),
                new_one.to_f64()
            );
        }
        if w > 0 && new_one < w {
            // f increasing in W: from f(W) < W we get |w| ≤ f(W) on [0, 2π]. Tighten while f(W') < W'
            // remains true for W' = f(W) (each W' is then a valid a priori bound), then ε = Φ_max f(W').
            let (mut wb, mut fb, mut extra) = (w.clone(), new_one, (rbar, lg, bmin));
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
            let eps = high(&Rational::from(&phimax * &fb));
            return Some(Error { eps, defect, pbar, rbar: extra.0, l_g: extra.1, b_min: extra.2 });
        }
        w = high(&(new_one * Rational::from(2)));
        if w > 1 {
            return None;
        }
    }
    None
}

/// Improved Cauchy constant for derivative order s = 2k + 1.
/// Integrate the absolute kernel on |z| = R instead of taking the maximum
/// on a circle about r. For t = rho/R, the mean of |1-t exp(i theta)|^(-2k-2)
/// equals sum_{j=0}^k binom(k,j)^2 t^(2j) / (1-t^2)^(2k+1), by Parseval.
/// This is the factor relative to s!/(R-rho)^s.
fn cauchy_factor(k: usize, rho: &Rational, rc: &Rational) -> Rational {
    assert!(*rho > 0 && rho < rc);
    let t = Rational::from(rho / rc);
    let t2 = t.clone().pow(2);
    let mut p = Rational::new();
    for j in (0..=k).rev() {
        p *= &t2;
        p += crate::arith::binom(k, j).pow(2);
    }
    p / (t + Rational::from(1)).pow((2 * k + 1) as i32)
}

/// Wall parameters.
pub struct Wall {
    pub k: usize,
    pub n: usize,
    pub nl: usize,
    pub nq: usize,
    pub rc: Rational,  // R': complex radius in r0
    pub rho: Rational, // ρ < R'
    pub depth: usize,
    pub exact_depth: usize,
    /// normal form of order 2: r = s + g(θ) s², g = ∫_0^θ a_2 (a_2 has zero mean)
    pub fn2: bool,
}

pub struct WallReport {
    pub ok: bool,
    pub sign: i32,
    pub rho: Rational,
    pub rho0: Rational,
    /// G ≥ sup|g| (normal form) and radius of the guaranteed disc in the original coordinate r: ρ0 (1 − G ρ0)
    pub gsup: Rational,
    pub rho0_r: Rational,
    pub c: Rational,
    pub eps: Rational,
    pub defect: Rational,
    pub remainder: Rational,
    pub pi_error: Rational,
    pub outcome: String,
    pub cells: usize,
    pub center_value: f64,
    pub coeffs: Vec<String>,
    pub series_seconds: f64,
    /// bound of the ε-dependent part of the wall polynomial, put into the margin (m > 6 only)
    pub eps_margin: Rational,
    pub wall_norm_lower: Rational,
}

fn empty(outcome: &str) -> WallReport {
    WallReport {
        ok: false,
        sign: 0,
        rho: Rational::new(),
        rho0: Rational::new(),
        gsup: Rational::new(),
        rho0_r: Rational::new(),
        c: Rational::new(),
        eps: Rational::new(),
        defect: Rational::new(),
        remainder: Rational::new(),
        pi_error: Rational::new(),
        outcome: outcome.into(),
        cells: 0,
        center_value: 0.0,
        coeffs: vec![],
        series_seconds: 0.0,
        eps_margin: Rational::new(),
        wall_norm_lower: Rational::new(),
    }
}

/// Check the wall on the box: λ ∈ [lam.0, lam.1], q ∈ ∏[qc_i − h_i, qc_i + h_i].
pub fn verify(ch: &Field, qc: &[Rational], h: &[Rational], lam: (&Rational, &Rational), wall: &Wall) -> WallReport {
    let m = ch.m;
    let s = 2 * wall.k + 1;
    assert!(wall.n >= s, "N ≥ 2k + 1");
    assert!(wall.rho > 0 && wall.rho < wall.rc, "0 < ρ < R'");
    assert!(h.iter().all(|x| *x >= 0) && lam.0 <= lam.1, "invalid parameter box");
    let lmax = std::cmp::max(lam.0.clone().abs(), lam.1.clone().abs());
    let t0 = std::time::Instant::now();
    let dev = expand_fn(ch, qc, wall.n, wall.nl, wall.nq, wall.fn2);
    let series_seconds = t0.elapsed().as_secs_f64();
    let err = match error_bound(&dev, h, &lmax, &wall.rc) {
        Some(e) => e,
        None => {
            let mut r = empty("error bootstrap impossible: R' too large or N too small");
            r.series_seconds = series_seconds;
            return r;
        }
    };
    let mut fs = Integer::from(1);
    for i in 1..=s {
        fs *= i as u64;
    }
    let factor = cauchy_factor(wall.k, &wall.rho, &wall.rc);
    let remainder =
        high(&((&err.eps * Rational::from(fs) * factor) / Rational::from(&wall.rc - &wall.rho).pow(s as i32)));
    let (pi, epi) = rational_pi();
    let (pi_lo, pi_hi) = (Rational::from(&pi - &epi), Rational::from(&pi + &epi));
    let rho = wall.rho.clone();
    let nvar = m + 2;
    let mut mons: BTreeMap<Vec<usize>, Rational> = BTreeMap::new();
    let mut pi_error = Rational::new();
    let bounds: Vec<Rational> =
        std::iter::once(rho.clone()).chain(std::iter::once(lmax.clone())).chain(h.iter().cloned()).collect();
    let mut coeffs_txt = vec![];
    for j in s..=wall.n {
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
            let mid_ = Rational::from(&lo + &hi) / 2;
            let ray = Rational::from(&hi - &lo) / 2;
            let coef = Rational::from(&mid_ * &pa) * Rational::from(fac.clone());
            let mut e = vec![j - s];
            e.extend(al.iter().map(|&x| x as usize));
            let mut bm = Rational::from(1);
            for (v, ex) in bounds.iter().zip(&e) {
                bm *= v.clone().pow(*ex as i32);
            }
            pi_error += (iv_abs_upper(c) * &errp + ray * &p_hi) * Rational::from(fac.clone()) * bm;
            *mons.entry(e).or_default() += coef;
        }
        if j == s {
            for ((a, al), c) in &dev.d[j] {
                if al.iter().all(|&x| x == 0) {
                    coeffs_txt.push(format!("D_{}: (2π)^{} · [{:e}, {:e}]", j, a, c.lo, c.hi));
                }
            }
        }
    }
    mons.retain(|_, c| *c != 0);
    let v0 = mons.get(&vec![0; nvar]).cloned().unwrap_or_default();
    let sign = if v0 > 0 {
        1
    } else if v0 < 0 {
        -1
    } else {
        0
    };
    // real confinement: C = (λmax + Σ A_k ρ^{k−1}) / (1 − Σ B_k ρ^{k−1}); ρ0 = ρ e^{−2πC}
    let two_pi_hi = Rational::from(2) * Rational::from(&pi + &epi);
    let (mut beta, mut num) = (Rational::new(), lmax.clone());
    for k in 1..=dev.kmax {
        let pk = rho.clone().pow((k - 1) as i32);
        let na = table_sum(&coef_table(&dev.a[k], dev.nal, eps_degree(&dev.a[k], dev.nal), &two_pi_hi, h), &lmax);
        let nb = table_sum(&coef_table(&dev.b[k], dev.nal, eps_degree(&dev.b[k], dev.nal), &two_pi_hi, h), &lmax);
        beta += Rational::from(&nb * &pk);
        num += Rational::from(&na * &pk);
    }
    let mut rap = empty("");
    rap.series_seconds = series_seconds;
    rap.sign = sign;
    rap.rho = rho.clone();
    rap.eps = err.eps.clone();
    rap.defect = err.defect.clone();
    rap.remainder = remainder.clone();
    rap.pi_error = pi_error.clone();
    rap.center_value = v0.to_f64();
    rap.coeffs = coeffs_txt;
    if beta >= Rational::from((1, 2)) {
        rap.outcome = "θ̇ not bounded below on the disc ρ (β ≥ 1/2)".into();
        return rap;
    }
    let c = high(&(num / (Rational::from(1) - beta)));
    rap.c = c.clone();
    let x = Rational::from(&two_pi_hi * &c);
    rap.rho0 = &rho / exp_upper(&x);
    // Original coordinate (normal form r = s + g s²): |r| ≥ |s|(1 − G|s|), increasing for |s| ≤ 1/(2G).
    // If 2Gρ < 1, every point of D_r(ρ0 (1 − G ρ0)) has its preimage in D_s(ρ0).
    {
        let gs = dev.g.norms(dev.nal, 0, eps_degree(&dev.g, dev.nal), &two_pi_hi, h)[0]
            .iter()
            .fold(Rational::new(), |a, x| a + x);
        let gs = high(&gs);
        if (2 * Rational::from(&gs * &rho)) >= 1 {
            rap.outcome = "normal form: 2 G ρ ≥ 1".into();
            return rap;
        }
        rap.rho0_r = &rap.rho0 * (1 - Rational::from(&gs * &rap.rho0));
        rap.gsup = gs;
    }
    if sign == 0 {
        rap.outcome = "zero value at the center: k too small (or center)".into();
        return rap;
    }
    // Above 6 parameters, the ε-dependent monomials go into the margin: |c r^a ℓ^b ε^α| ≤ |c| ρ^a λmax^b h^α.
    let mut eps_margin = Rational::new();
    let nvar = if m > 6 {
        let mut kept = BTreeMap::new();
        for (e, c) in mons.iter() {
            if e[2..].iter().any(|&x| x > 0) {
                let mut bm = c.clone().abs();
                for (v, ex) in bounds.iter().zip(e) {
                    bm *= v.clone().pow(*ex as i32);
                }
                eps_margin += bm;
            } else {
                kept.insert(e[..2].to_vec(), c.clone());
            }
        }
        mons = kept;
        2
    } else {
        nvar
    };
    rap.eps_margin = high(&eps_margin);
    let mut degv = vec![0usize; nvar];
    for e in mons.keys() {
        for (i, x) in e.iter().enumerate() {
            degv[i] = degv[i].max(*x);
        }
    }
    let margin = Rational::from(&remainder + &pi_error) + &rap.eps_margin;
    rap.wall_norm_lower = v0.abs() - &margin;
    for (e, c) in &mons {
        if e.iter().any(|&a| a > 0) {
            let mut term = c.clone().abs();
            for (bound, &a) in bounds.iter().zip(e) {
                term *= bound.clone().pow(a as i32);
            }
            rap.wall_norm_lower -= term;
        }
    }
    if *lam.0 <= 0 && *lam.1 >= 0 && mons.get(&vec![0; nvar]).is_some_and(|x| x.clone().abs() <= margin) {
        rap.outcome = "nonpositive wall margin at center".into();
        return rap;
    }
    let mut list: Vec<(Vec<usize>, Rational)> =
        mons.iter().map(|(e, c)| (e.clone(), Rational::from(c * sign))).collect();
    list.push((vec![0; nvar], -margin));
    let poly = Poly::<Rational>::from_monomials(degv, &list);
    let mut box_: BoxDomain = vec![(-rho.clone(), rho.clone()), (lam.0.clone(), lam.1.clone())];
    if nvar > 2 {
        for hi in h {
            box_.push((-hi.clone(), hi.clone()));
        }
    }
    let (ri, re) = positive_auto(&poly, &box_, wall.depth, wall.exact_depth);
    let end_ = re.as_ref().unwrap_or(&ri);
    rap.cells = ri.cells_tested + re.as_ref().map_or(0, |r| r.cells_tested);
    rap.ok = end_.outcome == Issue::Proved;
    rap.outcome = match &end_.outcome {
        Issue::Proved => "proved".into(),
        Issue::NotConcluded => "not_concluded".into(),
        Issue::False { witness } => format!("false at {:?}", witness.iter().map(|x| x.to_f64()).collect::<Vec<_>>()),
    };
    rap
}

/// Staircase hole inscribed in the disc of radius `rh`: H = ∪_i [−a_i, a_i] × [−b_i, b_i], (a_i, b_i) rounded
/// down (rationals with denominator 2^20) on the circle at angles φ_i = (i + ½)(π/2)/(K + 1). Returns the
/// closed rectangular charts whose union is [−R0, R0]² minus the interior of H, plus the four charts at infinity,
/// and the corners (a_i, b_i). H is connected, contains 0 and lies in the closed disc of radius rh.
pub fn staircase_charts(
    r0: &Rational,
    rh: f64,
    walks: usize,
) -> (Vec<(String, crate::dulac::Chart)>, Vec<(Rational, Rational)>) {
    use crate::dulac::Chart;
    let den = (1u64 << 20) as f64;
    let low = |x: f64| Rational::from(((x * den).floor() as i64, 1u64 << 20));
    let k1 = walks + 1;
    let mut corners = vec![];
    for i in 0..k1 {
        let phi = (i as f64 + 0.5) * std::f64::consts::FRAC_PI_2 / k1 as f64;
        // relative margin 1e-9 for the floating-point rounding of cos, sin
        corners.push((low(rh * phi.cos() * (1.0 - 1e-9)), low(rh * phi.sin() * (1.0 - 1e-9))));
    }
    for (a, b) in &corners {
        let r2 = Rational::from(a * a) + Rational::from(b * b);
        let rq = Rational::from_f64(rh).unwrap();
        assert!(r2 <= Rational::from(&rq * &rq), "corner outside the disc");
    }
    let m = Rational::from(-r0);
    let neg = |x: &Rational| Rational::from(-x);
    let mut v: Vec<(String, Chart)> = vec![];
    let a0 = corners[0].0.clone();
    v.push(("band_l".into(), Chart::Rect { x0: m.clone(), x1: neg(&a0), y0: m.clone(), y1: r0.clone() }));
    v.push(("band_r".into(), Chart::Rect { x0: a0.clone(), x1: r0.clone(), y0: m.clone(), y1: r0.clone() }));
    for i in 0..k1 {
        let (ai, bi) = &corners[i];
        let lo = if i + 1 < k1 { corners[i + 1].0.clone() } else { Rational::new() };
        // columns |x| ∈ [lo, a_i], |y| ≥ b_i (the central column x ∈ [−a_K, a_K] in one piece)
        let cols: Vec<(Rational, Rational)> =
            if i + 1 < k1 { vec![(lo.clone(), ai.clone()), (neg(ai), neg(&lo))] } else { vec![(neg(ai), ai.clone())] };
        for (j, (x0, x1)) in cols.into_iter().enumerate() {
            v.push((
                format!("marche_{}_{}_h", i, j),
                Chart::Rect { x0: x0.clone(), x1: x1.clone(), y0: bi.clone(), y1: r0.clone() },
            ));
            v.push((format!("marche_{}_{}_b", i, j), Chart::Rect { x0, x1, y0: m.clone(), y1: neg(bi) }));
        }
    }
    for (name, ax, sg) in [("inf_x+", true, 1), ("inf_x-", true, -1), ("inf_y+", false, 1), ("inf_y-", false, -1)] {
        v.push((name.into(), Chart::Infinite { axis_x: ax, sign: sg, r0: r0.clone() }));
    }
    (v, corners)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hopf_field() -> Field {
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
        Field { m: 0, p, s }
    }

    #[test]
    fn cauchy_order_thirteen() {
        let factor = cauchy_factor(6, &Rational::from((1, 40)), &Rational::from((1, 10)));
        assert_eq!(factor, Rational::from((283872516, 1220703125)));
    }

    #[test]
    fn truncated_trig_block_product() {
        // theta sin(2 theta) epsilon_1 multiplied by
        // theta^2 [cos(3 theta) + sin(3 theta)] (lambda + epsilon_2).
        let mut a = Trig::zero();
        let mut b = Trig::zero();
        a.add_q(1, 1, 2, vec![0, 1, 0], Rational::from(1));
        for g in [0, 1] {
            for al in [vec![1, 0, 0], vec![0, 0, 1]] {
                b.add_q(2, g, 3, al, Rational::from(1));
            }
        }
        for product in [a.times_n(&b, (1, 1), 3), b.times_n(&a, (1, 1), 3)] {
            assert_eq!(product.t.len(), 4);
            for (g, freq, expected) in [(0, 1, 0.5), (0, 5, -0.5), (1, 1, -0.5), (1, 5, 0.5)] {
                let v = product.t[&packed(3, g, freq, &[1, 1, 0])];
                assert!(v.lo <= expected && expected <= v.hi && v.hi - v.lo < 1e-12);
            }
        }
        assert!(a.times_n(&b, (0, 1), 3).is_null());
    }

    #[test]
    #[should_panic(expected = "parameter exponent exceeds key")]
    fn block_product_never_carries_into_the_next_exponent() {
        let a = Trig::constant(vec![0, 31, 0], Rational::from(1));
        let b = Trig::constant(vec![0, 1, 0], Rational::from(1));
        a.times_n(&b, WITHOUT, 3);
    }

    #[test]
    fn trig_integral_and_derivative() {
        // ∫_0^θ t cos t = θ sin θ + cos θ − 1
        let mut x = Trig::zero();
        x.add_q(1, 0, 1, vec![0], Rational::from(1));
        let i = x.integrate(1);
        let att = [((1u16, 1u8, 1u16), 1.0), ((0, 0, 1), 1.0), ((0, 0, 0), -1.0)];
        assert_eq!(i.t.len(), 3);
        for ((a, g, b), v) in att {
            let c = i.t[&packed(a, g, b, &[0])];
            assert!(c.lo <= v && v <= c.hi);
        }
        let d = i.derive(1);
        let c = d.t[&packed(1, 0, 1, &[0])];
        assert!(c.lo <= 1.0 && 1.0 <= c.hi);
    }

    #[test]
    fn hopf_series() {
        // ṙ = λr − r³ at λ = 0: r = r0 / sqrt(1 + 2 r0² θ) ⇒ P = r0 − 2π r0³ + 6π² r0⁵ − …
        let ch = hopf_field();
        let d = expand(&ch, &[], 7, 3, 0);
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
    fn hopf_wall_k1() {
        let ch = hopf_field();
        let lam = (Rational::from((-1, 100)), Rational::from((1, 100)));
        let wall = Wall {
            k: 1,
            n: 15,
            nl: 4,
            nq: 0,
            rc: Rational::from((1, 8)),
            rho: Rational::from((1, 20)),
            depth: 18,
            exact_depth: 4,
            fn2: false,
        };
        let r = verify(&ch, &[], &[], (&lam.0, &lam.1), &wall);
        assert!(r.ok, "{} eps {}", r.outcome, r.eps.to_f64());
        assert_eq!(r.sign, -1);
        let wall0 = Wall { k: 0, ..wall };
        let r0 = verify(&ch, &[], &[], (&lam.0, &lam.1), &wall0);
        assert!(!r0.ok);
    }

    #[test]
    fn normal_form_same_displacement() {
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
        let ch = Field { m: 1, p, s: q };
        let qc = vec![Rational::new()];
        let d0 = expand_fn(&ch, &qc, 7, 2, 2, false);
        let d1 = expand_fn(&ch, &qc, 7, 2, 2, true);
        assert!(!d1.g.is_null());
        for j in 1..=7 {
            let keys: std::collections::BTreeSet<_> = d0.d[j].keys().chain(d1.d[j].keys()).cloned().collect();
            for c in keys {
                let z = Iv { lo: 0.0, hi: 0.0 };
                let x = d0.d[j].get(&c).copied().unwrap_or(z);
                let y = d1.d[j].get(&c).copied().unwrap_or(z);
                assert!(
                    x.lo <= y.hi + 1e-12 && y.lo <= x.hi + 1e-12,
                    "j {} key {:?}: [{}, {}] vs [{}, {}]",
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

    /// Hopf field plus m parameters: q_0 on the trace (x in ẋ and y in ẏ: ṙ = (λ + q_0) r − r³), the others on
    /// cubic terms.
    fn hopf_with_params(m: usize) -> Field {
        let mut ch = hopf_field();
        ch.m = m;
        let lift = |z: &mut BTreeMap<(usize, usize), PolQ>| {
            for c in z.values_mut() {
                let v = c.remove(&vec![]).unwrap();
                c.insert(vec![0; m], v);
            }
        };
        lift(&mut ch.p);
        lift(&mut ch.s);
        let mut e = vec![0; m];
        e[0] = 1;
        let mut tr = PolQ::new();
        tr.insert(e, Rational::from(1));
        ch.p.insert((1, 0), tr.clone());
        ch.s.insert((0, 1), tr);
        let cubic = [(3, 0), (2, 1), (1, 2), (0, 3)];
        for i in 1..m {
            let mut e = vec![0; m];
            e[i] = 1;
            let (key, z) = if i % 2 == 0 { (cubic[i % 4], &mut ch.p) } else { (cubic[(i + 1) % 4], &mut ch.s) };
            z.entry(key).or_default().insert(e, Rational::from(1));
        }
        ch
    }

    #[test]
    fn linear_eps_is_a_trace_shift() {
        // ṙ = (λ + q_0) r − r³: d_1 = (e^{2π(λ + q_0)} − 1) r0, so the coefficient of 2π q_0 r0 is 1, that of
        // (2π)² ℓ q_0 r0 is 1 and that of (2π) q_0 r0³ is 0 at first order
        let ch = hopf_with_params(1);
        let d = expand_fn(&ch, &[Rational::new()], 5, 2, 2, false);
        let c = d.d[1][&(1, vec![0, 1])];
        assert!(c.lo <= 1.0 && 1.0 <= c.hi, "[{}, {}]", c.lo, c.hi);
        let c = d.d[1][&(2, vec![1, 1])];
        assert!(c.lo <= 1.0 && 1.0 <= c.hi, "[{}, {}]", c.lo, c.hi);
        let c = d.d[1][&(2, vec![0, 2])];
        assert!(c.lo <= 0.5 && 0.5 <= c.hi, "[{}, {}]", c.lo, c.hi);
        // same displacement as the shift λ → λ + q_0 on the ℓ-only terms
        let c3 = d.d[3][&(1, vec![0, 0])];
        assert!(c3.lo <= -1.0 && -1.0 <= c3.hi);
    }

    #[test]
    fn wall_with_many_parameters() {
        // 9 parameters (more than the former limit of 6 ε), linear and cubic, small box: the wall k = 1 still holds
        let m = 9;
        let ch = hopf_with_params(m);
        let lam = (Rational::from((-1, 100)), Rational::from((1, 100)));
        let qc = vec![Rational::new(); m];
        let h = vec![Rational::from((1, 1_000_000)); m];
        let wall = Wall {
            k: 1,
            n: 15,
            nl: 4,
            nq: 1,
            rc: Rational::from((1, 8)),
            rho: Rational::from((1, 20)),
            depth: 18,
            exact_depth: 4,
            fn2: false,
        };
        let r = verify(&ch, &qc, &h, (&lam.0, &lam.1), &wall);
        assert!(r.ok, "{} eps {}", r.outcome, r.eps.to_f64());
        assert_eq!(r.sign, -1);
        assert!(r.eps_margin > 0);
    }

    #[test]
    fn staircase_tiles_the_complement() {
        use crate::dulac::Chart;
        let r0 = Rational::from(1);
        let (charts, corners) = staircase_charts(&r0, 0.0375, 12);
        let cf: Vec<(f64, f64)> = corners.iter().map(|(a, b)| (a.to_f64(), b.to_f64())).collect();
        for (a, b) in &cf {
            assert!(a * a + b * b <= 0.0375f64 * 0.0375);
        }
        let rects: Vec<(f64, f64, f64, f64)> = charts
            .iter()
            .filter_map(|(_, c)| match c {
                Chart::Rect { x0, x1, y0, y1 } => Some((x0.to_f64(), x1.to_f64(), y0.to_f64(), y1.to_f64())),
                _ => None,
            })
            .collect();
        let mut seed: u64 = 12345;
        let mut alea = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0
        };
        let mut outside_ = 0;
        for k in 0..200000 {
            let e = if k % 2 == 0 { 1.0 } else { 0.06 };
            let (x, y) = (alea() * e, alea() * e);
            let in_h = cf.iter().any(|(a, b)| x.abs() < *a && y.abs() < *b);
            if in_h {
                continue;
            }
            outside_ += 1;
            let covered = rects.iter().any(|(x0, x1, y0, y1)| *x0 <= x && x <= *x1 && *y0 <= y && y <= *y1);
            assert!(covered, "point ({}, {}) outside the hole and not covered", x, y);
        }
        assert!(outside_ > 100000);
    }
}
