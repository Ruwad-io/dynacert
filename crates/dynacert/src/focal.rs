//! Exact rank of the linear parts of the focal values of a planar polynomial vector field
//! (lower bounds on the number of small limit cycles; THEORIE-MINORATION, statements MIN-1 to MIN-3).
//!
//! Generic: any degree, any real field ẋ = f(x, y), ẏ = g(x, y) with an equilibrium whose linear part has trace 0
//! and determinant > 0, or a family given directly in complex form ż = i z + Σ a_pq z^p z̄^q with coefficients
//! affine in parameters. No equation name appears here; families are tests.
//!
//! Method.
//! * Focal values V_k come from the recurrence of the formal first integral F = z w + … (w = z̄), with no symbolic
//!   expansion. Each coefficient carries its gradient with respect to the perturbations (forward-mode dual numbers).
//! * Arithmetic is in F_p[i], p = 2^61 − 1 (p ≡ 3 mod 4, so F_p[i] is a field). For a real field with rational
//!   coefficients V_k = i·W_k with W_k real; its reduction mod p is the "i" part.
//! * The frequency ω = √det may be irrational: it is represented by a square root of det in F_p. The map
//!   Z_(p)[ω] → F_p is a ring morphism, so a minor that is non-zero mod p is non-zero in Q(ω) ⊂ R.
//! * Hence (MIN-3): rank mod p ≤ true rank. A rank r found mod p certifies rank ≥ r. A value V_k(λ₀) ≠ 0 mod p
//!   certifies V_k(λ₀) ≠ 0. A value ≡ 0 mod p is only a check: the centre property is proved outside this module.
//! * Conclusion (MIN-2, Christopher 2005 th. 2.1, with the trace): at a centre, if V_1..V_r have independent linear
//!   parts, r small limit cycles bifurcate.
//!
//! The same core runs in floating-point complex numbers (`C64`) for cross-checks only (never a certificate).
//! Ported on 2026-12-20 from the thread prototype `pistes/hilbert-h3/code/focalrang`. AI-written, not yet reviewed.
use rug::{Integer, Rational};
use serde_json::{json, Value};
use std::ops::{Add, Mul, Neg, Sub};

/// Internal settings (zero-settings rule).
pub struct Rules {
    /// Mersenne prime 2^61 − 1: ≡ 3 mod 4, so −1 is not a square and F_p[i] is a field; products fit in u128.
    pub p: u64,
}
impl Rules {
    pub fn standard() -> Self {
        Rules { p: P61 }
    }
}

const P61: u64 = (1u64 << 61) - 1;

fn addm(a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= P61 {
        s - P61
    } else {
        s
    }
}
fn subm(a: u64, b: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + P61 - b
    }
}
fn mulm(a: u64, b: u64) -> u64 {
    let r = (a as u128) * (b as u128);
    addm((r as u64) & P61, (r >> 61) as u64)
}
fn powm(mut a: u64, mut e: u64) -> u64 {
    let mut r = 1u64;
    while e > 0 {
        if e & 1 == 1 {
            r = mulm(r, a);
        }
        a = mulm(a, a);
        e >>= 1;
    }
    r
}
fn invm(a: u64) -> Option<u64> {
    if a == 0 {
        None
    } else {
        Some(powm(a, P61 - 2))
    }
}

/// Reduction of a rational mod p; None if p divides the denominator.
pub fn rat_mod(q: &Rational) -> Option<u64> {
    let p = Integer::from(P61);
    let n = Integer::from(q.numer() % &p);
    let n = if n < 0 { n + &p } else { n };
    let d = Integer::from(q.denom() % &p);
    invm(d.to_u64().unwrap()).map(|di| mulm(n.to_u64().unwrap(), di))
}

/// Minimal interface of a field containing i, with conjugation.
pub trait Field: Clone + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Neg<Output = Self> {
    fn zero() -> Self;
    fn one() -> Self;
    fn i() -> Self;
    fn conj(&self) -> Self;
    fn inv(&self) -> Option<Self>;
    fn from_rat(q: &Rational) -> Option<Self>;
    fn is_zero(&self) -> bool;
    fn from_int(n: i64) -> Self;
}

/// a + b i in F_p[i].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub re: u64,
    pub im: u64,
}
impl Add for Fp2 {
    type Output = Fp2;
    fn add(self, o: Fp2) -> Fp2 {
        Fp2 { re: addm(self.re, o.re), im: addm(self.im, o.im) }
    }
}
impl Sub for Fp2 {
    type Output = Fp2;
    fn sub(self, o: Fp2) -> Fp2 {
        Fp2 { re: subm(self.re, o.re), im: subm(self.im, o.im) }
    }
}
impl Neg for Fp2 {
    type Output = Fp2;
    fn neg(self) -> Fp2 {
        Fp2 { re: subm(0, self.re), im: subm(0, self.im) }
    }
}
impl Mul for Fp2 {
    type Output = Fp2;
    fn mul(self, o: Fp2) -> Fp2 {
        Fp2 { re: subm(mulm(self.re, o.re), mulm(self.im, o.im)), im: addm(mulm(self.re, o.im), mulm(self.im, o.re)) }
    }
}
impl Field for Fp2 {
    fn zero() -> Self {
        Fp2 { re: 0, im: 0 }
    }
    fn one() -> Self {
        Fp2 { re: 1, im: 0 }
    }
    fn i() -> Self {
        Fp2 { re: 0, im: 1 }
    }
    fn conj(&self) -> Self {
        Fp2 { re: self.re, im: subm(0, self.im) }
    }
    fn inv(&self) -> Option<Self> {
        // 1/(a + bi) = (a − bi)/(a² + b²); a² + b² ≠ 0 for (a, b) ≠ 0 since −1 is not a square.
        let n = addm(mulm(self.re, self.re), mulm(self.im, self.im));
        invm(n).map(|ni| Fp2 { re: mulm(self.re, ni), im: mulm(subm(0, self.im), ni) })
    }
    fn from_rat(q: &Rational) -> Option<Self> {
        rat_mod(q).map(|r| Fp2 { re: r, im: 0 })
    }
    fn is_zero(&self) -> bool {
        self.re == 0 && self.im == 0
    }
    fn from_int(n: i64) -> Self {
        let r = if n >= 0 { (n as u64) % P61 } else { subm(0, ((-n) as u64) % P61) };
        Fp2 { re: r, im: 0 }
    }
}

/// Floating-point complex (cross-checks only).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct C64 {
    pub re: f64,
    pub im: f64,
}
impl Add for C64 {
    type Output = C64;
    fn add(self, o: C64) -> C64 {
        C64 { re: self.re + o.re, im: self.im + o.im }
    }
}
impl Sub for C64 {
    type Output = C64;
    fn sub(self, o: C64) -> C64 {
        C64 { re: self.re - o.re, im: self.im - o.im }
    }
}
impl Neg for C64 {
    type Output = C64;
    fn neg(self) -> C64 {
        C64 { re: -self.re, im: -self.im }
    }
}
impl Mul for C64 {
    type Output = C64;
    fn mul(self, o: C64) -> C64 {
        C64 { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re }
    }
}
impl Field for C64 {
    fn zero() -> Self {
        C64 { re: 0.0, im: 0.0 }
    }
    fn one() -> Self {
        C64 { re: 1.0, im: 0.0 }
    }
    fn i() -> Self {
        C64 { re: 0.0, im: 1.0 }
    }
    fn conj(&self) -> Self {
        C64 { re: self.re, im: -self.im }
    }
    fn inv(&self) -> Option<Self> {
        let n = self.re * self.re + self.im * self.im;
        if n == 0.0 {
            None
        } else {
            Some(C64 { re: self.re / n, im: -self.im / n })
        }
    }
    fn from_rat(q: &Rational) -> Option<Self> {
        Some(C64 { re: q.to_f64(), im: 0.0 })
    }
    fn is_zero(&self) -> bool {
        self.re == 0.0 && self.im == 0.0
    }
    fn from_int(n: i64) -> Self {
        C64 { re: n as f64, im: 0.0 }
    }
}

/// Dual number: value and gradient with respect to the m perturbations.
#[derive(Clone, Debug)]
pub struct Dual<K: Field> {
    pub v: K,
    pub g: Vec<K>,
}
impl<K: Field> Dual<K> {
    pub fn constant(v: K, m: usize) -> Self {
        Dual { v, g: vec![K::zero(); m] }
    }
    fn is_zero(&self) -> bool {
        self.v.is_zero() && self.g.iter().all(|x| x.is_zero())
    }
    /// self += c · a · b (first-order product of duals)
    fn add_product(&mut self, c: K, a: &Dual<K>, b: &Dual<K>) {
        self.v = self.v.clone() + c.clone() * a.v.clone() * b.v.clone();
        if self.g.is_empty() {
            return;
        }
        let cav = c.clone() * a.v.clone();
        let cbv = c * b.v.clone();
        for j in 0..self.g.len() {
            self.g[j] = self.g[j].clone() + cav.clone() * b.g[j].clone() + cbv.clone() * a.g[j].clone();
        }
    }
    fn scale(&self, c: K) -> Self {
        Dual { v: c.clone() * self.v.clone(), g: self.g.iter().map(|x| c.clone() * x.clone()).collect() }
    }
    fn conj(&self) -> Self {
        Dual { v: self.v.conj(), g: self.g.iter().map(|x| x.conj()).collect() }
    }
}

/// Term c · x^a y^b.
#[derive(Clone, Debug)]
pub struct Term {
    pub a: usize,
    pub b: usize,
    pub c: Rational,
}

/// All perturbations x^a y^b of the given degrees, in the first then in the second component.
pub fn full_perturbations(degrees: &[usize]) -> Vec<(usize, usize, bool)> {
    let mut v = Vec::new();
    for &second in &[false, true] {
        for &d in degrees {
            for a in (0..=d).rev() {
                v.push((a, d - a, second));
            }
        }
    }
    v
}

fn binom(n: usize, k: usize) -> i64 {
    let mut r: i64 = 1;
    for j in 0..k {
        r = r * (n - j) as i64 / (j + 1) as i64;
    }
    r
}

/// x^a y^b = 2^{-(a+b)} (−i)^b (z + w)^a (z − w)^b: coefficients on z^s w^t (s + t = a + b), indexed by s.
pub(crate) fn monomial_xy_to_zw<K: Field>(a: usize, b: usize) -> Vec<K> {
    let n = a + b;
    let mut c = vec![K::zero(); n + 1];
    for u in 0..=a {
        for v in 0..=b {
            let sign = if (b - v) % 2 == 0 { 1 } else { -1 };
            c[u + v] = c[u + v].clone() + K::from_int(sign * binom(a, u) * binom(b, v));
        }
    }
    let half = K::from_int(2).inv().expect("2 invertible");
    let mut f = K::one();
    for _ in 0..n {
        f = f * half.clone();
    }
    for _ in 0..b {
        f = f * (-K::i());
    }
    c.into_iter().map(|x| x * f.clone()).collect()
}

/// Complex coefficients a_st (z^s w^t) of ż = i z + Σ a_st z^s w^t, as duals, for the real field
/// ẋ = −y + P, ẏ = x + Q (P, Q of degree ≥ 2 given in K) and the perturbation list. Table by degree d, then s.
pub fn complex_form<K: Field>(
    p: &[(usize, usize, K)],
    q: &[(usize, usize, K)],
    perts: &[(usize, usize, bool)],
) -> Option<Vec<Vec<Dual<K>>>> {
    let m = perts.len();
    let deg = p.iter().chain(q.iter()).map(|t| t.0 + t.1).chain(perts.iter().map(|t| t.0 + t.1)).max()?;
    let mut tab: Vec<Vec<Dual<K>>> = (0..=deg).map(|d| vec![Dual::constant(K::zero(), m); d + 1]).collect();
    let add = |tab: &mut Vec<Vec<Dual<K>>>, a: usize, b: usize, coef: K, grad: Option<usize>| {
        for (s, cz) in monomial_xy_to_zw::<K>(a, b).into_iter().enumerate() {
            let d = &mut tab[a + b][s];
            match grad {
                None => d.v = d.v.clone() + coef.clone() * cz,
                Some(j) => d.g[j] = d.g[j].clone() + coef.clone() * cz,
            }
        }
    };
    for (a, b, c) in p {
        if a + b < 2 {
            return None;
        }
        add(&mut tab, *a, *b, c.clone(), None);
    }
    for (a, b, c) in q {
        if a + b < 2 {
            return None;
        }
        add(&mut tab, *a, *b, c.clone() * K::i(), None);
    }
    for (j, &(a, b, second)) in perts.iter().enumerate() {
        if a + b < 2 {
            return None;
        }
        add(&mut tab, a, b, if second { K::i() } else { K::one() }, Some(j));
    }
    Some(tab)
}

/// Focal values V_1..V_kmax (duals) by the recurrence of F = z w + …; the field is divided by i:
/// z' = z + Σ A z^p w^q, w' = −w + Σ B z^q w^p with A = −i a, B = −i ā.
pub fn focal_values<K: Field>(coef: &[Vec<Dual<K>>], m: usize, kmax: usize) -> Option<Vec<Dual<K>>> {
    Some(focal_form(coef, m, kmax)?.0)
}

/// Retain the polynomial as well as its resonant coefficients, so a
/// validated flow can bound the two remaining homogeneous error terms.
pub(crate) fn focal_form<K: Field>(
    coef: &[Vec<Dual<K>>],
    m: usize,
    kmax: usize,
) -> Option<(Vec<Dual<K>>, Vec<Vec<Dual<K>>>)> {
    let mi = -K::i();
    let deg = coef.len() - 1;
    let a: Vec<Vec<Dual<K>>> = coef.iter().map(|r| r.iter().map(|x| x.scale(mi.clone())).collect()).collect();
    let b: Vec<Vec<Dual<K>>> = coef.iter().map(|r| r.iter().map(|x| x.conj().scale(mi.clone())).collect()).collect();
    let nmax = 2 * kmax + 2;
    let mut f: Vec<Vec<Dual<K>>> = (0..=nmax).map(|n| vec![Dual::constant(K::zero(), m); n + 1]).collect();
    f[2][1] = Dual::constant(K::one(), m);
    let mut v = Vec::new();
    for n in 3..=nmax {
        let mut s: Vec<Dual<K>> = vec![Dual::constant(K::zero(), m); n + 1];
        // Only 2 ≤ mp < n contributes. Restrict d before subtracting to avoid unsigned underflow.
        for d in 2..=deg.min(n - 1) {
            let mp = n + 1 - d; // degree of the F term: (mp − 1) + d = n
            for p in 0..=mp {
                let q = mp - p;
                if f[mp][p].is_zero() {
                    continue;
                }
                let fpq = f[mp][p].clone();
                for ss in 0..=d {
                    let tt = d - ss;
                    if p > 0 {
                        s[p - 1 + ss].add_product(K::from_int(p as i64), &a[d][ss], &fpq);
                    }
                    if q > 0 {
                        s[p + tt].add_product(K::from_int(q as i64), &b[d][ss], &fpq);
                    }
                }
            }
        }
        for j in 0..=n {
            let k = n - j;
            if j == k {
                v.push(s[j].clone());
                f[n][j] = Dual::constant(K::zero(), m);
            } else {
                f[n][j] = s[j].scale(-K::from_int(j as i64 - k as i64).inv()?);
            }
        }
    }
    Some((v, f))
}

/// Ranks of the first k rows, k = 1.., mod p (reduced row echelon form).
pub fn successive_ranks(rows: &[Vec<u64>]) -> Vec<usize> {
    let mut basis: Vec<(usize, Vec<u64>)> = Vec::new();
    let mut out = Vec::new();
    for l in rows {
        let mut r = l.clone();
        for (piv, bl) in &basis {
            let c = r[*piv];
            if c != 0 {
                for j in 0..r.len() {
                    r[j] = subm(r[j], mulm(c, bl[j]));
                }
            }
        }
        if let Some(piv) = r.iter().position(|&x| x != 0) {
            let inv = invm(r[piv]).unwrap();
            for x in r.iter_mut() {
                *x = mulm(*x, inv);
            }
            for (_, bl) in basis.iter_mut() {
                let c = bl[piv];
                if c != 0 {
                    for j in 0..bl.len() {
                        bl[j] = subm(bl[j], mulm(c, r[j]));
                    }
                }
            }
            basis.push((piv, r));
        }
        out.push(basis.len());
    }
    out
}

/// Report of the mod-p computation.
#[derive(Debug, Clone)]
pub struct Report {
    /// V_k(λ₀) ≡ 0 mod p (check only), k = 1..kmax
    pub v_zero: Vec<bool>,
    /// Re V_k ≡ 0 (value and gradient): reality check of the field
    pub re_zero: bool,
    /// rank of the linear parts of V_1..V_k
    pub ranks: Vec<usize>,
    /// largest k with V_1..V_k independent
    pub independent: usize,
    /// first k with V_k(λ₀) ≠ 0 mod p (order of the weak focus, certified), if any
    pub first_nonzero: Option<usize>,
    /// W_k(λ₀) mod p, where V_k = i·W_k: lets an independent program compare its own V_k at the same point
    pub w_mod_p: Vec<u64>,
}

pub fn report_from_coef(coef: &[Vec<Dual<Fp2>>], m: usize, kmax: usize) -> Option<Report> {
    let v = focal_values::<Fp2>(coef, m, kmax)?;
    let mut re_zero = true;
    let mut rows = Vec::new();
    let mut v_zero = Vec::new();
    let w_mod_p: Vec<u64> = v.iter().map(|vk| vk.v.im).collect();
    for vk in &v {
        if vk.v.re != 0 || vk.g.iter().any(|x| x.re != 0) {
            re_zero = false;
        }
        v_zero.push(vk.v.im == 0);
        rows.push(vk.g.iter().map(|x| x.im).collect::<Vec<u64>>());
    }
    let ranks = successive_ranks(&rows);
    let independent = ranks.iter().enumerate().take_while(|(k, &r)| r == k + 1).count();
    let first_nonzero = v_zero.iter().position(|&z| !z).map(|i| i + 1);
    Some(Report { v_zero, re_zero, ranks, independent, first_nonzero, w_mod_p })
}

// ---------------------------------------------------------------------------------------------
// Normalization of a general equilibrium (exact checks in rationals, then mod p).
// ---------------------------------------------------------------------------------------------

/// General field ẋ = f(x, y), ẏ = g(x, y) (full polynomials) and an equilibrium.
#[derive(Clone, Debug)]
pub struct GeneralField {
    pub f: Vec<Term>,
    pub g: Vec<Term>,
    pub point: (Rational, Rational),
}

type PolyP = std::collections::BTreeMap<(usize, usize), u64>;

fn padd(p: &mut PolyP, k: (usize, usize), c: u64) {
    let e = p.entry(k).or_insert(0);
    *e = addm(*e, c);
}
fn pmul(p: &PolyP, q: &PolyP) -> PolyP {
    let mut r = PolyP::new();
    for (&(a, b), &c) in p {
        for (&(a2, b2), &c2) in q {
            padd(&mut r, (a + a2, b + b2), mulm(c, c2));
        }
    }
    r
}
fn ppow(p: &PolyP, n: usize) -> PolyP {
    let mut r = PolyP::new();
    r.insert((0, 0), 1);
    for _ in 0..n {
        r = pmul(&r, p);
    }
    r
}
/// Substitution x = lx·(X, Y, 1), y = ly·(X, Y, 1) into Σ c x^a y^b (mod p).
fn substitute(terms: &[(usize, usize, u64)], lx: [u64; 3], ly: [u64; 3]) -> PolyP {
    let lin = |l: [u64; 3]| {
        let mut p = PolyP::new();
        padd(&mut p, (1, 0), l[0]);
        padd(&mut p, (0, 1), l[1]);
        padd(&mut p, (0, 0), l[2]);
        p
    };
    let (px, py) = (lin(lx), lin(ly));
    let mut r = PolyP::new();
    for &(a, b, c) in terms {
        for (k, v) in pmul(&ppow(&px, a), &ppow(&py, b)) {
            padd(&mut r, k, mulm(v, c));
        }
    }
    r.retain(|_, v| *v != 0);
    r
}
fn eval_rat(ts: &[Term], x: &Rational, y: &Rational) -> Rational {
    let mut s = Rational::new();
    for t in ts {
        let mut m = t.c.clone();
        for _ in 0..t.a {
            m *= x;
        }
        for _ in 0..t.b {
            m *= y;
        }
        s += m;
    }
    s
}
fn derive_rat(ts: &[Term], dx: bool) -> Vec<Term> {
    ts.iter()
        .filter_map(|t| {
            let e = if dx { t.a } else { t.b };
            if e == 0 {
                return None;
            }
            let c = Rational::from(&t.c * e as u32);
            Some(if dx { Term { a: t.a - 1, b: t.b, c } } else { Term { a: t.a, b: t.b - 1, c } })
        })
        .collect()
}

/// Normalized field ẋ = −y + P, ẏ = x + Q mod p, with the exact determinant.
pub struct Normalized {
    pub p: Vec<(usize, usize, Fp2)>,
    pub q: Vec<(usize, usize, Fp2)>,
    pub det: Rational,
    pub degree: usize,
}

/// Checks in rationals: equilibrium, zero trace, positive determinant; then normalizes mod p
/// (x = x0 + X + (a/ω) Y, y = y0 + (c/ω) Y, time divided by ω).
pub fn normalize(ch: &GeneralField) -> Result<Normalized, String> {
    let (x0, y0) = (&ch.point.0, &ch.point.1);
    if eval_rat(&ch.f, x0, y0) != 0 || eval_rat(&ch.g, x0, y0) != 0 {
        return Err("the point is not an equilibrium (exact)".into());
    }
    let ja = eval_rat(&derive_rat(&ch.f, true), x0, y0);
    let jb = eval_rat(&derive_rat(&ch.f, false), x0, y0);
    let jc = eval_rat(&derive_rat(&ch.g, true), x0, y0);
    let jd = eval_rat(&derive_rat(&ch.g, false), x0, y0);
    if Rational::from(&ja + &jd) != 0 {
        return Err("non-zero trace (exact): not a linear centre".into());
    }
    let det = Rational::from(&ja * &jd) - Rational::from(&jb * &jc);
    if det <= 0 {
        return Err("determinant ≤ 0 (exact): eigenvalues are not ±iω".into());
    }
    if jc == 0 {
        return Err("∂g/∂x is zero at the point: swap x and y in the input".into());
    }
    let dm = rat_mod(&det).ok_or("det not invertible mod p")?;
    let om = powm(dm, (P61 + 1) / 4);
    if mulm(om, om) != dm {
        return Err("det is not a square mod p: choose another point".into());
    }
    let om_inv = invm(om).unwrap();
    let a_ = rat_mod(&ja).ok_or("mod p")?;
    let c_inv = invm(rat_mod(&jc).ok_or("mod p")?).ok_or("c ≡ 0 mod p")?;
    let tm = |ts: &[Term]| -> Result<Vec<(usize, usize, u64)>, String> {
        ts.iter().map(|t| rat_mod(&t.c).map(|c| (t.a, t.b, c)).ok_or_else(|| "mod p".to_string())).collect()
    };
    let lx = [1, mulm(a_, om_inv), rat_mod(x0).ok_or("mod p")?];
    let ly = [0, mulm(rat_mod(&jc).unwrap(), om_inv), rat_mod(y0).ok_or("mod p")?];
    let f1 = substitute(&tm(&ch.f)?, lx, ly);
    let f2 = substitute(&tm(&ch.g)?, lx, ly);
    // Ẋ = (F1 − (a/c) F2)/ω ; Ẏ = F2/c
    let (mut nx, mut ny) = (PolyP::new(), PolyP::new());
    let ac = mulm(a_, c_inv);
    for (&k, &v) in &f1 {
        padd(&mut nx, k, mulm(v, om_inv));
    }
    for (&k, &v) in &f2 {
        padd(&mut nx, k, subm(0, mulm(mulm(v, ac), om_inv)));
        padd(&mut ny, k, mulm(v, c_inv));
    }
    nx.retain(|_, v| *v != 0);
    ny.retain(|_, v| *v != 0);
    let get = |p: &PolyP, k| *p.get(&k).unwrap_or(&0);
    if get(&nx, (0, 0)) != 0
        || get(&ny, (0, 0)) != 0
        || get(&nx, (1, 0)) != 0
        || get(&nx, (0, 1)) != P61 - 1
        || get(&ny, (1, 0)) != 1
        || get(&ny, (0, 1)) != 0
    {
        return Err("inconsistent normalization mod p".into());
    }
    let degree = nx.keys().chain(ny.keys()).map(|k| k.0 + k.1).max().unwrap_or(1);
    let high = |p: &PolyP| {
        p.iter().filter(|(k, _)| k.0 + k.1 >= 2).map(|(k, &v)| (k.0, k.1, Fp2 { re: v, im: 0 })).collect::<Vec<_>>()
    };
    Ok(Normalized { p: high(&nx), q: high(&ny), det, degree })
}

/// General centre: normalization, then the full perturbation of degrees 2..degree.
pub fn analyze_general(ch: &GeneralField, kmax: usize) -> Result<(Normalized, Report), String> {
    let n = normalize(ch)?;
    let perts = full_perturbations(&(2..=n.degree).collect::<Vec<_>>());
    let coef = complex_form::<Fp2>(&n.p, &n.q, &perts).ok_or("complex form")?;
    let r = report_from_coef(&coef, perts.len(), kmax).ok_or("recurrence")?;
    Ok((n, r))
}

/// Complex term z^p z̄^q with coefficient c + Σ_j μ_j d_j (Gaussian rationals as (re, im)).
#[derive(Clone, Debug)]
pub struct ComplexTerm {
    pub p: usize,
    pub q: usize,
    pub c: (Rational, Rational),
    pub d: Vec<(Rational, Rational)>,
}

/// Family ż = i z + Σ a_pq z^p z̄^q with a_pq affine in m real parameters, at μ given by the constants.
pub fn analyze_complex(terms: &[ComplexTerm], m: usize, kmax: usize) -> Option<Report> {
    let deg = terms.iter().map(|t| t.p + t.q).max()?;
    let mut tab: Vec<Vec<Dual<Fp2>>> = (0..=deg).map(|d| vec![Dual::constant(Fp2::zero(), m); d + 1]).collect();
    let z = |re: &Rational, im: &Rational| -> Option<Fp2> { Some(Fp2 { re: rat_mod(re)?, im: rat_mod(im)? }) };
    for t in terms {
        if t.p + t.q < 2 || t.d.len() != m {
            return None;
        }
        let e = &mut tab[t.p + t.q][t.p];
        e.v = e.v + z(&t.c.0, &t.c.1)?;
        for j in 0..m {
            e.g[j] = e.g[j] + z(&t.d[j].0, &t.d[j].1)?;
        }
    }
    report_from_coef(&tab, m, kmax)
}

// ---------------------------------------------------------------------------------------------
// JSON (command "focal_rank" of api::call)
// ---------------------------------------------------------------------------------------------

fn terms_json(v: &Value, key: &str) -> Result<Vec<Term>, String> {
    v[key]
        .as_array()
        .ok_or_else(|| format!("focal_rank: field \"{key}\" missing"))?
        .iter()
        .map(|t| {
            Ok(Term {
                a: t[0].as_u64().ok_or("exponent a")? as usize,
                b: t[1].as_u64().ok_or("exponent b")? as usize,
                c: crate::api::q(&t[2])?,
            })
        })
        .collect()
}

fn report_json(r: &Report) -> Value {
    json!({"ranks": r.ranks, "independent": r.independent, "re_zero": r.re_zero,
           "v_zero_mod_p": r.v_zero, "first_nonzero": r.first_nonzero,
           "w_mod_p": r.w_mod_p.iter().map(|w| w.to_string()).collect::<Vec<_>>(), "p": P61.to_string(),
           "statement": "rank mod p ≤ rank over Q(ω) (MIN-3); at a centre, independent linear parts of V_1..V_r \
                         give r small limit cycles with the trace (MIN-2, Christopher 2005 th. 2.1); \
                         V_k ≡ 0 mod p is only a check"})
}

/// Two inputs: {"f", "g", "point", "kmax"} (general equilibrium, full perturbation of its degree), or
/// {"complex": [{"p", "q", "c": [re, im], "d": [[re, im], …]}], "params": m, "kmax"} (affine complex family).
pub fn call_json(d: &Value, _rules: &Rules) -> Result<Value, String> {
    let kmax = d["kmax"].as_u64().ok_or("focal_rank: field \"kmax\" missing")? as usize;
    if d["complex"].is_array() {
        let m = d["params"].as_u64().ok_or("focal_rank: field \"params\" missing")? as usize;
        let mut terms = Vec::new();
        for t in d["complex"].as_array().unwrap() {
            let c = (crate::api::q(&t["c"][0])?, crate::api::q(&t["c"][1])?);
            let mut dd = Vec::new();
            for j in 0..m {
                dd.push((crate::api::q(&t["d"][j][0])?, crate::api::q(&t["d"][j][1])?));
            }
            terms.push(ComplexTerm {
                p: t["p"].as_u64().ok_or("p")? as usize,
                q: t["q"].as_u64().ok_or("q")? as usize,
                c,
                d: dd,
            });
        }
        let r = analyze_complex(&terms, m, kmax).ok_or("focal_rank: a denominator is divisible by p")?;
        return Ok(report_json(&r));
    }
    let pt = d["point"].as_array().ok_or("focal_rank: field \"point\" missing")?;
    let ch = GeneralField {
        f: terms_json(d, "f")?,
        g: terms_json(d, "g")?,
        point: (crate::api::q(&pt[0])?, crate::api::q(&pt[1])?),
    };
    let (n, r) = analyze_general(&ch, kmax)?;
    let mut out = report_json(&r);
    out["det"] = json!(n.det.to_string());
    out["degree"] = json!(n.degree);
    Ok(out)
}

// ---------------------------------------------------------------------------------------------
// Exact judge along a curve (THEORIE-MINORATION MIN-8): Gaussian rationals and truncated series in ε.
// ---------------------------------------------------------------------------------------------

/// a + b i with a, b exact rationals.
#[derive(Clone, Debug, PartialEq)]
pub struct QI {
    pub re: Rational,
    pub im: Rational,
}
impl Add for QI {
    type Output = QI;
    fn add(self, o: QI) -> QI {
        QI { re: self.re + o.re, im: self.im + o.im }
    }
}
impl Sub for QI {
    type Output = QI;
    fn sub(self, o: QI) -> QI {
        QI { re: self.re - o.re, im: self.im - o.im }
    }
}
impl Neg for QI {
    type Output = QI;
    fn neg(self) -> QI {
        QI { re: -self.re, im: -self.im }
    }
}
impl Mul for QI {
    type Output = QI;
    fn mul(self, o: QI) -> QI {
        let re = Rational::from(&self.re * &o.re) - Rational::from(&self.im * &o.im);
        let im = Rational::from(&self.re * &o.im) + Rational::from(&self.im * &o.re);
        QI { re, im }
    }
}
impl Field for QI {
    fn zero() -> Self {
        QI { re: Rational::new(), im: Rational::new() }
    }
    fn one() -> Self {
        QI { re: Rational::from(1), im: Rational::new() }
    }
    fn i() -> Self {
        QI { re: Rational::new(), im: Rational::from(1) }
    }
    fn conj(&self) -> Self {
        QI { re: self.re.clone(), im: Rational::from(-&self.im) }
    }
    fn inv(&self) -> Option<Self> {
        let n = Rational::from(&self.re * &self.re) + Rational::from(&self.im * &self.im);
        if n == 0 {
            return None;
        }
        Some(QI { re: Rational::from(&self.re / &n), im: Rational::from(-&self.im) / &n })
    }
    fn from_rat(q: &Rational) -> Option<Self> {
        Some(QI { re: q.clone(), im: Rational::new() })
    }
    fn is_zero(&self) -> bool {
        self.re == 0 && self.im == 0
    }
    fn from_int(n: i64) -> Self {
        QI { re: Rational::from(n), im: Rational::new() }
    }
}

/// Truncated power series c_0 + c_1 ε + … + c_{N−1} ε^{N−1} (ε real, so conjugation acts on coefficients).
#[derive(Clone, Debug, PartialEq)]
pub struct Jet<K: Field, const N: usize>(pub Vec<K>);
impl<K: Field, const N: usize> Jet<K, N> {
    pub fn constant(c: K) -> Self {
        let mut v = vec![K::zero(); N];
        v[0] = c;
        Jet(v)
    }
}
impl<K: Field, const N: usize> Add for Jet<K, N> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Jet(self.0.into_iter().zip(o.0).map(|(a, b)| a + b).collect())
    }
}
impl<K: Field, const N: usize> Sub for Jet<K, N> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Jet(self.0.into_iter().zip(o.0).map(|(a, b)| a - b).collect())
    }
}
impl<K: Field, const N: usize> Neg for Jet<K, N> {
    type Output = Self;
    fn neg(self) -> Self {
        Jet(self.0.into_iter().map(|a| -a).collect())
    }
}
impl<K: Field, const N: usize> Mul for Jet<K, N> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        let mut r = vec![K::zero(); N];
        for (i, a) in self.0.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in o.0.iter().enumerate().take(N - i) {
                if !b.is_zero() {
                    r[i + j] = r[i + j].clone() + a.clone() * b.clone();
                }
            }
        }
        Jet(r)
    }
}
impl<K: Field, const N: usize> Field for Jet<K, N> {
    fn zero() -> Self {
        Jet(vec![K::zero(); N])
    }
    fn one() -> Self {
        Self::constant(K::one())
    }
    fn i() -> Self {
        Self::constant(K::i())
    }
    fn conj(&self) -> Self {
        Jet(self.0.iter().map(|a| a.conj()).collect())
    }
    /// Series inverse; exists when the constant term is invertible (only integer constants are inverted here).
    fn inv(&self) -> Option<Self> {
        let i0 = self.0[0].inv()?;
        let mut r = vec![K::zero(); N];
        r[0] = i0.clone();
        for n in 1..N {
            let mut s = K::zero();
            for k in 1..=n {
                s = s + self.0[k].clone() * r[n - k].clone();
            }
            r[n] = -(i0.clone() * s);
        }
        Some(Jet(r))
    }
    fn from_rat(q: &Rational) -> Option<Self> {
        K::from_rat(q).map(Self::constant)
    }
    fn is_zero(&self) -> bool {
        self.0.iter().all(|a| a.is_zero())
    }
    fn from_int(n: i64) -> Self {
        Self::constant(K::from_int(n))
    }
}

/// Number of distinct real roots of a squarefree polynomial (coefficients by increasing degree) in (0, ∞), by Sturm.
/// Returns None if the polynomial is not squarefree (a multiple root is not certified as simple).
pub fn positive_simple_roots(p: &[Rational]) -> Option<usize> {
    let trim = |mut v: Vec<Rational>| {
        while v.len() > 1 && *v.last().unwrap() == 0 {
            v.pop();
        }
        v
    };
    let rem = |a: &[Rational], b: &[Rational]| -> Vec<Rational> {
        let mut r = a.to_vec();
        let db = b.len() - 1;
        while r.len() > db && !(r.len() == 1 && r[0] == 0) {
            let c = Rational::from(r.last().unwrap() / b.last().unwrap());
            let sh = r.len() - 1 - db;
            for (k, bk) in b.iter().enumerate() {
                r[sh + k] -= Rational::from(&c * bk);
            }
            r.pop();
            if r.is_empty() {
                r.push(Rational::new());
            }
        }
        trim(r)
    };
    let p = trim(p.to_vec());
    if p.len() <= 1 {
        return Some(0);
    }
    let dp: Vec<Rational> = trim(p.iter().enumerate().skip(1).map(|(k, c)| Rational::from(c * k as u32)).collect());
    let mut seq = vec![p.clone(), dp];
    loop {
        let n = seq.len();
        let r = rem(&seq[n - 2], &seq[n - 1]);
        if r.len() == 1 && r[0] == 0 {
            break;
        }
        seq.push(r.into_iter().map(|c| -c).collect());
    }
    if seq.last().unwrap().len() > 1 {
        return None; // gcd(p, p') non-constant: multiple root
    }
    let sign_changes = |vals: Vec<i32>| {
        let v: Vec<i32> = vals.into_iter().filter(|&s| s != 0).collect();
        v.windows(2).filter(|w| w[0] != w[1]).count()
    };
    let sgn = |q: &Rational| {
        if *q > 0 {
            1
        } else if *q < 0 {
            -1
        } else {
            0
        }
    };
    // at 0⁺: sign of the lowest non-zero coefficient; at +∞: sign of the leading coefficient
    let at0 = seq.iter().map(|q| q.iter().find(|c| **c != 0).map(sgn).unwrap_or(0)).collect();
    let atinf = seq.iter().map(|q| sgn(q.last().unwrap())).collect();
    Some(sign_changes(at0) - sign_changes(atinf))
}

/// Result of the curve judge.
#[derive(Debug, Clone)]
pub struct CurveReport {
    /// for each j = 0..=K: order in ε of c_j (None = vanishes to the truncation order) and leading coefficient
    pub orders: Vec<(Option<usize>, Rational)>,
    /// first K with c_K(λ(0)) ≠ 0
    pub k_end: Option<usize>,
    /// edges of the lower Newton polygon: (first j, last j, slope β as a rational, positive simple roots)
    pub edges: Vec<(usize, usize, Rational, Option<usize>)>,
    /// certified lower bound on the number of small limit cycles, if every edge concluded
    pub cycles: Option<usize>,
}

/// MIN-8 judge. `coef` is the table of a_st(ε) (degree ≥ 2) of ż = (σ(ε) + i) z + Σ a_st z^s z̄^t, and `sigma` is
/// σ(ε). Coefficients of the displacement, up to the common factor π: c_0 = 2σ, c_k = −W_k (V_k = i W_k). The
/// relative sign of c_0 and c_k is checked by the test `stable_sign_convention`.
pub fn judge_curve<const N: usize>(coef: &[Vec<Jet<QI, N>>], sigma: &[Rational], kmax: usize) -> Option<CurveReport> {
    let tab: Vec<Vec<Dual<Jet<QI, N>>>> =
        coef.iter().map(|r| r.iter().map(|x| Dual { v: x.clone(), g: vec![] }).collect()).collect();
    let v = focal_values::<Jet<QI, N>>(&tab, 0, kmax)?;
    let mut series: Vec<Vec<Rational>> = Vec::new();
    let mut s0 = vec![Rational::new(); N];
    for (k, c) in sigma.iter().enumerate().take(N) {
        s0[k] = Rational::from(c * 2u32);
    }
    series.push(s0);
    for vk in &v {
        if vk.v.0.iter().any(|c| c.re != 0) {
            return None; // not a real field: Re V_k must vanish identically
        }
        series.push(vk.v.0.iter().map(|c| Rational::from(-&c.im)).collect());
    }
    let orders: Vec<(Option<usize>, Rational)> = series
        .iter()
        .map(|s| match s.iter().position(|c| *c != 0) {
            Some(o) => (Some(o), s[o].clone()),
            None => (None, Rational::new()),
        })
        .collect();
    let k_end = orders.iter().position(|(o, _)| *o == Some(0));
    let mut rep = CurveReport { orders: orders.clone(), k_end, edges: vec![], cycles: None };
    let k_end = match k_end {
        Some(k) => k,
        None => return Some(rep),
    };
    // lower convex hull of (j, ν_j), unknown orders placed at height N (a lower bound)
    let h = |j: usize| -> (Rational, bool) {
        match orders[j].0 {
            Some(o) => (Rational::from(o as u32), true),
            None => (Rational::from(N as u32), false),
        }
    };
    let pts: Vec<usize> = (0..=k_end).collect();
    let mut hull: Vec<usize> = Vec::new();
    for &j in &pts {
        while hull.len() >= 2 {
            let (a, b) = (hull[hull.len() - 2], hull[hull.len() - 1]);
            // remove b if it lies on or above the segment a → j
            let (ha, hb, hj) = (h(a).0, h(b).0, h(j).0);
            let lhs = Rational::from(&hb - &ha) * Rational::from((j - a) as u32);
            let rhs = Rational::from(&hj - &ha) * Rational::from((b - a) as u32);
            if lhs >= rhs {
                hull.pop();
            } else {
                break;
            }
        }
        hull.push(j);
    }
    let mut total = 0usize;
    let mut ok = true;
    for w in hull.windows(2) {
        let (a, b) = (w[0], w[1]);
        if !h(a).1 || !h(b).1 {
            ok = false; // a hull vertex is an unknown order: raise N
        }
        let beta = Rational::from(&h(a).0 - &h(b).0) / Rational::from((b - a) as u32);
        if beta <= 0 {
            continue;
        }
        // polynomial of the points on this edge, in u, shifted to start at degree 0
        let mut poly = vec![Rational::new(); b - a + 1];
        for j in a..=b {
            let on = Rational::from(&h(j).0 - &h(a).0) + Rational::from(&beta * (j - a) as u32) == 0;
            if on {
                if !h(j).1 {
                    ok = false;
                }
                poly[j - a] = orders[j].1.clone();
            }
        }
        let roots = positive_simple_roots(&poly);
        match roots {
            Some(r) => total += r,
            None => ok = false,
        }
        rep.edges.push((a, b, beta, roots));
    }
    if ok {
        rep.cycles = Some(total);
    }
    Some(rep)
}

const JET_ORDER: usize = 24;

/// JSON command "focal_curve": {"complex": [{"p","q","c":[re,im],"d":[[re,im],…]}], "params": m,
/// "curve": [[λ_1 coefficients by increasing power of ε], …], "sigma": [coefficients of σ(ε)], "kmax"}.
/// The parameters are λ(ε) (polynomials with rational coefficients); a_pq(ε) = c + Σ_j d_j λ_j(ε).
pub fn curve_json(d: &Value) -> Result<Value, String> {
    let kmax = d["kmax"].as_u64().ok_or("focal_curve: field \"kmax\" missing")? as usize;
    let m = d["params"].as_u64().ok_or("focal_curve: field \"params\" missing")? as usize;
    let rats = |v: &Value| -> Result<Vec<Rational>, String> {
        v.as_array().ok_or("focal_curve: list expected")?.iter().map(crate::api::q).collect()
    };
    let curve: Vec<Vec<Rational>> = match d["curve"].as_array() {
        Some(a) => a.iter().map(rats).collect::<Result<_, _>>()?,
        None => vec![vec![Rational::new()]; m],
    };
    if curve.len() != m || curve.iter().any(|c| c.len() > JET_ORDER) {
        return Err(format!("focal_curve: \"curve\" needs {m} polynomials of at most {JET_ORDER} coefficients"));
    }
    let sigma = if d["sigma"].is_array() { rats(&d["sigma"])? } else { vec![] };
    let terms = d["complex"].as_array().ok_or("focal_curve: field \"complex\" missing")?;
    let mut deg = 0;
    let mut parsed = Vec::new();
    for t in terms {
        let (p, q) = (t["p"].as_u64().ok_or("p")? as usize, t["q"].as_u64().ok_or("q")? as usize);
        if p + q < 2 {
            return Err("focal_curve: terms of degree ≥ 2 only (the trace goes in \"sigma\")".into());
        }
        deg = deg.max(p + q);
        let c = QI { re: crate::api::q(&t["c"][0])?, im: crate::api::q(&t["c"][1])? };
        let mut dd = Vec::new();
        for j in 0..m {
            dd.push(QI { re: crate::api::q(&t["d"][j][0])?, im: crate::api::q(&t["d"][j][1])? });
        }
        parsed.push((p, q, c, dd));
    }
    let lam: Vec<Jet<QI, JET_ORDER>> = curve
        .iter()
        .map(|c| {
            let mut v = vec![QI::zero(); JET_ORDER];
            for (k, x) in c.iter().enumerate() {
                v[k] = QI { re: x.clone(), im: Rational::new() };
            }
            Jet(v)
        })
        .collect();
    let mut tab: Vec<Vec<Jet<QI, JET_ORDER>>> = (0..=deg).map(|d| vec![Jet::zero(); d + 1]).collect();
    for (p, q, c, dd) in parsed {
        let mut a = Jet::constant(c);
        for j in 0..m {
            a = a + Jet::constant(dd[j].clone()) * lam[j].clone();
        }
        let e = &mut tab[p + q][p];
        *e = e.clone() + a;
    }
    let r = judge_curve::<JET_ORDER>(&tab, &sigma, kmax).ok_or("focal_curve: not a real field (Re V_k ≠ 0)")?;
    Ok(json!({
        "orders": r.orders.iter().map(|(o, c)| json!({"order": o, "leading": c.to_string()})).collect::<Vec<_>>(),
        "k_end": r.k_end,
        "edges": r.edges.iter().map(|(a, b, beta, n)| json!({"from": a, "to": b, "beta": beta.to_string(),
                 "positive_simple_roots": n})).collect::<Vec<_>>(),
        "cycles": r.cycles,
        "truncation": JET_ORDER,
        "statement": "c_0 = 2σ, c_k = −W_k (up to π); exact orders and leading coefficients along λ(ε); each edge of \
                      the lower Newton polygon of slope −β gives as many small limit cycles of size r² ≍ ε^β as its \
                      polynomial has simple positive roots (THEORIE-MINORATION MIN-8); requires c_K(λ(0)) ≠ 0"
    }))
}

pub mod equilibrium_indices;
pub(crate) mod origin;
pub(crate) mod submersion;
