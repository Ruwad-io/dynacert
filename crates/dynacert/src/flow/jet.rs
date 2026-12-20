//! Taylor jets by automatic differentiation.
//!
//! One implementation, generic over the number type (`JetNum`): `Iv` (enclosures, directed rounding: every sum
//! and product encloses the exact value) for the validated flow, `f64` for the search layer (orbits, tubes).
//! Fields are sparse (list of monomials); the series are built order by order, each new coefficient of each
//! product costs O(k), so a jet of order p costs O(p²) per monomial factor (the former dense version, kept in
//! the tests as the reference, recomputed every product at every order: O(p³)).
use crate::arith::{Iv, Num};
use crate::poly::Poly;

pub(crate) fn pt(a: f64) -> Iv {
    Iv { lo: a, hi: a }
}
fn zero_(c: &Iv) -> bool {
    c.lo == 0.0 && c.hi == 0.0
}
/// a / b, None if 0 ∈ b (or |b| subnormal)
pub(crate) fn div(a: &Iv, b: &Iv) -> Option<Iv> {
    if (b.lo <= 0.0 && b.hi >= 0.0) || b.lo.abs().min(b.hi.abs()) < 1e-100 {
        return None;
    }
    let inv = Iv { lo: (1.0 / b.hi).next_down(), hi: (1.0 / b.lo).next_up() };
    Some(a.mul(&inv))
}
/// non-zero monomials (exponents, coefficient)
pub(crate) fn monomials(p: &Poly<Iv>) -> Vec<(Vec<usize>, Iv)> {
    let mut out = vec![];
    for (idx, c) in p.c.iter().enumerate() {
        if zero_(c) {
            continue;
        }
        let mut e = vec![0; p.deg.len()];
        let mut r = idx;
        for v in (0..p.deg.len()).rev() {
            e[v] = r % (p.deg[v] + 1);
            r /= p.deg[v] + 1;
        }
        out.push((e, *c));
    }
    out
}
/// polynomial from monomials (tightest degrees)
pub(crate) fn from_(n: usize, mon: &[(Vec<usize>, Iv)]) -> Poly<Iv> {
    let mut deg = vec![0; n];
    for (e, _) in mon {
        for v in 0..n {
            deg[v] = deg[v].max(e[v]);
        }
    }
    let mut p = Poly::<Iv>::zeros(deg);
    for (e, c) in mon {
        let mut idx = 0;
        for v in 0..n {
            idx = idx * (p.deg[v] + 1) + e[v];
        }
        p.c[idx] = p.c[idx].add(c);
    }
    p
}
pub(crate) fn derive(p: &Poly<Iv>, v: usize) -> Poly<Iv> {
    let mon: Vec<(Vec<usize>, Iv)> = monomials(p)
        .into_iter()
        .filter(|(e, _)| e[v] > 0)
        .map(|(mut e, c)| {
            let k = e[v];
            e[v] -= 1;
            (e, c.mul(&pt(k as f64)))
        })
        .collect();
    from_(p.deg.len(), &mon)
}
/// term-by-term evaluation (sum of monomials): same enclosure as the former `PolyIv::eval`
pub(crate) fn eval(p: &Poly<Iv>, u: &[Iv]) -> Iv {
    let mut s = Iv::zero();
    for (e, c) in monomials(p) {
        let mut t = c;
        for (i, &k) in e.iter().enumerate() {
            for _ in 0..k {
                t = t.mul(&u[i]);
            }
        }
        s = s.add(&t);
    }
    s
}
#[cfg(test)]
pub(crate) fn mul_series(a: &[Iv], b: &[Iv], k: usize) -> Vec<Iv> {
    (0..=k)
        .map(|j| {
            let mut s = Iv::zero();
            for i in 0..=j {
                if i < a.len() && j - i < b.len() {
                    s = s.add(&a[i].mul(&b[j - i]));
                }
            }
            s
        })
        .collect()
}
#[cfg(test)]
pub(crate) fn series_div(n: &[Iv], d: &[Iv], k: usize) -> Option<Vec<Iv>> {
    let mut q: Vec<Iv> = Vec::with_capacity(k + 1);
    for j in 0..=k {
        let mut a = n[j];
        for i in 1..=j {
            a = a.sub(&d[i].mul(&q[j - i]));
        }
        q.push(div(&a, &d[0])?);
    }
    Some(q)
}
/// Taylor series (order ≤ k) of the polynomial composed with the series u; `cache[i][p]` = u_i^p
#[cfg(test)]
fn series_eval(p: &Poly<Iv>, u: &[Vec<Iv>], k: usize, cache: &mut [Vec<Vec<Iv>>]) -> Vec<Iv> {
    let mut s = vec![Iv::zero(); k + 1];
    for (e, c) in monomials(p) {
        let mut t = vec![Iv::zero(); k + 1];
        t[0] = c;
        for (i, &q) in e.iter().enumerate() {
            if q > 0 {
                while cache[i].len() <= q {
                    let prec = cache[i].last().unwrap().clone();
                    cache[i].push(mul_series(&prec, &u[i], k));
                }
                t = mul_series(&t, &cache[i][q], k);
            }
        }
        for j in 0..=k {
            s[j] = s[j].add(&t[j]);
        }
    }
    s
}
#[cfg(test)]
thread_local! {
    /// mutation test: bias added to the order-3 Taylor coefficient (0 outside the test)
    pub(crate) static MUTATION: std::cell::Cell<f64> = const { std::cell::Cell::new(0.0) };
}

/// Taylor coefficients u_0..u_p of the solution starting at u0 (validated: enclosures)
pub(crate) fn taylor(c: &super::Field, u0: &[Iv], p: usize) -> Option<Vec<Vec<Iv>>> {
    taylor_sparse(&SparseField::from_field(c), u0, p)
}

/// Former dense jet, O(p³): reference for the comparison test only.
#[cfg(test)]
pub(crate) fn taylor_dense(c: &super::Field, u0: &[Iv], p: usize) -> Option<Vec<Vec<Iv>>> {
    let mut u: Vec<Vec<Iv>> = u0.iter().map(|x| vec![*x]).collect();
    for k in 0..p {
        let mut un = vec![Iv::zero(); k + 1];
        un[0] = pt(1.0);
        let mut cache: Vec<Vec<Vec<Iv>>> = (0..c.n).map(|_| vec![un.clone()]).collect();
        let mut new_ones = vec![];
        for i in 0..c.n {
            let ns = series_eval(&c.num[i], &u, k, &mut cache);
            let fs = match &c.den[i] {
                None => ns,
                Some(d) => series_div(&ns, &series_eval(d, &u, k, &mut cache), k)?,
            };
            new_ones.push(div(&fs[k], &pt((k + 1) as f64))?);
        }
        for i in 0..c.n {
            u[i].push(new_ones[i]);
        }
    }
    Some(u)
}

/// Number type of a jet: `Iv` (enclosure, directed rounding) or `f64` (search layer). Its own four operations,
/// not `Num`: `f64` must not implement `Num`, whose sign tests promise certainty (`pos` = "certainly > 0").
pub trait JetNum: Copy + Send + Sync + std::fmt::Debug {
    fn zero_() -> Self;
    fn plus(&self, o: &Self) -> Self;
    fn minus(&self, o: &Self) -> Self;
    fn times(&self, o: &Self) -> Self;
    /// the exact point a (an integer or a float already exact)
    fn of_f64(a: f64) -> Self;
    /// a / b; None when b may vanish
    fn quotient(&self, b: &Self) -> Option<Self>;
    /// φ(x) for an analytic primitive (enclosure for Iv, value for f64); None when it cannot be enclosed
    fn prim(f: super::prim::Prim, x: &Self) -> Option<Self>;
}
impl JetNum for Iv {
    fn zero_() -> Self {
        Iv::zero()
    }
    fn plus(&self, o: &Self) -> Self {
        self.add(o)
    }
    fn minus(&self, o: &Self) -> Self {
        self.sub(o)
    }
    fn times(&self, o: &Self) -> Self {
        self.mul(o)
    }
    fn of_f64(a: f64) -> Self {
        pt(a)
    }
    fn quotient(&self, b: &Self) -> Option<Self> {
        div(self, b)
    }
    fn prim(f: super::prim::Prim, x: &Self) -> Option<Self> {
        super::prim::eval_iv(f, x)
    }
}
impl JetNum for f64 {
    fn zero_() -> Self {
        0.0
    }
    fn plus(&self, o: &Self) -> Self {
        self + o
    }
    fn minus(&self, o: &Self) -> Self {
        self - o
    }
    fn times(&self, o: &Self) -> Self {
        self * o
    }
    fn of_f64(a: f64) -> Self {
        a
    }
    fn quotient(&self, b: &Self) -> Option<Self> {
        if *b == 0.0 {
            None
        } else {
            Some(self / b)
        }
    }
    fn prim(f: super::prim::Prim, x: &Self) -> Option<Self> {
        super::prim::eval_f64(f, *x)
    }
}

/// Sparse polynomial: list of (exponents, coefficient).
pub type Sparse<T> = Vec<(Vec<usize>, T)>;

/// Auxiliary quantity w = φ(c + Σ a_l u_l) of a sparse field (see `flow::Aux`).
#[derive(Clone, Debug)]
pub struct SparseAux<T> {
    pub f: super::prim::Prim,
    pub a: Vec<T>,
    pub c: T,
}

/// Field u' = num / den, sparse, coefficients of type T. Exponent vectors have n + aux.len() entries: the state,
/// then the auxiliary quantities (empty `aux`: a rational field).
#[derive(Clone, Debug)]
pub struct SparseField<T> {
    pub n: usize,
    pub num: Vec<Sparse<T>>,
    pub den: Vec<Option<Sparse<T>>>,
    pub aux: Vec<SparseAux<T>>,
}
impl SparseField<Iv> {
    pub(crate) fn from_field(c: &super::Field) -> Self {
        SparseField {
            n: c.n,
            num: c.num.iter().map(monomials).collect(),
            den: c.den.iter().map(|d| d.as_ref().map(monomials)).collect(),
            aux: c.aux.iter().map(|a| SparseAux { f: a.f, a: a.a.clone(), c: a.c }).collect(),
        }
    }
    /// the same field with f64 coefficients (midpoints): search layer
    pub fn to_f64(&self) -> SparseField<f64> {
        let m = |x: &Iv| 0.5 * (x.lo + x.hi);
        let conv = |s: &Sparse<Iv>| s.iter().map(|(e, c)| (e.clone(), m(c))).collect();
        SparseField {
            n: self.n,
            num: self.num.iter().map(conv).collect(),
            den: self.den.iter().map(|d| d.as_ref().map(conv)).collect(),
            aux: self.aux.iter().map(|a| SparseAux { f: a.f, a: a.a.iter().map(m).collect(), c: m(&a.c) }).collect(),
        }
    }
}
impl SparseField<f64> {
    /// Polynomial field from exact terms (`input::field`), coefficients rounded to the nearest f64.
    pub fn from_exact(c: &crate::input::Field) -> Self {
        let conv = |m: &Vec<(Vec<usize>, rug::Rational)>| m.iter().map(|(e, q)| (e.clone(), q.to_f64())).collect();
        SparseField { n: c.len(), num: c.iter().map(conv).collect(), den: vec![None; c.len()], aux: vec![] }
    }
}

/// Coefficient k of the product of two series (both known up to order k).
#[inline]
fn conv<T: JetNum>(a: &[T], b: &[T], k: usize) -> T {
    let mut s = a[0].times(&b[k]);
    for i in 1..=k {
        s = s.plus(&a[i].times(&b[k - i]));
    }
    s
}

/// Taylor coefficients u_0..u_p of the solution of u' = f(u) starting at u0, in O(p²) per monomial factor.
/// Powers u_v^q and partial products of each monomial are series extended by one coefficient per order.
/// Auxiliary quantities w = φ(ℓ(u)) enter as extra variables whose series are computed, not integrated:
/// with δ(t) = ℓ(u(t)) − ℓ(u_0), w_k = Σ_{q=1..k} φ^{(q)}(ℓ_0)/q! · [δ^q]_k (Taylor expansion of φ at ℓ_0; for an
/// interval ℓ_0, the interval φ^{(q)}(ℓ_0) encloses every value, so the coefficients are enclosed).
pub fn taylor_sparse<T: JetNum>(f: &SparseField<T>, u0: &[T], p: usize) -> Option<Vec<Vec<T>>> {
    let n = f.n;
    let na = f.aux.len();
    let nv = n + na;
    let polys: Vec<&Sparse<T>> = f.num.iter().chain(f.den.iter().flatten()).collect();
    let mut maxp = vec![1usize; nv];
    for poly in &polys {
        for (e, _) in poly.iter() {
            for v in 0..nv {
                maxp[v] = maxp[v].max(e[v]);
            }
        }
    }
    let mut u: Vec<Vec<T>> = u0
        .iter()
        .map(|x| {
            let mut s = Vec::with_capacity(p + 1);
            s.push(*x);
            s
        })
        .collect();
    for _ in 0..na {
        u.push(Vec::with_capacity(p + 1));
    }
    // auxiliary series: coefficients D_q = φ^{(q)}(ℓ_0)/q!, δ series and its powers dp[q] (index q − 1)
    let mut dcoef: Vec<Vec<T>> = vec![vec![]; na];
    let mut delta: Vec<Vec<T>> = (0..na).map(|_| vec![T::zero_(); p + 1]).collect();
    let mut dp: Vec<Vec<Vec<T>>> = (0..na).map(|_| (0..p).map(|_| vec![T::zero_(); p + 1]).collect()).collect();
    // pw[v][q] = series of u_v^q for q ≥ 2 (index 0 and 1 unused)
    let mut pw: Vec<Vec<Vec<T>>> =
        (0..nv).map(|v| (0..=maxp[v]).map(|_| Vec::with_capacity(p + 1)).collect()).collect();
    // factors of each monomial (variable, power), and its partial products after the first factor
    let factors: Vec<Vec<Vec<(usize, usize)>>> = polys
        .iter()
        .map(|poly| poly.iter().map(|(e, _)| (0..nv).filter(|&v| e[v] > 0).map(|v| (v, e[v])).collect()).collect())
        .collect();
    let mut chains: Vec<Vec<Vec<Vec<T>>>> = factors
        .iter()
        .map(|fm| fm.iter().map(|fs| (1..fs.len()).map(|_| Vec::with_capacity(p + 1)).collect()).collect())
        .collect();
    let mut series: Vec<Vec<T>> = (0..polys.len()).map(|_| Vec::with_capacity(p + 1)).collect();
    let mut quot: Vec<Vec<T>> = (0..n).map(|_| Vec::with_capacity(p + 1)).collect();
    let mut den_index = vec![None; n];
    let mut next = n;
    for i in 0..n {
        if f.den[i].is_some() {
            den_index[i] = Some(next);
            next += 1;
        }
    }
    for k in 0..p {
        for (j, ax) in f.aux.iter().enumerate() {
            let lk =
                ax.a.iter()
                    .enumerate()
                    .fold(if k == 0 { ax.c } else { T::zero_() }, |s, (l, a)| s.plus(&a.times(&u[l][k])));
            let wk = if k == 0 {
                let mut fact = 1.0f64;
                for q in 0..=p {
                    if q > 0 {
                        fact *= q as f64;
                    }
                    dcoef[j].push(T::prim(ax.f.nth(q), &lk)?.quotient(&T::of_f64(fact))?);
                }
                dcoef[j][0]
            } else {
                delta[j][k] = lk;
                let mut s = T::zero_();
                for q in 1..=k {
                    let c = if q == 1 { delta[j][k] } else { conv(&dp[j][q - 2], &delta[j], k) };
                    dp[j][q - 1][k] = c;
                    s = s.plus(&dcoef[j][q].times(&c));
                }
                s
            };
            u[n + j].push(wk);
        }
        for v in 0..nv {
            for q in 2..=maxp[v] {
                let c = conv(if q == 2 { &u[v] } else { &pw[v][q - 1] }, &u[v], k);
                pw[v][q].push(c);
            }
        }
        for (j, poly) in polys.iter().enumerate() {
            let mut s = T::zero_();
            for (m, (_, c)) in poly.iter().enumerate() {
                let fs = &factors[j][m];
                if fs.is_empty() {
                    if k == 0 {
                        s = s.plus(c);
                    }
                    continue;
                }
                let ser = |(v, q): (usize, usize)| -> &Vec<T> {
                    if q == 1 {
                        &u[v]
                    } else {
                        &pw[v][q]
                    }
                };
                let ch = &mut chains[j][m];
                for idx in 1..fs.len() {
                    let x = conv(if idx == 1 { ser(fs[0]) } else { &ch[idx - 2] }, ser(fs[idx]), k);
                    ch[idx - 1].push(x);
                }
                let last = if fs.len() == 1 { ser(fs[0])[k] } else { ch[fs.len() - 2][k] };
                s = s.plus(&c.times(&last));
            }
            series[j].push(s);
        }
        let mut new_ones = Vec::with_capacity(n);
        for i in 0..n {
            let qk = match den_index[i] {
                None => series[i][k],
                Some(jd) => {
                    let d = &series[jd];
                    let mut a = series[i][k];
                    for a_ in 1..=k {
                        a = a.minus(&d[a_].times(&quot[i][k - a_]));
                    }
                    a.quotient(&d[0])?
                }
            };
            quot[i].push(qk);
            #[allow(unused_mut)]
            let mut ck = qk.quotient(&T::of_f64((k + 1) as f64))?;
            #[cfg(test)]
            if k + 1 == 3 {
                ck = ck.plus(&T::of_f64(MUTATION.with(|m| m.get())));
            }
            new_ones.push(ck);
        }
        for (i, c) in new_ones.into_iter().enumerate() {
            u[i].push(c);
        }
    }
    u.truncate(n);
    Some(u)
}

/// Value of a series at t (Horner).
pub fn eval_serie<T: JetNum>(c: &[T], t: T) -> T {
    let mut s = T::zero_();
    for a in c.iter().rev() {
        s = s.times(&t).plus(a);
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flow::Field;

    fn lorenz() -> Field {
        Field {
            n: 3,
            num: vec![
                from_(3, &[(vec![0, 1, 0], pt(10.0)), (vec![1, 0, 0], pt(-10.0))]),
                from_(3, &[(vec![1, 0, 0], pt(28.0)), (vec![1, 0, 1], pt(-1.0)), (vec![0, 1, 0], pt(-1.0))]),
                from_(3, &[(vec![1, 1, 0], pt(1.0)), (vec![0, 0, 1], Iv::from_q(&rug::Rational::from((-8, 3))))]),
            ],
            den: vec![None, None, None],
            aux: vec![],
        }
    }

    /// compare before replacing: the sparse O(p²) jet and the former dense O(p³) jet enclose the same
    /// coefficients (intervals intersect, widths within a factor 2), on Lorenz at order 20, and on a rational field
    #[test]
    fn sparse_jet_matches_the_dense_one() {
        let one = pt(1.0);
        let fields = [
            lorenz(),
            Field {
                n: 2,
                num: vec![
                    from_(2, &[(vec![0, 1], one), (vec![2, 0], pt(0.5))]),
                    from_(2, &[(vec![1, 0], pt(-1.0)), (vec![1, 2], pt(0.25))]),
                ],
                den: vec![Some(from_(2, &[(vec![0, 0], pt(2.0)), (vec![1, 0], pt(0.1))])), None],
                aux: vec![],
            },
        ];
        for c in &fields {
            let u0: Vec<Iv> =
                (0..c.n).map(|i| Iv { lo: 0.3 + 0.1 * i as f64, hi: 0.3 + 0.1 * i as f64 + 1e-9 }).collect();
            let a = taylor(c, &u0, 20).unwrap();
            let b = taylor_dense(c, &u0, 20).unwrap();
            for i in 0..c.n {
                for k in 0..=20 {
                    let (x, y) = (a[i][k], b[i][k]);
                    assert!(x.lo <= y.hi && y.lo <= x.hi, "{i} {k}: {x:?} {y:?}");
                    let (wx, wy) = (x.hi - x.lo, y.hi - y.lo);
                    assert!(wx <= 2.0 * wy + 1e-300 && wy <= 2.0 * wx + 1e-300, "{i} {k}: widths {wx} {wy}");
                }
            }
        }
    }

    /// the f64 jet is the midpoint of the Iv jet up to rounding
    #[test]
    fn float_jet_inside_the_enclosure() {
        let c = lorenz();
        let u0 = [1.0, 1.0, 1.0];
        let a = taylor(&c, &u0.map(pt), 20).unwrap();
        let mut sf = SparseField::from_field(&c);
        let _ = &mut sf;
        let ff = SparseField::<f64> {
            n: 3,
            num: sf.num.iter().map(|m| m.iter().map(|(e, x)| (e.clone(), (x.lo + x.hi) / 2.0)).collect()).collect(),
            den: vec![None; 3],
            aux: vec![],
        };
        let b = taylor_sparse(&ff, &u0, 20).unwrap();
        for i in 0..3 {
            for k in 0..=20 {
                let w = (a[i][k].hi - a[i][k].lo).max(1e-300);
                assert!(a[i][k].lo - w <= b[i][k] && b[i][k] <= a[i][k].hi + w, "{i} {k}");
            }
        }
    }
}
