//! Taylor jets by automatic differentiation, on `Poly<Iv>` polynomials (dense, tensor).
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

/// Taylor coefficients u_0..u_p of the solution starting at u0
pub(crate) fn taylor(c: &super::Field, u0: &[Iv], p: usize) -> Option<Vec<Vec<Iv>>> {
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
            #[allow(unused_mut)]
            let mut ck = div(&fs[k], &pt((k + 1) as f64))?;
            #[cfg(test)]
            if k + 1 == 3 {
                ck = ck.add(&pt(MUTATION.with(|m| m.get())));
            }
            new_ones.push(ck);
        }
        for i in 0..c.n {
            u[i].push(new_ones[i]);
        }
    }
    Some(u)
}
