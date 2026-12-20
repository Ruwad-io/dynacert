//! Exact algebra of tensor polynomials (GMP rationals): sum, product, derivative, specialisation of a variable,
//! composition V∘Φ and determinant of a polynomial matrix. Used to build, once and exactly, the polynomials of the
//! slice tests (det DΦ, Δ_0, …, Δ_m); their sign is then tested with Bernstein (`verdict`).
use crate::poly::Poly;
use rug::Rational;
use std::collections::HashMap;

pub type P = Poly<Rational>;

fn multi(idx: usize, deg: &[usize]) -> Vec<usize> {
    let mut r = idx;
    let mut e = vec![0; deg.len()];
    for i in (0..deg.len()).rev() {
        e[i] = r % (deg[i] + 1);
        r /= deg[i] + 1;
    }
    e
}

fn lin(e: &[usize], deg: &[usize]) -> usize {
    e.iter().zip(deg).fold(0, |a, (&k, &d)| a * (d + 1) + k)
}

pub fn constant(nv: usize, q: Rational) -> P {
    Poly { deg: vec![0; nv], c: vec![q] }
}

/// x_i (variable i among nv)
pub fn variable(nv: usize, i: usize) -> P {
    let mut deg = vec![0; nv];
    deg[i] = 1;
    let mut p = P::zeros(deg);
    p.c[1] = Rational::from(1);
    p
}

/// Embed p into a storage with larger degrees.
pub fn embed(p: &P, deg: &[usize]) -> P {
    let mut r = P::zeros(deg.to_vec());
    for (i, c) in p.c.iter().enumerate() {
        if c.cmp0() != std::cmp::Ordering::Equal {
            r.c[lin(&multi(i, &p.deg), deg)] = c.clone();
        }
    }
    r
}

/// Reduce declared degrees to actual degrees (zero leading coefficients removed).
pub fn compact(p: &P) -> P {
    let mut deg = vec![0; p.deg.len()];
    for (i, c) in p.c.iter().enumerate() {
        if c.cmp0() != std::cmp::Ordering::Equal {
            for (d, k) in deg.iter_mut().zip(multi(i, &p.deg)) {
                *d = (*d).max(k);
            }
        }
    }
    embed_reduced(p, &deg)
}

fn embed_reduced(p: &P, deg: &[usize]) -> P {
    let mut r = P::zeros(deg.to_vec());
    for (i, c) in p.c.iter().enumerate() {
        if c.cmp0() != std::cmp::Ordering::Equal {
            r.c[lin(&multi(i, &p.deg), deg)] = c.clone();
        }
    }
    r
}

pub fn sum_(a: &P, b: &P) -> P {
    let deg: Vec<usize> = a.deg.iter().zip(&b.deg).map(|(x, y)| *x.max(y)).collect();
    let mut r = embed(a, &deg);
    for (i, c) in b.c.iter().enumerate() {
        if c.cmp0() != std::cmp::Ordering::Equal {
            let j = lin(&multi(i, &b.deg), &deg);
            r.c[j] += c;
        }
    }
    r
}

pub fn scale(a: &P, q: &Rational) -> P {
    Poly { deg: a.deg.clone(), c: a.c.iter().map(|c| Rational::from(c * q)).collect() }
}

pub fn difference(a: &P, b: &P) -> P {
    sum_(a, &scale(b, &Rational::from(-1)))
}

pub fn product_(a: &P, b: &P) -> P {
    let deg: Vec<usize> = a.deg.iter().zip(&b.deg).map(|(x, y)| x + y).collect();
    let mut r = P::zeros(deg.clone());
    let nb: Vec<(Vec<usize>, &Rational)> =
        b.c.iter()
            .enumerate()
            .filter(|(_, c)| c.cmp0() != std::cmp::Ordering::Equal)
            .map(|(i, c)| (multi(i, &b.deg), c))
            .collect();
    for (i, ca) in a.c.iter().enumerate() {
        if ca.cmp0() == std::cmp::Ordering::Equal {
            continue;
        }
        let ea = multi(i, &a.deg);
        for (eb, cb) in &nb {
            let e: Vec<usize> = ea.iter().zip(eb).map(|(x, y)| x + y).collect();
            r.c[lin(&e, &deg)] += Rational::from(ca * *cb);
        }
    }
    compact(&r)
}

/// ∂p/∂x_i
pub fn derivative(p: &P, i: usize) -> P {
    if p.deg[i] == 0 {
        return constant(p.deg.len(), Rational::new());
    }
    let mut deg = p.deg.clone();
    deg[i] -= 1;
    let mut r = P::zeros(deg.clone());
    for (k, c) in p.c.iter().enumerate() {
        let mut e = multi(k, &p.deg);
        if e[i] == 0 || c.cmp0() == std::cmp::Ordering::Equal {
            continue;
        }
        let f = e[i] as u32;
        e[i] -= 1;
        r.c[lin(&e, &deg)] += Rational::from(c * f);
    }
    r
}

/// Set x_i = q: polynomial in the nv − 1 other variables (order kept).
pub fn fixed(p: &P, i: usize, q: &Rational) -> P {
    let mut deg = p.deg.clone();
    deg.remove(i);
    let mut r = P::zeros(deg.clone());
    for (k, c) in p.c.iter().enumerate() {
        if c.cmp0() == std::cmp::Ordering::Equal {
            continue;
        }
        let mut e = multi(k, &p.deg);
        let ei = e.remove(i);
        let mut t = c.clone();
        for _ in 0..ei {
            t *= q;
        }
        r.c[lin(&e, &deg)] += t;
    }
    r
}

/// Composition V_comp∘Φ for a field component given by its monomials (exponents on x_1..x_n, coefficient).
pub fn compound(monomials: &[(Vec<usize>, Rational)], phi: &[P], powers: &mut HashMap<(usize, usize), P>) -> P {
    let nv = phi[0].deg.len();
    let mut r = constant(nv, Rational::new());
    for (e, c) in monomials {
        let mut t = constant(nv, c.clone());
        for (k, &ek) in e.iter().enumerate() {
            if ek > 0 {
                let pk = powers
                    .entry((k, ek))
                    .or_insert_with(|| {
                        let mut q = phi[k].clone();
                        for _ in 1..ek {
                            q = product_(&q, &phi[k]);
                        }
                        q
                    })
                    .clone();
                t = product_(&t, &pk);
            }
        }
        r = sum_(&r, &t);
    }
    compact(&r)
}

/// Determinant of a square polynomial matrix, by row expansion with memoised minors
/// (column subsets): O(2^n · n) products, exact, division-free.
pub fn determinant(m: &[Vec<P>]) -> P {
    let n = m.len();
    assert!((1..=20).contains(&n) && m.iter().all(|r| r.len() == n));
    let nv = m[0][0].deg.len();
    // minor(start row r, free columns = mask); row r is determined by the number of columns already taken
    let mut memo: HashMap<u32, P> = HashMap::new();
    fn rec(m: &[Vec<P>], mask: u32, n: usize, nv: usize, memo: &mut HashMap<u32, P>) -> P {
        let taken_ = mask.count_ones() as usize;
        if taken_ == n {
            return constant(nv, Rational::from(1));
        }
        if let Some(p) = memo.get(&mask) {
            return p.clone();
        }
        let r = taken_;
        let mut s = constant(nv, Rational::new());
        let mut sign = 1i32;
        for c in 0..n {
            if mask >> c & 1 == 1 {
                continue; // column taken: the sign does not change (rank among the free columns)
            }
            if m[r][c].c.iter().any(|x| x.cmp0() != std::cmp::Ordering::Equal) {
                let t = product_(&m[r][c], &rec(m, mask | 1 << c, n, nv, memo));
                s = if sign > 0 { sum_(&s, &t) } else { difference(&s, &t) };
            }
            sign = -sign;
        }
        let s = compact(&s);
        memo.insert(mask, s.clone());
        s
    }
    rec(m, 0, n, nv, &mut memo)
}
