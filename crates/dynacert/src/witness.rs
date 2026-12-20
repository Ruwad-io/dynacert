//! Generic step "floating-point witness → exact or interval judge" (THEORIE-RZ,
//! part III, statements TJ-1 to TJ-3).
//!
//! The proposer (Newton, LP, floating-point search) is outside the trust boundary. The judge redoes no
//! search: it reads a witness and checks it in exact rationals or in `Iv` intervals (directed rounding).
//! Three judges:
//! - `affine`    : witness of linear equalities and strict inequalities (LP dual, exact division); the
//!                 floating-point point is projected **exactly** onto {A w = b} (orthogonal projection in rationals), then
//!                 G w > h is tested exactly (TJ-2 (b));
//! - `krawczyk`  : isolated zero of a square system of sparse polynomials (TJ-2 (c)); the point m, the radius r and the
//!                 preconditioner Y are untrusted data; the judge only does +, −, × in `Iv`;
//! - `rational`  : rounding to a bounded denominator (continued fractions, like `Fraction.limit_denominator` in
//!                 the stage-0 Python code); it is a proposer tool, not a judge.
//! The sparse format (list of monomials) serves systems with many variables, where the dense tensor of `Poly`
//! would have (d + 1)^n coefficients. The arithmetic is the one of `arith` (`Iv`, `Rational`): nothing new.
//! Written on 2026-12-20. Statements: AI-written proof, not yet reviewed.
use crate::arith::{Iv, Num};
use rug::{Integer, Rational};
use serde_json::{json, Value};

/// Internal settings on a fixed scale (zero-settings rule).
#[derive(Clone, Debug)]
pub struct Rules {
    /// successive factors applied to the Newton step |Y F(m)|_∞ to form the radius r (Krawczyk without a given r);
    /// r must exceed the error of m (factor ≥ 2) without widening J(B) too much: geometric ladder with ratio 4.
    pub factors_r: Vec<u32>,
    /// relative floor of the radius: 2^-50 (a few double ulps above the precision of the floating-point proposer)
    pub plancher_r_log2: u32,
    /// maximum denominators tried for rounding (2^10, 2^20, 2^40), then the exact dyadic value of the double
    pub denominators_log2: Vec<u32>,
}

impl Rules {
    pub fn standard() -> Self {
        Rules { factors_r: vec![2, 8, 32, 128, 512], plancher_r_log2: 50, denominators_log2: vec![10, 20, 40] }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Rational rounding (proposer)
// ---------------------------------------------------------------------------------------------------------------

/// Best rational approximation of `x` (exact value of the double) with denominator ≤ `qmax` (continued
/// fractions with semiconvergents, the algorithm of `fractions.Fraction.limit_denominator`).
pub fn nearest_rational(x: f64, qmax: &Integer) -> Rational {
    let xq = Rational::from_f64(x).expect("finite value expected");
    if xq.denom() <= qmax {
        return xq;
    }
    let (mut p0, mut q0, mut p1, mut q1) = (Integer::from(0), Integer::from(1), Integer::from(1), Integer::from(0));
    let (mut n, mut d) = (xq.numer().clone(), xq.denom().clone());
    loop {
        let (a, _) = n.clone().div_rem_floor(d.clone());
        let q2 = Integer::from(&q0 + &a * &q1);
        if &q2 > qmax {
            break;
        }
        let p2 = Integer::from(&p0 + &a * &p1);
        p0 = std::mem::replace(&mut p1, p2);
        q0 = std::mem::replace(&mut q1, q2);
        let r = Integer::from(&n - &a * &d);
        n = std::mem::replace(&mut d, r);
        if d == 0 {
            break;
        }
    }
    let k = Integer::from(qmax - &q0) / &q1;
    let b1 = Rational::from((Integer::from(&p0 + &k * &p1), Integer::from(&q0 + &k * &q1)));
    let b2 = Rational::from((p1, q1));
    let e1 = Rational::from(&b1 - &xq).abs();
    let e2 = Rational::from(&b2 - &xq).abs();
    if e2 <= e1 {
        b2
    } else {
        b1
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Affine judge: exact projection then exact strict inequalities
// ---------------------------------------------------------------------------------------------------------------

/// Row-reduce [A | b] in rationals; returns the independent rows, or None if the system is inconsistent.
pub(crate) fn independent_rows(a: &[Vec<Rational>], b: &[Rational]) -> Option<(Vec<Vec<Rational>>, Vec<Rational>)> {
    let n = a.first().map_or(0, |r| r.len());
    let mut m: Vec<Vec<Rational>> = a
        .iter()
        .zip(b)
        .map(|(r, bi)| {
            let mut r = r.clone();
            r.push(bi.clone());
            r
        })
        .collect();
    let mut rank = 0;
    for col in 0..n {
        let Some(piv) = (rank..m.len()).find(|&i| m[i][col].cmp0() != std::cmp::Ordering::Equal) else { continue };
        m.swap(rank, piv);
        for i in 0..m.len() {
            if i != rank && m[i][col].cmp0() != std::cmp::Ordering::Equal {
                let f = Rational::from(&m[i][col] / &m[rank][col]);
                for j in col..=n {
                    let t = Rational::from(&f * &m[rank][j]);
                    m[i][j] -= t;
                }
            }
        }
        rank += 1;
    }
    // zero rows in A: b must be 0, otherwise inconsistent
    if m[rank..].iter().any(|r| r[n].cmp0() != std::cmp::Ordering::Equal) {
        return None;
    }
    m.truncate(rank);
    let bb = m.iter().map(|r| r[n].clone()).collect();
    let aa = m
        .into_iter()
        .map(|mut r| {
            r.pop();
            r
        })
        .collect();
    Some((aa, bb))
}

/// Solve M z = e (M square invertible) in rationals, by Gaussian elimination.
fn solve_exact(mut m: Vec<Vec<Rational>>, mut e: Vec<Rational>) -> Option<Vec<Rational>> {
    let k = m.len();
    for col in 0..k {
        let piv = (col..k).find(|&i| m[i][col].cmp0() != std::cmp::Ordering::Equal)?;
        m.swap(col, piv);
        e.swap(col, piv);
        for i in col + 1..k {
            if m[i][col].cmp0() != std::cmp::Ordering::Equal {
                let f = Rational::from(&m[i][col] / &m[col][col]);
                for j in col..k {
                    let t = Rational::from(&f * &m[col][j]);
                    m[i][j] -= t;
                }
                let t = Rational::from(&f * &e[col]);
                e[i] -= t;
            }
        }
    }
    let mut z = vec![Rational::new(); k];
    for i in (0..k).rev() {
        let mut s = e[i].clone();
        for j in i + 1..k {
            s -= Rational::from(&m[i][j] * &z[j]);
        }
        z[i] = s / &m[i][i];
    }
    Some(z)
}

/// Exact orthogonal projection of w (rational) onto {x : A x = b}. None if {A x = b} is empty.
pub fn project_affine(a: &[Vec<Rational>], b: &[Rational], w: &[Rational]) -> Option<Vec<Rational>> {
    if a.is_empty() {
        return Some(w.to_vec());
    }
    let (a, b) = independent_rows(a, b)?;
    if a.is_empty() {
        return Some(w.to_vec());
    }
    let n = w.len();
    let e: Vec<Rational> = a
        .iter()
        .zip(&b)
        .map(|(r, bi)| {
            let mut s = Rational::from(-bi);
            for j in 0..n {
                s += Rational::from(&r[j] * &w[j]);
            }
            s
        })
        .collect();
    let aat: Vec<Vec<Rational>> = a
        .iter()
        .map(|ri| {
            a.iter()
                .map(|rj| {
                    let mut s = Rational::new();
                    for k in 0..n {
                        s += Rational::from(&ri[k] * &rj[k]);
                    }
                    s
                })
                .collect()
        })
        .collect();
    let z = solve_exact(aat, e)?;
    Some(
        (0..n)
            .map(|j| {
                let mut x = w[j].clone();
                for (i, zi) in z.iter().enumerate() {
                    x -= Rational::from(&a[i][j] * zi);
                }
                x
            })
            .collect(),
    )
}

#[derive(Debug)]
pub struct AffineReport {
    pub w: Vec<Rational>,
    /// indices of the inequalities G w > h that fail (empty: witness proved)
    pub failures: Vec<usize>,
    /// min_i (G w − h)_i, exact (the margin of the witness)
    pub margin: Option<Rational>,
}

/// Judge TJ-2 (b): project the floating-point witness exactly onto {A w = b}, then test G w > h exactly.
pub fn affine_judge(
    a: &[Vec<Rational>],
    b: &[Rational],
    g: &[Vec<Rational>],
    h: &[Rational],
    w: &[f64],
) -> Option<AffineReport> {
    let w0: Vec<Rational> = w.iter().map(|x| Rational::from_f64(*x).expect("finite witness")).collect();
    let w = project_affine(a, b, &w0)?;
    let mut failures = vec![];
    let mut margin: Option<Rational> = None;
    for (i, (gi, hi)) in g.iter().zip(h).enumerate() {
        let mut s = Rational::from(-hi);
        for (gij, wj) in gi.iter().zip(&w) {
            s += Rational::from(gij * wj);
        }
        if s.cmp0() != std::cmp::Ordering::Greater {
            failures.push(i);
        }
        margin = Some(match margin {
            Some(m) if m <= s => m,
            _ => s,
        });
    }
    Some(AffineReport { w, failures, margin })
}

// ---------------------------------------------------------------------------------------------------------------
// Intervals with derivatives (forward automatic differentiation) and sparse polynomials
// ---------------------------------------------------------------------------------------------------------------

/// Interval and its gradient (intervals): enclosure of f and ∇f on a box, by the product rule.
#[derive(Clone, Debug)]
pub struct IvGrad {
    pub v: Iv,
    pub d: Vec<Iv>,
}

impl IvGrad {
    pub fn constant(c: Iv, n: usize) -> Self {
        IvGrad { v: c, d: vec![Iv::zero(); n] }
    }
    pub fn variable(x: Iv, i: usize, n: usize) -> Self {
        let mut d = vec![Iv::zero(); n];
        d[i] = Iv { lo: 1.0, hi: 1.0 };
        IvGrad { v: x, d }
    }
    pub fn add(&self, o: &Self) -> Self {
        IvGrad { v: self.v.add(&o.v), d: self.d.iter().zip(&o.d).map(|(a, b)| a.add(b)).collect() }
    }
    pub fn sub(&self, o: &Self) -> Self {
        IvGrad { v: self.v.sub(&o.v), d: self.d.iter().zip(&o.d).map(|(a, b)| a.sub(b)).collect() }
    }
    pub fn mul(&self, o: &Self) -> Self {
        IvGrad {
            v: self.v.mul(&o.v),
            d: self.d.iter().zip(&o.d).map(|(a, b)| a.mul(&o.v).add(&self.v.mul(b))).collect(),
        }
    }
    pub fn times(&self, c: &Iv) -> Self {
        IvGrad { v: self.v.mul(c), d: self.d.iter().map(|a| a.mul(c)).collect() }
    }
}

/// Square system F : ℝⁿ → ℝⁿ, evaluated in intervals with derivatives. A module that computes F by a recurrence
/// (Lyapunov constants, focal values) implements this trait without going through written polynomials.
pub trait System: Sync {
    fn dim(&self) -> usize;
    /// components of F and their gradients, enclosed on the box x (intervals)
    fn evaluate(&self, x: &[Iv]) -> Vec<IvGrad>;
    /// Exact F(m) at a rational point, when the system allows it. Used for the Y F(m) term of Krawczyk: evaluated
    /// in doubles, it carries an absolute error (sum of |terms| × ulp) that puts a floor on the radius (THEORIE-RZ,
    /// REL-3); evaluated exactly, this floor disappears.
    fn evaluate_exact(&self, _m: &[Rational]) -> Option<Vec<Rational>> {
        None
    }
}

/// Sparse polynomial in n variables: list of (exponents, rational coefficient).
#[derive(Clone, Debug)]
pub struct Sparse {
    pub n: usize,
    pub mon: Vec<(Vec<u32>, Rational)>,
}

fn power(x: &IvGrad, k: u32, n: usize) -> IvGrad {
    let mut r = IvGrad::constant(Iv { lo: 1.0, hi: 1.0 }, n);
    for _ in 0..k {
        r = r.mul(x);
    }
    r
}

impl Sparse {
    /// Exact value at a rational point (powers precomputed per variable).
    pub fn evaluate_exact(&self, x: &[Rational]) -> Rational {
        let dmax: Vec<u32> = (0..self.n).map(|i| self.mon.iter().map(|(e, _)| e[i]).max().unwrap_or(0)).collect();
        let pw: Vec<Vec<Rational>> = (0..self.n)
            .map(|i| {
                let mut v = vec![Rational::from(1)];
                for k in 1..=dmax[i] as usize {
                    let t = Rational::from(&v[k - 1] * &x[i]);
                    v.push(t);
                }
                v
            })
            .collect();
        let mut s = Rational::new();
        for (e, c) in &self.mon {
            let mut t = c.clone();
            for i in 0..self.n {
                if e[i] > 0 {
                    t *= &pw[i][e[i] as usize];
                }
            }
            s += t;
        }
        s
    }
    pub fn evaluate(&self, x: &[Iv]) -> IvGrad {
        let n = self.n;
        let vars: Vec<IvGrad> = x.iter().enumerate().map(|(i, xi)| IvGrad::variable(*xi, i, n)).collect();
        let dmax: Vec<u32> = (0..n).map(|i| self.mon.iter().map(|(e, _)| e[i]).max().unwrap_or(0)).collect();
        let pw: Vec<Vec<IvGrad>> = (0..n).map(|i| (0..=dmax[i]).map(|k| power(&vars[i], k, n)).collect()).collect();
        let mut s = IvGrad::constant(Iv::zero(), n);
        for (e, c) in &self.mon {
            let mut t = IvGrad::constant(Iv::from_q(c), n);
            for i in 0..n {
                if e[i] > 0 {
                    t = t.mul(&pw[i][e[i] as usize]);
                }
            }
            s = s.add(&t);
        }
        s
    }
}

/// System given by n sparse polynomials.
pub struct SparseSystem(pub Vec<Sparse>);

impl System for SparseSystem {
    fn dim(&self) -> usize {
        self.0.len()
    }
    fn evaluate(&self, x: &[Iv]) -> Vec<IvGrad> {
        self.0.iter().map(|p| p.evaluate(x)).collect()
    }
    fn evaluate_exact(&self, m: &[Rational]) -> Option<Vec<Rational>> {
        Some(self.0.iter().map(|p| p.evaluate_exact(m)).collect())
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Krawczyk judge
// ---------------------------------------------------------------------------------------------------------------

fn iv_q(q: &Rational) -> Iv {
    Iv::from_q(q)
}
fn iv_hull(a: &Rational, b: &Rational) -> Iv {
    Iv { lo: Iv::from_q(a).lo, hi: Iv::from_q(b).hi }
}

#[derive(Debug)]
pub struct KrawczykReport {
    /// true: F has exactly one zero in B = m + [−r, r]ⁿ (K(B) ⊂ int B)
    pub proved: bool,
    pub k: Vec<Iv>,
    pub r: Vec<Rational>,
    /// for each polynomial of `signs`: +1 / −1 if its enclosure on B excludes 0, 0 otherwise
    pub signs: Vec<i8>,
}

/// Floating-point inverse of a matrix (Gauss–Jordan with partial pivoting). Proposer only.
pub fn float_inverse(m: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = m.len();
    let mut a: Vec<Vec<f64>> = m
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let mut r = r.clone();
            r.extend((0..n).map(|j| if i == j { 1.0 } else { 0.0 }));
            r
        })
        .collect();
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| a[i][c].abs().partial_cmp(&a[j][c].abs()).unwrap())?;
        if a[p][c] == 0.0 || !a[p][c].is_finite() {
            return None;
        }
        a.swap(c, p);
        let d = a[c][c];
        for x in a[c].iter_mut() {
            *x /= d;
        }
        for i in 0..n {
            if i != c {
                let f = a[i][c];
                if f != 0.0 {
                    for j in 0..2 * n {
                        a[i][j] -= f * a[c][j];
                    }
                }
            }
        }
    }
    Some(a.into_iter().map(|r| r[n..].to_vec()).collect())
}

fn midpoint(x: &Iv) -> f64 {
    0.5 * (x.lo + x.hi)
}

/// Krawczyk test on B = m + [−r, r]ⁿ with a given (untrusted) preconditioner Y:
/// K(B) = m − Y F(m) + (I − Y J(B)) (B − m). If K(B) ⊂ int B, F has a unique zero in B (TJ-2 (c)).
pub fn krawczyk_test(
    f: &dyn System,
    m: &[Rational],
    r: &[Rational],
    y: &[Vec<Rational>],
    signs: &[Sparse],
) -> KrawczykReport {
    let n = f.dim();
    assert!(m.len() == n && r.len() == n && y.len() == n, "dimensions");
    let pm: Vec<Iv> = m.iter().map(iv_q).collect();
    let fm: Vec<Iv> = match f.evaluate_exact(m) {
        Some(v) => v.iter().map(iv_q).collect(),
        None => f.evaluate(&pm).into_iter().map(|g| g.v).collect(),
    };
    let bq: Vec<(Rational, Rational)> =
        m.iter().zip(r).map(|(mi, ri)| (Rational::from(mi - ri), Rational::from(mi + ri))).collect();
    let b: Vec<Iv> = bq.iter().map(|(lo, hi)| iv_hull(lo, hi)).collect();
    let jb: Vec<Vec<Iv>> = f.evaluate(&b).into_iter().map(|g| g.d).collect();
    let yi: Vec<Vec<Iv>> = y.iter().map(|row| row.iter().map(iv_q).collect()).collect();
    let dm: Vec<Iv> = r
        .iter()
        .map(|ri| {
            let h = iv_q(ri).hi;
            Iv { lo: -h, hi: h }
        })
        .collect();
    let mut k = Vec::with_capacity(n);
    for i in 0..n {
        let mut acc = pm[i];
        for j in 0..n {
            acc = acc.sub(&yi[i][j].mul(&fm[j]));
        }
        for j in 0..n {
            // (I − Y J(B))_ij
            let mut c = if i == j { Iv { lo: 1.0, hi: 1.0 } } else { Iv::zero() };
            for l in 0..n {
                c = c.sub(&yi[i][l].mul(&jb[l][j]));
            }
            acc = acc.add(&c.mul(&dm[j]));
        }
        k.push(acc);
    }
    let inside_ = k
        .iter()
        .zip(&bq)
        .all(|(ki, (lo, hi))| Rational::from_f64(ki.lo).unwrap() > *lo && Rational::from_f64(ki.hi).unwrap() < *hi);
    let sg = signs
        .iter()
        .map(|p| {
            let v = p.evaluate(&b).v;
            if v.lo > 0.0 {
                1
            } else if v.hi < 0.0 {
                -1
            } else {
                0
            }
        })
        .collect();
    KrawczykReport { proved: inside_, k, r: r.to_vec(), signs: sg }
}

/// Full Krawczyk: if `y` is missing, the proposer obtains it by floating-point inversion of J(m); if `r` is missing, it
/// walks the fixed ladder r = factor · max(|Y F(m)|_∞, 2^-floor · (1 + |m|_∞)). The judge remains `krawczyk_test`.
pub fn krawczyk(
    f: &dyn System,
    m: &[Rational],
    r: Option<&[Rational]>,
    y: Option<&[Vec<Rational>]>,
    signs: &[Sparse],
    rules: &Rules,
) -> Result<KrawczykReport, String> {
    let n = f.dim();
    let pm: Vec<Iv> = m.iter().map(iv_q).collect();
    let ev = f.evaluate(&pm);
    let y: Vec<Vec<Rational>> = match y {
        Some(y) => y.to_vec(),
        None => {
            let jm: Vec<Vec<f64>> = ev.iter().map(|g| g.d.iter().map(midpoint).collect()).collect();
            let inv = float_inverse(&jm).ok_or("singular Jacobian at the proposed point: no preconditioner")?;
            inv.iter().map(|row| row.iter().map(|x| Rational::from_f64(*x).unwrap()).collect()).collect()
        }
    };
    if let Some(r) = r {
        return Ok(krawczyk_test(f, m, r, &y, signs));
    }
    let fm: Vec<f64> = match f.evaluate_exact(m) {
        Some(v) => v.iter().map(|x| x.to_f64()).collect(),
        None => ev.iter().map(|g| midpoint(&g.v)).collect(),
    };
    let step = (0..n).map(|i| (0..n).map(|j| y[i][j].to_f64() * fm[j]).sum::<f64>().abs()).fold(0.0, f64::max);
    let mmax = m.iter().map(|x| x.to_f64().abs()).fold(0.0, f64::max);
    let floor_ = (1.0 + mmax) * 2f64.powi(-(rules.plancher_r_log2 as i32));
    let base = step.max(floor_);
    // Rump's epsilon-inflation: after a failure, the next radius covers K(B) around m, times the ladder factor;
    // it thus follows the real interval evaluation error of F(m) (absolute floor of doubles), which the Newton
    // step |Y F(m)| does not see.
    let mut rv = vec![Rational::from_f64(base * rules.factors_r[0] as f64).unwrap(); n];
    let mut last_ = None;
    for fct in &rules.factors_r {
        let rap = krawczyk_test(f, m, &rv, &y, signs);
        if rap.proved {
            return Ok(rap);
        }
        let gap = rap
            .k
            .iter()
            .zip(m)
            .map(|(ki, mi)| {
                let c = mi.to_f64();
                (ki.hi - c).abs().max((c - ki.lo).abs())
            })
            .fold(0.0, f64::max);
        let next_ = (gap * *fct as f64).max(base * *fct as f64);
        rv = vec![Rational::from_f64(next_).unwrap(); n];
        last_ = Some(rap);
    }
    Ok(last_.unwrap())
}

// ---------------------------------------------------------------------------------------------------------------
// JSON input (command "witness" of api.rs)
// ---------------------------------------------------------------------------------------------------------------

fn q(v: &Value) -> Result<Rational, String> {
    crate::api::q(v)
}
fn qs(v: &Value) -> Result<Vec<Rational>, String> {
    v.as_array().ok_or_else(|| format!("list expected: {v}"))?.iter().map(q).collect()
}
fn mat(v: &Value) -> Result<Vec<Vec<Rational>>, String> {
    v.as_array().ok_or("matrix expected")?.iter().map(qs).collect()
}
fn floats(v: &Value) -> Result<Vec<f64>, String> {
    v.as_array()
        .ok_or("list of floats expected")?
        .iter()
        .map(|x| x.as_f64().ok_or_else(|| format!("unreadable float: {x}")))
        .collect()
}

/// Sparse polynomial: [[[e1, …, en], "p/q"], …].
pub fn sparse_json(n: usize, v: &Value) -> Result<Sparse, String> {
    let mut mon = vec![];
    for t in v.as_array().ok_or("sparse polynomial: list expected")? {
        let e: Vec<u32> = t[0]
            .as_array()
            .ok_or("exponents expected")?
            .iter()
            .map(|k| k.as_u64().map(|k| k as u32).ok_or("unreadable exponent"))
            .collect::<Result<_, _>>()?;
        if e.len() != n {
            return Err(format!("monomial with {} exponents, {} variables expected", e.len(), n));
        }
        mon.push((e, q(&t[1])?));
    }
    Ok(Sparse { n, mon })
}

fn iv_json(x: &Iv) -> Value {
    json!([x.lo, x.hi])
}

/// Command "witness": field "judge" = "krawczyk" | "affine" | "rational".
pub fn call_json(d: &Value, rules: &Rules) -> Result<Value, String> {
    match d["judge"].as_str().ok_or("witness: field \"judge\" (krawczyk | affine | rational) missing")? {
        "krawczyk" => {
            let m = qs(&d["m"])?;
            let n = m.len();
            let sys = SparseSystem(
                d["system"]
                    .as_array()
                    .ok_or("system missing")?
                    .iter()
                    .map(|p| sparse_json(n, p))
                    .collect::<Result<_, _>>()?,
            );
            if sys.0.len() != n {
                return Err(format!("non-square system: {} equations, {} unknowns", sys.0.len(), n));
            }
            let signs: Vec<Sparse> = match d["signs"].as_array() {
                Some(a) => a.iter().map(|p| sparse_json(n, p)).collect::<Result<_, _>>()?,
                None => vec![],
            };
            let r = if d["r"].is_null() { None } else { Some(qs(&d["r"])?) };
            let y = if d["y"].is_null() { None } else { Some(mat(&d["y"])?) };
            let rap = krawczyk(&sys, &m, r.as_deref(), y.as_deref(), &signs, rules)?;
            Ok(json!({"judge": "krawczyk", "outcome": if rap.proved { "proved" } else { "not_concluded" },
                      "box_k": rap.k.iter().map(iv_json).collect::<Vec<_>>(),
                      "r_used": rap.r.iter().map(|x| x.to_string()).collect::<Vec<_>>(),
                      "signs": rap.signs,
                      "statement": "K(B) ⊂ int B: F has a unique zero in B = m + [−r, r]ⁿ (THEORIE-RZ, TJ-2 (c))"}))
        }
        "affine" => {
            let w = floats(&d["w"])?;
            let a = if d["a"].is_null() { vec![] } else { mat(&d["a"])? };
            let b = if d["b"].is_null() { vec![] } else { qs(&d["b"])? };
            let mut g = if d["g"].is_null() { vec![] } else { mat(&d["g"])? };
            let mut h = if d["h"].is_null() { vec![] } else { qs(&d["h"])? };
            // shortcut: "positives" = indices i with w_i > 0 required
            if let Some(p) = d["positives"].as_array() {
                for i in p {
                    let i = i.as_u64().ok_or("unreadable index")? as usize;
                    if i >= w.len() {
                        return Err("positive index out of range".into());
                    }
                    let mut row = vec![Rational::new(); w.len()];
                    row[i] = Rational::from(1);
                    g.push(row);
                    h.push(Rational::new());
                }
            }
            if a.iter().any(|r| r.len() != w.len())
                || g.iter().any(|r| r.len() != w.len())
                || a.len() != b.len()
                || g.len() != h.len()
            {
                return Err("dimensions of A, b, G, h".into());
            }
            match affine_judge(&a, &b, &g, &h, &w) {
                None => Ok(json!({"judge": "affine", "outcome": "not_concluded", "reason": "A w = b inconsistent"})),
                Some(r) => Ok(
                    json!({"judge": "affine", "outcome": if r.failures.is_empty() { "proved" } else { "not_concluded" },
                                     "w": r.w.iter().map(|x| x.to_string()).collect::<Vec<_>>(),
                                     "failures": r.failures, "margin": r.margin.map(|m| m.to_string())}),
                ),
            }
        }
        "rational" => {
            let x = floats(&d["values"])?;
            let scale: Vec<Value> = rules.denominators_log2.iter().map(|&k| {
                let qmax = Integer::from(1) << k;
                json!({"qmax_log2": k, "values": x.iter().map(|v| nearest_rational(*v, &qmax).to_string()).collect::<Vec<_>>()})
            }).collect();
            Ok(json!({"judge": "rational", "note": "proposer only (no proof)", "scale": scale,
                      "dyadic": x.iter().map(|v| Rational::from_f64(*v).map(|r| r.to_string())).collect::<Vec<_>>()}))
        }
        j => Err(format!("witness: unknown judge \"{j}\"")),
    }
}
