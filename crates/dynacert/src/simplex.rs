//! Verification of isolating blocks on simplices (Freudenthal mesh of the tube), any dimension n and any degree.
//! Faithful port of an earlier verifier (`verif_rs`, 2026-12-19; copy: the original is frozen).
//! Same JSON input, same output: a comparison script checks
//! that both binaries return the same output, in exact and interval arithmetic.
//! Computation of exact.py: tache_zone (L, M, O), tache_signe (I, Oo), tache_global (orientation, θ̇).
use crate::arith::Iv;
use rayon::prelude::*;
use rug::{Integer, Rational};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::time::Instant;

/// Arithmetic of the simplex kernel: the one of `arith`, plus the comparisons and JSON output of verif_rs.
pub trait Num: crate::arith::Num {
    /// lower bound of self < lower bound of o
    fn lt_lo(&self, o: &Self) -> bool;
    /// upper bound of |self| (as a value)
    fn abs_up(&self) -> Self;
    /// upper bound of self > upper bound of o
    fn gt_hi(&self, o: &Self) -> bool;
    fn to_json(&self) -> Value;
}

impl Num for Rational {
    fn lt_lo(&self, o: &Self) -> bool {
        self < o
    }
    fn abs_up(&self) -> Self {
        self.clone().abs()
    }
    fn gt_hi(&self, o: &Self) -> bool {
        self > o
    }
    fn to_json(&self) -> Value {
        json!(format!("{}/{}", self.numer(), self.denom()))
    }
}

impl Num for Iv {
    fn lt_lo(&self, o: &Self) -> bool {
        self.lo < o.lo
    }
    fn abs_up(&self) -> Self {
        let m = self.lo.abs().max(self.hi.abs());
        Iv { lo: m, hi: m }
    }
    fn gt_hi(&self, o: &Self) -> bool {
        self.hi > o.hi
    }
    fn to_json(&self) -> Value {
        json!([self.lo, self.hi])
    }
}

fn qi(i: i64) -> Rational {
    Rational::from(i)
}

struct Face {
    j: usize,
    sign: i64,
    eps: i64,
    k: usize,
    d: usize,
    nu: Vec<i64>,
    c: Vec<Vec<Rational>>,
    sinv: Vec<Rational>,
    ex: Vec<Vec<usize>>,
    coef: Vec<Rational>,
}

struct Ctx {
    n: usize,
    p: i64,
    pi: Vec<Vec<Rational>>,
    idx: Vec<Vec<i64>>,
    n32: Vec<Rational>,
    simp: Vec<Vec<usize>>,
    cell0: Vec<i64>,
    terms: Vec<Vec<(Vec<usize>, Rational)>>,
    deg_v: usize,
    lattice: HashMap<(usize, usize), (Vec<Vec<Rational>>, Vec<Vec<Rational>>)>,
}

fn exact_inverse(m: &[Vec<Rational>]) -> Option<Vec<Vec<Rational>>> {
    let n = m.len();
    let mut a: Vec<Vec<Rational>> = m
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let mut row = r.clone();
            for j in 0..n {
                row.push(qi((i == j) as i64));
            }
            row
        })
        .collect();
    for c in 0..n {
        let pv = (c..n).find(|&r| a[r][c].cmp0() != std::cmp::Ordering::Equal)?;
        a.swap(c, pv);
        let d = a[c][c].clone();
        for x in a[c].iter_mut() {
            *x = Rational::from(&*x / &d);
        }
        let pivot = a[c].clone();
        for r in 0..n {
            if r != c && a[r][c].cmp0() != std::cmp::Ordering::Equal {
                let f = a[r][c].clone();
                for (x, b) in a[r].iter_mut().zip(pivot.iter()) {
                    *x = &*x - Rational::from(&f * b);
                }
            }
        }
    }
    Some(a.into_iter().map(|r| r[n..].to_vec()).collect())
}

fn factorial(n: usize) -> Integer {
    let mut f = Integer::from(1);
    for i in 2..=n {
        f *= i as u32;
    }
    f
}

/// treillis(N, m1) of exact.py: lam points (itertools.product order) and inverse of the Bernstein matrix
fn lattice(nn: usize, m1: usize) -> (Vec<Vec<Rational>>, Vec<Vec<Rational>>) {
    let mut bs: Vec<Vec<usize>> = vec![];
    let mut cur = vec![0usize; m1];
    loop {
        if cur.iter().sum::<usize>() == nn {
            bs.push(cur.clone());
        }
        // lexicographic increment (last index fastest), base nn+1
        let mut i = m1;
        loop {
            if i == 0 {
                break;
            }
            i -= 1;
            if cur[i] < nn {
                cur[i] += 1;
                for k in i + 1..m1 {
                    cur[k] = 0;
                }
                break;
            } else if i == 0 {
                i = usize::MAX;
                break;
            }
        }
        if i == usize::MAX || (nn == 0) {
            break;
        }
    }
    if nn == 0 {
        bs = vec![vec![0; m1]];
    }
    let lam: Vec<Vec<Rational>> = if nn == 0 {
        vec![vec![Rational::from((1, m1 as u32)); m1]]
    } else {
        bs.iter().map(|b| b.iter().map(|&k| Rational::from((k as u32, nn as u32))).collect()).collect()
    };
    let mut cm = vec![];
    for l in &lam {
        let mut row = vec![];
        for b in &bs {
            let mut c = Rational::from(factorial(nn));
            for k in 0..m1 {
                c /= Rational::from(factorial(b[k]));
                for _ in 0..b[k] {
                    c *= l[k].clone();
                }
            }
            row.push(c);
        }
        cm.push(row);
    }
    (lam, exact_inverse(&cm).expect("invertible Bernstein basis"))
}

// ---------------------------------------------------------------- generic computation
struct Tr<T> {
    lam: Vec<Vec<T>>,
    ci: Vec<Vec<T>>,
}

fn conv_tr<T: Num>(t: &(Vec<Vec<Rational>>, Vec<Vec<Rational>>)) -> Tr<T> {
    Tr {
        lam: t.0.iter().map(|r| r.iter().map(T::from_q).collect()).collect(),
        ci: t.1.iter().map(|r| r.iter().map(T::from_q).collect()).collect(),
    }
}

fn bern<T: Num>(tr: &Tr<T>, vals: &[T]) -> Vec<T> {
    tr.ci
        .iter()
        .map(|row| {
            let mut s = T::zero();
            for (a, b) in row.iter().zip(vals) {
                s = s.add(&a.mul(b));
            }
            s
        })
        .collect()
}

struct FaceT<T> {
    c: Vec<Vec<T>>,
    sinv: Vec<T>,
    coef: Vec<T>,
    one: T,
    integers: Vec<T>,
}

fn vq<T: Num>(terms: &[Vec<(Vec<usize>, T)>], x: &[T]) -> Vec<T> {
    terms
        .iter()
        .map(|t| {
            let mut s = T::zero();
            for (mon, c) in t {
                let mut v = c.clone();
                for (xi, &e) in x.iter().zip(mon) {
                    for _ in 0..e {
                        v = v.mul(xi);
                    }
                }
                s = s.add(&v);
            }
            s
        })
        .collect()
}

fn poly<T: Num>(f: &Face, ft: &FaceT<T>, i: usize, x: &[T], grad: bool, n: usize) -> (T, Vec<T>) {
    let d = f.d;
    let y: Vec<T> = (0..n).map(|k| x[k].sub(&ft.c[i][k]).mul(&ft.sinv[i])).collect();
    let pw: Vec<Vec<T>> = (0..n)
        .map(|k| {
            let mut v = vec![ft.one.clone()];
            for e in 1..=d {
                let t = v[e - 1].mul(&y[k]);
                v.push(t);
            }
            v
        })
        .collect();
    let nm = f.ex.len();
    let mut v = T::zero();
    let mut g = vec![T::zero(); n];
    for (ci, e) in f.ex.iter().enumerate() {
        let c = &ft.coef[i * nm + ci];
        if f.coef[i * nm + ci].cmp0() == std::cmp::Ordering::Equal {
            continue;
        }
        let mut t = c.clone();
        for k in 0..n {
            t = t.mul(&pw[k][e[k]]);
        }
        v = v.add(&t);
        if grad {
            for i2 in 0..n {
                if e[i2] == 0 {
                    continue;
                }
                let mut t2 = c.mul(&ft.integers[e[i2]]).mul(&pw[i2][e[i2] - 1]);
                for k in 0..n {
                    if k != i2 {
                        t2 = t2.mul(&pw[k][e[k]]);
                    }
                }
                g[i2] = g[i2].add(&t2);
            }
        }
    }
    (v, g.iter().map(|gi| gi.mul(&ft.sinv[i])).collect())
}

/// morceau(f, layer) of exact.py, plus the shift that replaces the modulo p (see check_modulo)
fn piece(f: &Face, layer: i64, p: i64) -> (usize, i64, i64, i64) {
    if f.k == 1 {
        return (0, 0, p, 0);
    }
    let (s, shift) =
        if layer >= f.nu[0] { ((0..f.k).filter(|&i| f.nu[i] <= layer).max().unwrap(), 0) } else { (f.k - 1, p) };
    let org = f.nu[s];
    let l = (f.nu[(s + 1) % f.k] - org).rem_euclid(p);
    (s, org, if l != 0 { l } else { p }, shift)
}

fn g_and_grad<T: Num>(
    f: &Face,
    ft: &FaceT<T>,
    x: &[T],
    th: &T,
    layer: i64,
    gth: &[T],
    grad: bool,
    p: i64,
    n: usize,
) -> (T, Vec<T>) {
    if f.k == 1 {
        return poly(f, ft, 0, x, grad, n);
    }
    let (s, org, l, shift) = piece(f, layer, p);
    let inv_l = T::from_q(&Rational::from((1, l as u32)));
    // tau = ((th - org) mod p) / L; the modulo equals th - org + shift (checked exactly by check_modulo)
    let tau = th.sub(&T::from_q(&qi(org - shift))).mul(&inv_l);
    let (v0, g0) = poly(f, ft, s, x, grad, n);
    let (v1, g1) = poly(f, ft, (s + 1) % f.k, x, grad, n);
    let omt = ft.one.sub(&tau);
    let v = omt.mul(&v0).add(&tau.mul(&v1));
    if !grad {
        return (v, vec![]);
    }
    let dv = v1.sub(&v0).mul(&inv_l);
    let g = (0..n).map(|k| omt.mul(&g0[k]).add(&tau.mul(&g1[k])).add(&dv.mul(&gth[k]))).collect();
    (v, g)
}

/// In exact arithmetic: check that (th - org) mod p == th - org + shift for every th of the simplex (bounds layer, layer+1)
fn check_modulo(f: &Face, layer: i64, p: i64) {
    if f.k == 1 {
        return;
    }
    let (_, org, _, shift) = piece(f, layer, p);
    // th ranges over [layer, layer+1]; if th - org + shift is in [0, p) at both ends, it is everywhere,
    // and then equals (th - org) mod p (Python modulo, values in [0, p)).
    for th in [layer, layer + 1] {
        let r = th - org + shift;
        assert!(r >= 0 && r < p && r == (th - org).rem_euclid(p), "modulo");
    }
}

impl Ctx {
    fn valid_vertices(&self, s: &[usize], layer: i64) -> bool {
        (0..self.p).contains(&layer)
            && s.iter().all(|&v| self.idx.get(v).is_some_and(|ix| ix[0] == layer || ix[0] == (layer + 1) % self.p))
    }
    fn x(&self, v: usize) -> &Vec<Rational> {
        &self.pi[v]
    }
    fn param(&self, v: usize, layer: i64) -> Vec<Rational> {
        let ix = &self.idx[v];
        let k = ix[0];
        assert!(k == layer || k == (layer + 1) % self.p);
        let mut out = vec![qi(if k == layer { layer } else { layer + 1 })];
        for &i in &ix[1..] {
            out.push(self.n32[i as usize].clone());
        }
        out
    }
    /// geom of exact.py, in rationals: (Xs, Qs, J, grad theta)
    fn geom(
        &self,
        simp: &[usize],
        layer: i64,
    ) -> Option<(Vec<Vec<Rational>>, Vec<Vec<Rational>>, Vec<Vec<Rational>>, Vec<Rational>)> {
        let n = self.n;
        let xs: Vec<Vec<Rational>> = simp.iter().map(|&v| self.x(v).clone()).collect();
        let qs: Vec<Vec<Rational>> = simp.iter().map(|&v| self.param(v, layer)).collect();
        let xe: Vec<Vec<Rational>> =
            (0..n).map(|r| (1..=n).map(|c| Rational::from(&xs[c][r] - &xs[0][r])).collect()).collect();
        let qe: Vec<Vec<Rational>> =
            (0..n).map(|r| (1..=n).map(|c| Rational::from(&qs[c][r] - &qs[0][r])).collect()).collect();
        let qinv = exact_inverse(&qe)?;
        let jm: Vec<Vec<Rational>> = (0..n)
            .map(|r| {
                (0..n)
                    .map(|c| {
                        let mut s = Rational::new();
                        for m in 0..n {
                            s += Rational::from(&xe[r][m] * &qinv[m][c]);
                        }
                        s
                    })
                    .collect()
            })
            .collect();
        let gth = exact_inverse(&jm)?[0].clone();
        Some((xs, qs, jm, gth))
    }
}

fn det(m: &[Vec<Rational>]) -> Rational {
    let n = m.len();
    if n == 1 {
        return m[0][0].clone();
    }
    if n == 2 {
        return Rational::from(&m[0][0] * &m[1][1]) - Rational::from(&m[0][1] * &m[1][0]);
    }
    let mut s = Rational::new();
    for c in 0..n {
        if m[0][c].cmp0() == std::cmp::Ordering::Equal {
            continue;
        }
        let sub: Vec<Vec<Rational>> = m[1..]
            .iter()
            .map(|r| {
                let mut r2 = r[..c].to_vec();
                r2.extend_from_slice(&r[c + 1..]);
                r2
            })
            .collect();
        let t = Rational::from(&m[0][c] * &det(&sub));
        if c % 2 == 0 {
            s += t;
        } else {
            s -= t;
        }
    }
    s
}

fn pts<T: Num>(xs: &[Vec<T>], ths: &[T], lam: &[Vec<T>], n: usize) -> Vec<(Vec<T>, T)> {
    lam.iter()
        .map(|l| {
            let x = (0..n)
                .map(|k| {
                    let mut s = T::zero();
                    for v in 0..xs.len() {
                        s = s.add(&l[v].mul(&xs[v][k]));
                    }
                    s
                })
                .collect();
            let mut th = T::zero();
            for v in 0..xs.len() {
                th = th.add(&l[v].mul(&ths[v]));
            }
            (x, th)
        })
        .collect()
}

fn minimum<T: Num>(v: Vec<T>) -> T {
    let mut m = v[0].clone();
    for x in &v[1..] {
        if x.lt_lo(&m) {
            m = x.clone();
        }
    }
    m
}

struct Prep<T> {
    terms: Vec<Vec<(Vec<usize>, T)>>,
    faces: Vec<FaceT<T>>,
    tr: HashMap<(usize, usize), Tr<T>>,
}

fn prep<T: Num>(ctx: &Ctx, faces: &[Face]) -> Prep<T> {
    Prep {
        terms: ctx.terms.iter().map(|t| t.iter().map(|(m, c)| (m.clone(), T::from_q(c))).collect()).collect(),
        faces: faces
            .iter()
            .map(|f| FaceT {
                c: f.c.iter().map(|r| r.iter().map(T::from_q).collect()).collect(),
                sinv: f.sinv.iter().map(T::from_q).collect(),
                coef: f.coef.iter().map(T::from_q).collect(),
                one: T::from_q(&qi(1)),
                integers: (0..=f.d as i64).map(|e| T::from_q(&qi(e))).collect(),
            })
            .collect(),
        tr: ctx.lattice.iter().map(|(k, v)| (*k, conv_tr(v))).collect(),
    }
}

fn cv<T: Num>(m: &[Vec<Rational>]) -> Vec<Vec<T>> {
    m.iter().map(|r| r.iter().map(T::from_q).collect()).collect()
}

/// (Lmin, Mmin, Omax, defects) for a simplex of the zone
fn zone_one<T: Num>(ctx: &Ctx, pr: &Prep<T>, f: &Face, ft: &FaceT<T>, ti: usize) -> Result<(T, T, T, usize), String> {
    let n = ctx.n;
    let m = n - 1;
    let (nl, nmm) = if f.k == 1 { (f.d - 1 + ctx.deg_v, f.d - 1) } else { (f.d + ctx.deg_v, f.d) };
    let simp = &ctx.simp[ti];
    let layer = ctx.cell0[ti];
    check_modulo(f, layer, ctx.p);
    let (xs, qs, jm, gth) = ctx.geom(simp, layer).ok_or("simplex: singular zone geometry")?;
    let xs: Vec<Vec<T>> = cv(&xs);
    let ths: Vec<T> = qs.iter().map(|q| T::from_q(&q[0])).collect();
    let jm: Vec<Vec<T>> = cv(&jm);
    let gth: Vec<T> = gth.iter().map(T::from_q).collect();
    let eps = T::from_q(&qi(f.eps));
    let sg = T::from_q(&qi(f.sign));
    let mut bad = 0;
    let trl = &pr.tr[&(nl, n + 1)];
    let vals: Vec<T> = pts(&xs, &ths, &trl.lam, n)
        .iter()
        .map(|(x, th)| {
            let (_, g) = g_and_grad(f, ft, x, th, layer, &gth, true, ctx.p, n);
            let v = vq(&pr.terms, x);
            let mut s = T::zero();
            for k in 0..n {
                s = s.add(&g[k].mul(&v[k]));
            }
            eps.mul(&s)
        })
        .collect();
    let b = minimum(bern(trl, &vals));
    if !b.pos() {
        bad += 1;
    }
    let trm = &pr.tr[&(nmm, n + 1)];
    let mut vt = vec![];
    let mut vo: Vec<Vec<T>> = vec![vec![]; m];
    for (x, th) in pts(&xs, &ths, &trm.lam, n) {
        let (_, g) = g_and_grad(f, ft, &x, &th, layer, &gth, true, ctx.p, n);
        let mut s = T::zero();
        for k in 0..n {
            s = s.add(&g[k].mul(&jm[k][1 + f.j]));
        }
        vt.push(sg.mul(&s));
        for o in 0..m {
            if o != f.j {
                let mut s = T::zero();
                for k in 0..n {
                    s = s.add(&g[k].mul(&jm[k][1 + o]));
                }
                vo[o].push(s);
            }
        }
    }
    let bt = minimum(bern(trm, &vt));
    if !bt.pos() {
        bad += 1;
    }
    let mut om = T::zero();
    for o in 0..m {
        if o != f.j {
            for c in bern(trm, &vo[o]) {
                let a = c.abs_up();
                if a.gt_hi(&om) {
                    om = a;
                }
            }
        }
    }
    Ok((b, bt, om, bad))
}

fn sign_one<T: Num>(
    ctx: &Ctx,
    pr: &Prep<T>,
    f: &Face,
    ft: &FaceT<T>,
    simp: &[usize],
    layer: i64,
    interior: bool,
) -> (T, usize) {
    let n = ctx.n;
    let ng = if f.k == 1 { f.d } else { f.d + 1 };
    check_modulo(f, layer, ctx.p);
    let xs: Vec<Vec<T>> = simp.iter().map(|&v| ctx.x(v).iter().map(T::from_q).collect()).collect();
    let ths: Vec<T> = simp.iter().map(|&v| T::from_q(&ctx.param(v, layer)[0])).collect();
    let tr = &pr.tr[&(ng, simp.len())];
    let vals: Vec<T> = pts(&xs, &ths, &tr.lam, n)
        .iter()
        .map(|(x, th)| g_and_grad(f, ft, x, th, layer, &[], false, ctx.p, n).0)
        .collect();
    let b = bern(tr, &vals);
    let v = minimum(if interior { b.iter().map(|c| c.neg()).collect() } else { b });
    let bad = if v.pos() { 0 } else { 1 };
    (v, bad)
}

fn global_one<T: Num>(ctx: &Ctx, pr: &Prep<T>, ti: usize) -> (i32, Option<T>, usize) {
    let n = ctx.n;
    let simp = &ctx.simp[ti];
    let layer = ctx.cell0[ti];
    let xs: Vec<Vec<Rational>> = simp.iter().map(|&v| ctx.x(v).clone()).collect();
    let qs: Vec<Vec<Rational>> = simp.iter().map(|&v| ctx.param(v, layer)).collect();
    let xe: Vec<Vec<Rational>> =
        (0..n).map(|r| (1..=n).map(|c| Rational::from(&xs[c][r] - &xs[0][r])).collect()).collect();
    let qe: Vec<Vec<Rational>> =
        (0..n).map(|r| (1..=n).map(|c| Rational::from(&qs[c][r] - &qs[0][r])).collect()).collect();
    let qd = Rational::from(&det(&xe) * &det(&qe));
    let sgn = match qd.cmp0() {
        std::cmp::Ordering::Greater => 1,
        std::cmp::Ordering::Less => -1,
        _ => 0,
    };
    if sgn == 0 {
        return (0, None, 1);
    }
    let (_, _, _, gth) = ctx.geom(simp, layer).expect("nonzero determinants checked");
    let gth: Vec<T> = gth.iter().map(T::from_q).collect();
    let xst: Vec<Vec<T>> = cv(&xs);
    let ths: Vec<T> = qs.iter().map(|q| T::from_q(&q[0])).collect();
    let tr = &pr.tr[&(ctx.deg_v, n + 1)];
    let vals: Vec<T> = pts(&xst, &ths, &tr.lam, n)
        .iter()
        .map(|(x, _)| {
            let v = vq(&pr.terms, x);
            let mut s = T::zero();
            for k in 0..n {
                s = s.add(&gth[k].mul(&v[k]));
            }
            s
        })
        .collect();
    let b = minimum(bern(tr, &vals));
    let bad = if b.pos() { 0 } else { 1 };
    (sgn, Some(b), bad)
}

fn reduce_min<T: Num>(a: Option<T>, b: Option<T>) -> Option<T> {
    match (a, b) {
        (None, x) | (x, None) => x,
        (Some(a), Some(b)) => Some(if b.lt_lo(&a) { b } else { a }),
    }
}

fn run<T: Num>(ctx: &Ctx, faces: &[Face], tasks: &Value, mode: &str) -> Result<Value, String> {
    let pr: Prep<T> = prep(ctx, faces);
    let mut out = serde_json::Map::new();
    let t0 = Instant::now();
    for (fi, f) in faces.iter().enumerate() {
        let ft = &pr.faces[fi];
        let tk = &tasks["faces"][fi];
        let name = tk["name"].as_str().ok_or("simplex: face name missing")?;
        let zone = indices(&tk["zone"])?;
        if zone.is_empty() || zone.iter().any(|&i| i >= ctx.simp.len()) {
            return Err("simplex: empty or invalid zone".into());
        }
        let items = |key: &str| -> Result<Vec<(Vec<usize>, i64)>, String> {
            array(&tk[key])?
                .iter()
                .map(|it| {
                    let s = indices(&it[0])?;
                    let l = signed(&it[1])?;
                    if !(ctx.n..=ctx.n + 1).contains(&s.len()) || !ctx.valid_vertices(&s, l) {
                        return Err("simplex: invalid face vertices or layer".into());
                    }
                    Ok((s, l))
                })
                .collect()
        };
        let inter = items("inter")?;
        let fac = items("fac")?;
        let rz: Vec<(T, T, T, usize)> =
            zone.par_iter().map(|&ti| zone_one(ctx, &pr, f, ft, ti)).collect::<Result<_, _>>()?;
        let ri: Vec<(T, usize)> = inter.par_iter().map(|(s, l)| sign_one(ctx, &pr, f, ft, s, *l, true)).collect();
        let ro: Vec<(T, usize)> = fac.par_iter().map(|(s, l)| sign_one(ctx, &pr, f, ft, s, *l, false)).collect();
        let l = rz.iter().map(|r| r.0.clone()).fold(None, |a, b| reduce_min(a, Some(b))).unwrap();
        let mm = rz.iter().map(|r| r.1.clone()).fold(None, |a, b| reduce_min(a, Some(b))).unwrap();
        let mut om = T::zero();
        for r in &rz {
            if r.2.gt_hi(&om) {
                om = r.2.clone();
            }
        }
        let i = ri.iter().map(|r| r.0.clone()).fold(None, |a, b| reduce_min(a, Some(b)));
        let oo = ro.iter().map(|r| r.0.clone()).fold(None, |a, b| reduce_min(a, Some(b)));
        let bad: usize = rz.iter().map(|r| r.3).sum::<usize>()
            + ri.iter().map(|r| r.1).sum::<usize>()
            + ro.iter().map(|r| r.1).sum::<usize>();
        out.insert(name.to_string(), json!({"L": l.to_json(), "M": mm.to_json(), "O": om.to_json(),
            "I": i.map(|v| v.to_json()), "Oo": oo.map(|v| v.to_json()), "defects": bad, "t": t0.elapsed().as_secs_f64()}));
        eprintln!("{} {} {:.2} s", mode, tk["name"], t0.elapsed().as_secs_f64());
    }
    let mut res = json!({"mode": mode, "faces": Value::Object(out)});
    if tasks["global"].as_bool().unwrap() {
        let ids: Vec<usize> = (0..ctx.simp.len()).collect();
        let rg: Vec<(i32, Option<T>, usize)> = ids.par_iter().map(|&ti| global_one(ctx, &pr, ti)).collect();
        let pos = rg.iter().filter(|r| r.0 == 1).count();
        let neg = rg.iter().filter(|r| r.0 == -1).count();
        let zer = rg.iter().filter(|r| r.0 == 0).count();
        let thmin = rg.iter().map(|r| r.1.clone()).fold(None, reduce_min);
        let badg: usize = rg.iter().map(|r| r.2).sum();
        res["global"] = json!({"positives": pos, "negatives": neg, "degenerate_cases": zer, "theta_min": thmin.map(|t| t.to_json()), "defects": badg});
    }
    res["t"] = json!(t0.elapsed().as_secs_f64());
    Ok(res)
}

fn array(v: &Value) -> Result<&[Value], String> {
    v.as_array().map(Vec::as_slice).ok_or_else(|| "simplex: expected an array".into())
}

fn index(v: &Value) -> Result<usize, String> {
    v.as_u64().and_then(|u| usize::try_from(u).ok()).ok_or_else(|| "simplex: expected an index".into())
}

fn signed(v: &Value) -> Result<i64, String> {
    v.as_i64().ok_or_else(|| "simplex: expected an integer".into())
}

fn ints(v: &Value) -> Result<Vec<i64>, String> {
    array(v)?.iter().map(signed).collect()
}

fn indices(v: &Value) -> Result<Vec<usize>, String> {
    array(v)?.iter().map(index).collect()
}

fn degree(e: &[usize]) -> Result<usize, String> {
    e.iter()
        .try_fold(0usize, |a, b| a.checked_add(*b))
        .filter(|&d| d <= u32::MAX as usize)
        .ok_or_else(|| "simplex: degree overflow".into())
}

fn parse_face(f: &Value) -> Result<Face, String> {
    let qq = u32::try_from(index(&f["Q"])?).map_err(|_| "simplex: Q overflow")?;
    let c = array(&f["centers_2p10"])?
        .iter()
        .map(|r| Ok(ints(r)?.into_iter().map(|c| Rational::from((c, 1024))).collect()))
        .collect::<Result<_, String>>()?;
    let sinv = ints(&f["log2S"])?
        .into_iter()
        .map(|e| {
            let shift = u32::try_from(e.unsigned_abs()).map_err(|_| "simplex: scale overflow")?;
            let power = Integer::from(1) << shift;
            Ok(if e >= 0 { Rational::from((1, power)) } else { Rational::from(power) })
        })
        .collect::<Result<_, String>>()?;
    let coef = array(&f["coef"])?
        .iter()
        .map(|c| {
            let num = Integer::from_str_radix(&c.to_string(), 10).map_err(|_| "simplex: invalid coefficient")?;
            Ok(Rational::from((num, Integer::from(1) << qq)))
        })
        .collect::<Result<_, String>>()?;
    Ok(Face {
        j: index(&f["j"])?,
        sign: signed(&f["sign"])?,
        eps: signed(&f["eps"])?,
        k: index(&f["K"])?,
        d: index(&f["d"])?,
        nu: ints(&f["nodes"])?,
        c,
        sinv,
        ex: array(&f["monomials"])?.iter().map(indices).collect::<Result<_, _>>()?,
        coef,
    })
}

/// Run a verification. Invalid data are refused before indexing mesh arrays or evaluating the field.
pub fn run_check(data: &Value, mode: &str) -> Result<Value, String> {
    let mode = crate::legacy::value("mode", mode);
    if !matches!(mode, "exact" | "interval") {
        return Err("mode: exact or interval".into());
    }
    let n = index(&data["n"])?;
    let p = signed(&data["p"])?;
    let den = Integer::from_str_radix(data["den"].as_str().ok_or("simplex: denominator expected")?, 10)
        .map_err(|_| "simplex: invalid denominator")?;
    if den == 0 || n == 0 || n >= u32::MAX as usize || !(1..=i64::from(u32::MAX)).contains(&p) {
        return Err("simplex: invalid dimension, period or denominator".into());
    }
    let pi: Vec<Vec<Rational>> = array(&data["PI"])?
        .iter()
        .map(|r| Ok(ints(r)?.into_iter().map(|c| Rational::from((Integer::from(c), den.clone()))).collect()))
        .collect::<Result<_, String>>()?;
    let idx: Vec<Vec<i64>> = array(&data["idx"])?.iter().map(ints).collect::<Result<_, _>>()?;
    let n32: Vec<Rational> = ints(&data["N32"])?.into_iter().map(|c| Rational::from((c, 32))).collect();
    if pi.is_empty()
        || pi.len() != idx.len()
        || pi.iter().any(|r| r.len() != n)
        || idx.iter().any(|r| {
            r.len() != n || !(0..p).contains(&r[0]) || r[1..].iter().any(|&v| v < 0 || v as usize >= n32.len())
        })
    {
        return Err("simplex: invalid grid dimensions or index".into());
    }
    let simp: Vec<Vec<usize>> = array(&data["simp"])?.iter().map(indices).collect::<Result<_, _>>()?;
    let cell0 = ints(&data["cell0"])?;
    let mut deg_v = 0;
    let mut terms = Vec::new();
    for t in array(&data["terms"])? {
        let mut row = Vec::new();
        for mc in array(t)? {
            let e = indices(&mc[0])?;
            if e.len() != n {
                return Err("simplex: field exponent dimension".into());
            }
            deg_v = deg_v.max(degree(&e)?);
            let c = mc[1]
                .as_str()
                .ok_or("simplex: expected rational string")?
                .parse::<Rational>()
                .map_err(|_| "simplex: invalid rational")?;
            row.push((e, c));
        }
        terms.push(row);
    }
    if terms.len() != n || terms.iter().all(Vec::is_empty) {
        return Err("simplex: missing field terms".into());
    }
    let mut ctx = Ctx { n, p, pi, idx, n32, simp, cell0, terms, deg_v, lattice: HashMap::new() };
    if ctx.simp.is_empty()
        || ctx.simp.len() != ctx.cell0.len()
        || !ctx.simp.iter().zip(&ctx.cell0).all(|(s, &l)| s.len() == n + 1 && ctx.valid_vertices(s, l))
    {
        return Err("simplex: invalid mesh or layer".into());
    }
    let faces: Vec<Face> = array(&data["faces"])?.iter().map(parse_face).collect::<Result<_, _>>()?;
    for (fi, f) in faces.iter().enumerate() {
        if f.k == 0
            || f.nu.len() != f.k
            || f.c.len() != f.k
            || f.sinv.len() != f.k
            || f.k.checked_mul(f.ex.len()) != Some(f.coef.len())
        {
            return Err(format!("face {fi}: lengths"));
        }
        if f.j >= n - 1
            || !matches!(f.eps, -1 | 1)
            || !matches!(f.sign, -1 | 1)
            || f.d == 0
            || f.d > (u32::MAX as usize).saturating_sub(deg_v.max(1))
        {
            return Err(format!("face {fi}: j, eps, sign or d"));
        }
        if f.c.iter().any(|c| c.len() != n)
            || f.ex.iter().any(|e| e.len() != n || degree(e).ok().is_none_or(|d| d > f.d))
        {
            return Err(format!("face {fi}: center or monomial"));
        }
        if f.nu.iter().any(|&v| v < 0 || v >= p) || f.nu.windows(2).any(|w| w[0] >= w[1]) {
            return Err(format!("face {fi}: nodes"));
        }
    }
    let tasks = &data["tasks"];
    if tasks["global"].as_bool().is_none() || (!faces.is_empty() && array(&tasks["faces"])?.len() != faces.len()) {
        return Err("simplex: invalid tasks".into());
    }
    let mut keys = vec![(deg_v, n + 1)];
    for f in &faces {
        if f.k == 1 {
            keys.push((f.d - 1 + deg_v, n + 1));
            keys.push((f.d - 1, n + 1));
            keys.push((f.d, n + 1));
            keys.push((f.d, n));
        } else {
            keys.push((f.d + deg_v, n + 1));
            keys.push((f.d, n + 1));
            keys.push((f.d + 1, n + 1));
            keys.push((f.d + 1, n));
        }
    }
    for k in keys {
        ctx.lattice.entry(k).or_insert_with(|| lattice(k.0, k.1));
    }
    if mode == "exact" {
        return run::<Rational>(&ctx, &faces, tasks, mode);
    }
    let report = run::<Iv>(&ctx, &faces, tasks, mode)?;
    // Non-finite JSON numbers become null, so check both endpoints.
    fn valid(v: &Value) -> bool {
        match v {
            Value::Array(a) => a.len() == 2 && matches!((a[0].as_f64(),a[1].as_f64()), (Some(lo),Some(hi)) if lo<=hi),
            Value::Object(o) => o.values().all(valid),
            _ => true,
        }
    }
    if !valid(&report) {
        return Err("simplex: invalid interval bound".into());
    }
    Ok(report)
}
