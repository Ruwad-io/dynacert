//! Vérification des blocs isolants sur simplexes (maillage de Freudenthal du tube), toute dimension n et tout degré.
//! Portage fidèle de `blocs-automatiques/perf/verif_rs/src/main.rs` (19 déc. 2026, copie : perf/ n'est pas modifié).
//! Même entrée JSON (préparée par `blocsrapides.verification.entree`), même sortie : `tests/compare_verif_rs.sh` vérifie
//! que les deux binaires rendent la même sortie, en exact et en intervalles.
//! Calcul de auto/exact.py : tache_zone (L, M, O), tache_signe (I, Oo), tache_global (orientation, θ̇).
use crate::arith::Iv;
use rayon::prelude::*;
use rug::{Integer, Rational};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::time::Instant;

/// Arithmétique du noyau des simplexes : celle de `arith`, plus les comparaisons et la sortie JSON de verif_rs.
pub trait Num: crate::arith::Num {
    /// borne inférieure de self < borne inférieure de o
    fn lt_lo(&self, o: &Self) -> bool;
    /// borne supérieure de |self| (comme valeur)
    fn abs_up(&self) -> Self;
    /// borne supérieure de self > borne supérieure de o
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

fn assert_finite(v: &Iv) {
    assert!(v.lo.is_finite() && v.hi.is_finite() && v.lo <= v.hi, "intervalle non fini");
}

// ---------------------------------------------------------------- donnees
fn q(s: &str) -> Rational {
    s.parse::<Rational>().expect("rationnel")
}
fn qi(i: i64) -> Rational {
    Rational::from(i)
}

struct Face {
    j: usize,
    signe: i64,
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
    termes: Vec<Vec<(Vec<usize>, Rational)>>,
    deg_v: usize,
    treillis: HashMap<(usize, usize), (Vec<Vec<Rational>>, Vec<Vec<Rational>>)>,
}

fn inv_exact(m: &[Vec<Rational>]) -> Vec<Vec<Rational>> {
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
        let pv = (c..n).find(|&r| a[r][c].cmp0() != std::cmp::Ordering::Equal).expect("matrice singuliere");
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
    a.into_iter().map(|r| r[n..].to_vec()).collect()
}

fn factorial(n: usize) -> Integer {
    let mut f = Integer::from(1);
    for i in 2..=n {
        f *= i as u32;
    }
    f
}

/// treillis(N, m1) de exact.py : points lam (ordre de itertools.product) et inverse de la matrice de Bernstein
fn treillis(nn: usize, m1: usize) -> (Vec<Vec<Rational>>, Vec<Vec<Rational>>) {
    let mut bs: Vec<Vec<usize>> = vec![];
    let mut cur = vec![0usize; m1];
    loop {
        if cur.iter().sum::<usize>() == nn {
            bs.push(cur.clone());
        }
        // increment lexicographique (dernier indice le plus rapide), base nn+1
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
    (lam, inv_exact(&cm))
}

// ---------------------------------------------------------------- calcul generique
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
    entiers: Vec<T>,
}

fn vq<T: Num>(termes: &[Vec<(Vec<usize>, T)>], x: &[T]) -> Vec<T> {
    termes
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
                let mut t2 = c.mul(&ft.entiers[e[i2]]).mul(&pw[i2][e[i2] - 1]);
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

/// morceau(f, layer) de exact.py, plus le decalage qui remplace le modulo p (voir verifie_modulo)
fn morceau(f: &Face, layer: i64, p: i64) -> (usize, i64, i64, i64) {
    if f.k == 1 {
        return (0, 0, p, 0);
    }
    let (s, shift) =
        if layer >= f.nu[0] { ((0..f.k).filter(|&i| f.nu[i] <= layer).max().unwrap(), 0) } else { (f.k - 1, p) };
    let org = f.nu[s];
    let l = (f.nu[(s + 1) % f.k] - org).rem_euclid(p);
    (s, org, if l != 0 { l } else { p }, shift)
}

fn g_et_grad<T: Num>(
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
    let (s, org, l, shift) = morceau(f, layer, p);
    let inv_l = T::from_q(&Rational::from((1, l as u32)));
    // tau = ((th - org) mod p) / L ; le modulo vaut th - org + shift (verifie en exact par verifie_modulo)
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

/// En exact : verifie que (th - org) mod p == th - org + shift pour tous les th du simplexe (bornes layer, layer+1)
fn verifie_modulo(f: &Face, layer: i64, p: i64) {
    if f.k == 1 {
        return;
    }
    let (_, org, _, shift) = morceau(f, layer, p);
    // th parcourt [layer, layer+1] ; si th - org + shift est dans [0, p) aux deux bouts, il l'est partout,
    // et vaut alors (th - org) mod p (modulo de Python, a valeurs dans [0, p)).
    for th in [layer, layer + 1] {
        let r = th - org + shift;
        assert!(r >= 0 && r < p && r == (th - org).rem_euclid(p), "modulo");
    }
}

impl Ctx {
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
    /// geom de exact.py, en rationnels : (Xs, Qs, J, grad theta)
    fn geom(
        &self,
        simp: &[usize],
        layer: i64,
    ) -> (Vec<Vec<Rational>>, Vec<Vec<Rational>>, Vec<Vec<Rational>>, Vec<Rational>) {
        let n = self.n;
        let xs: Vec<Vec<Rational>> = simp.iter().map(|&v| self.x(v).clone()).collect();
        let qs: Vec<Vec<Rational>> = simp.iter().map(|&v| self.param(v, layer)).collect();
        let xe: Vec<Vec<Rational>> =
            (0..n).map(|r| (1..=n).map(|c| Rational::from(&xs[c][r] - &xs[0][r])).collect()).collect();
        let qe: Vec<Vec<Rational>> =
            (0..n).map(|r| (1..=n).map(|c| Rational::from(&qs[c][r] - &qs[0][r])).collect()).collect();
        let qinv = inv_exact(&qe);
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
        let gth = inv_exact(&jm)[0].clone();
        (xs, qs, jm, gth)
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
    termes: Vec<Vec<(Vec<usize>, T)>>,
    faces: Vec<FaceT<T>>,
    tr: HashMap<(usize, usize), Tr<T>>,
}

fn prep<T: Num>(ctx: &Ctx, faces: &[Face]) -> Prep<T> {
    Prep {
        termes: ctx.termes.iter().map(|t| t.iter().map(|(m, c)| (m.clone(), T::from_q(c))).collect()).collect(),
        faces: faces
            .iter()
            .map(|f| FaceT {
                c: f.c.iter().map(|r| r.iter().map(T::from_q).collect()).collect(),
                sinv: f.sinv.iter().map(T::from_q).collect(),
                coef: f.coef.iter().map(T::from_q).collect(),
                one: T::from_q(&qi(1)),
                entiers: (0..=f.d as i64).map(|e| T::from_q(&qi(e))).collect(),
            })
            .collect(),
        tr: ctx.treillis.iter().map(|(k, v)| (*k, conv_tr(v))).collect(),
    }
}

fn cv<T: Num>(m: &[Vec<Rational>]) -> Vec<Vec<T>> {
    m.iter().map(|r| r.iter().map(T::from_q).collect()).collect()
}

/// (Lmin, Mmin, Omax, defauts) pour un simplexe de la zone
fn zone_un<T: Num>(ctx: &Ctx, pr: &Prep<T>, f: &Face, ft: &FaceT<T>, ti: usize) -> (T, T, T, usize) {
    let n = ctx.n;
    let m = n - 1;
    let (nl, nmm) = if f.k == 1 { (f.d - 1 + ctx.deg_v, f.d - 1) } else { (f.d + ctx.deg_v, f.d) };
    let simp = &ctx.simp[ti];
    let layer = ctx.cell0[ti];
    verifie_modulo(f, layer, ctx.p);
    let (xs, qs, jm, gth) = ctx.geom(simp, layer);
    let xs: Vec<Vec<T>> = cv(&xs);
    let ths: Vec<T> = qs.iter().map(|q| T::from_q(&q[0])).collect();
    let jm: Vec<Vec<T>> = cv(&jm);
    let gth: Vec<T> = gth.iter().map(T::from_q).collect();
    let eps = T::from_q(&qi(f.eps));
    let sg = T::from_q(&qi(f.signe));
    let mut bad = 0;
    let trl = &pr.tr[&(nl, n + 1)];
    let vals: Vec<T> = pts(&xs, &ths, &trl.lam, n)
        .iter()
        .map(|(x, th)| {
            let (_, g) = g_et_grad(f, ft, x, th, layer, &gth, true, ctx.p, n);
            let v = vq(&pr.termes, x);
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
        let (_, g) = g_et_grad(f, ft, &x, &th, layer, &gth, true, ctx.p, n);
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
    (b, bt, om, bad)
}

fn signe_un<T: Num>(
    ctx: &Ctx,
    pr: &Prep<T>,
    f: &Face,
    ft: &FaceT<T>,
    simp: &[usize],
    layer: i64,
    interieur: bool,
) -> (T, usize) {
    let n = ctx.n;
    let ng = if f.k == 1 { f.d } else { f.d + 1 };
    verifie_modulo(f, layer, ctx.p);
    let xs: Vec<Vec<T>> = simp.iter().map(|&v| ctx.x(v).iter().map(T::from_q).collect()).collect();
    let ths: Vec<T> = simp.iter().map(|&v| T::from_q(&ctx.param(v, layer)[0])).collect();
    let tr = &pr.tr[&(ng, simp.len())];
    let vals: Vec<T> = pts(&xs, &ths, &tr.lam, n)
        .iter()
        .map(|(x, th)| g_et_grad(f, ft, x, th, layer, &[], false, ctx.p, n).0)
        .collect();
    let b = bern(tr, &vals);
    let v = minimum(if interieur { b.iter().map(|c| c.neg()).collect() } else { b });
    let bad = if v.pos() { 0 } else { 1 };
    (v, bad)
}

fn global_un<T: Num>(ctx: &Ctx, pr: &Prep<T>, ti: usize) -> (i32, Option<T>, usize) {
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
    let (_, _, _, gth) = ctx.geom(simp, layer);
    let gth: Vec<T> = gth.iter().map(T::from_q).collect();
    let xst: Vec<Vec<T>> = cv(&xs);
    let ths: Vec<T> = qs.iter().map(|q| T::from_q(&q[0])).collect();
    let tr = &pr.tr[&(ctx.deg_v, n + 1)];
    let vals: Vec<T> = pts(&xst, &ths, &tr.lam, n)
        .iter()
        .map(|(x, _)| {
            let v = vq(&pr.termes, x);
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

fn run<T: Num>(ctx: &Ctx, faces: &[Face], tasks: &Value, mode: &str) -> Value {
    let pr: Prep<T> = prep(ctx, faces);
    let mut out = serde_json::Map::new();
    let t0 = Instant::now();
    for (fi, f) in faces.iter().enumerate() {
        let ft = &pr.faces[fi];
        let tk = &tasks["faces"][fi];
        let zone: Vec<usize> = tk["zone"].as_array().unwrap().iter().map(|v| v.as_u64().unwrap() as usize).collect();
        let items = |key: &str| -> Vec<(Vec<usize>, i64)> {
            tk[key]
                .as_array()
                .unwrap()
                .iter()
                .map(|it| {
                    (
                        it[0].as_array().unwrap().iter().map(|v| v.as_u64().unwrap() as usize).collect(),
                        it[1].as_i64().unwrap(),
                    )
                })
                .collect()
        };
        let inter = items("inter");
        let fac = items("fac");
        let rz: Vec<(T, T, T, usize)> = zone.par_iter().map(|&ti| zone_un(ctx, &pr, f, ft, ti)).collect();
        let ri: Vec<(T, usize)> = inter.par_iter().map(|(s, l)| signe_un(ctx, &pr, f, ft, s, *l, true)).collect();
        let ro: Vec<(T, usize)> = fac.par_iter().map(|(s, l)| signe_un(ctx, &pr, f, ft, s, *l, false)).collect();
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
        out.insert(tk["nom"].as_str().unwrap().to_string(), json!({"L": l.to_json(), "M": mm.to_json(), "O": om.to_json(),
            "I": i.map(|v| v.to_json()), "Oo": oo.map(|v| v.to_json()), "defauts": bad, "t": t0.elapsed().as_secs_f64()}));
        eprintln!("{} {} {:.2} s", mode, tk["nom"], t0.elapsed().as_secs_f64());
    }
    let mut res = json!({"mode": mode, "faces": Value::Object(out)});
    if tasks["global"].as_bool().unwrap() {
        let ids: Vec<usize> = (0..ctx.simp.len()).collect();
        let rg: Vec<(i32, Option<T>, usize)> = ids.par_iter().map(|&ti| global_un(ctx, &pr, ti)).collect();
        let pos = rg.iter().filter(|r| r.0 == 1).count();
        let neg = rg.iter().filter(|r| r.0 == -1).count();
        let zer = rg.iter().filter(|r| r.0 == 0).count();
        let thmin = rg.iter().map(|r| r.1.clone()).fold(None, reduce_min);
        let badg: usize = rg.iter().map(|r| r.2).sum();
        res["global"] = json!({"positifs": pos, "negatifs": neg, "degeneres": zer, "theta_min": thmin.map(|t| t.to_json()), "defauts": badg});
    }
    res["t"] = json!(t0.elapsed().as_secs_f64());
    res
}

/// Exécute une vérification. `Err` = entrée refusée (le binaire sort alors avec le code 2, comme verif_rs).
pub fn executer(data: &Value, mode: &str) -> Result<Value, String> {
    let n = data["n"].as_u64().unwrap() as usize;
    let den = Integer::from_str_radix(data["den"].as_str().unwrap(), 10).unwrap();
    let ints = |v: &Value| -> Vec<i64> { v.as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect() };
    let pi: Vec<Vec<Rational>> = data["PI"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| ints(r).into_iter().map(|c| Rational::from((Integer::from(c), den.clone()))).collect())
        .collect();
    let termes: Vec<Vec<(Vec<usize>, Rational)>> = data["termes"]
        .as_array()
        .unwrap()
        .iter()
        .map(|t| {
            t.as_array()
                .unwrap()
                .iter()
                .map(|mc| {
                    (
                        mc[0].as_array().unwrap().iter().map(|e| e.as_u64().unwrap() as usize).collect(),
                        q(mc[1].as_str().unwrap()),
                    )
                })
                .collect()
        })
        .collect();
    let deg_v = termes.iter().flat_map(|t| t.iter().map(|(m, _)| m.iter().sum::<usize>())).max().unwrap();
    let faces: Vec<Face> = data["faces"]
        .as_array()
        .unwrap()
        .iter()
        .map(|f| {
            let qq = f["Q"].as_u64().unwrap() as u32;
            Face {
                j: f["j"].as_u64().unwrap() as usize,
                signe: f["signe"].as_i64().unwrap(),
                eps: f["eps"].as_i64().unwrap(),
                k: f["K"].as_u64().unwrap() as usize,
                d: f["d"].as_u64().unwrap() as usize,
                nu: ints(&f["noeuds"]),
                c: f["centres_2p10"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|r| ints(r).into_iter().map(|c| Rational::from((c, 1024))).collect())
                    .collect(),
                sinv: ints(&f["log2S"])
                    .into_iter()
                    .map(|e| {
                        if e >= 0 {
                            Rational::from((1, Integer::from(1) << (e as u32)))
                        } else {
                            Rational::from(Integer::from(1) << ((-e) as u32))
                        }
                    })
                    .collect(),
                ex: f["monomes"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|e| e.as_array().unwrap().iter().map(|x| x.as_u64().unwrap() as usize).collect())
                    .collect(),
                coef: f["coef"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|c| {
                        Rational::from((Integer::from_str_radix(&c.to_string(), 10).unwrap(), Integer::from(1) << qq))
                    })
                    .collect(),
            }
        })
        .collect();
    // Controle de forme (meme regle que forme_face de auto/exact.py, plus les indices du maillage) : une entree mal formee
    // arrete le noyau avec un message (code 2), jamais un acces hors bornes.
    let nv = data["PI"].as_array().unwrap().len();
    let n32 = data["N32"].as_array().unwrap().len();
    let refuse = |m: String| -> Result<Value, String> { Err(m) };
    for (fi, f) in faces.iter().enumerate() {
        let nm = f.ex.len();
        if f.k < 1 || f.nu.len() != f.k || f.c.len() != f.k || f.sinv.len() != f.k || f.coef.len() != f.k * nm {
            return refuse(format!("face {} : longueurs", fi));
        }
        if f.j + 1 >= n || !(f.eps == 1 || f.eps == -1) || !(f.signe == 1 || f.signe == -1) || f.d < 1 {
            return refuse(format!("face {} : j, eps, signe ou d", fi));
        }
        if f.c.iter().any(|c| c.len() != n) {
            return refuse(format!("face {} : centre", fi));
        }
        if f.ex.iter().any(|e| e.len() != n || e.iter().sum::<usize>() > f.d) {
            return refuse(format!("face {} : monome de degre > d", fi));
        }
        let p = data["p"].as_i64().unwrap();
        if f.nu.iter().any(|&v| v < 0 || v >= p) || f.nu.windows(2).any(|w| w[0] >= w[1]) {
            return refuse(format!("face {} : noeuds", fi));
        }
    }
    for r in data["simp"].as_array().unwrap() {
        for v in r.as_array().unwrap() {
            if v.as_u64().is_none_or(|v| v as usize >= nv) {
                return refuse("simplexe : sommet hors maillage".into());
            }
        }
    }
    for r in data["idx"].as_array().unwrap() {
        for (t, v) in r.as_array().unwrap().iter().enumerate() {
            if t > 0 && v.as_u64().is_none_or(|v| v as usize >= n32) {
                return refuse("indice de grille".into());
            }
        }
    }
    let mut ctx = Ctx {
        n,
        p: data["p"].as_i64().unwrap(),
        pi,
        idx: data["idx"].as_array().unwrap().iter().map(&ints).collect(),
        n32: ints(&data["N32"]).into_iter().map(|c| Rational::from((c, 32))).collect(),
        simp: data["simp"]
            .as_array()
            .unwrap()
            .iter()
            .map(|r| ints(r).into_iter().map(|v| v as usize).collect())
            .collect(),
        cell0: data["cell0"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap()).collect(),
        termes,
        deg_v,
        treillis: HashMap::new(),
    };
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
        ctx.treillis.entry(k).or_insert_with(|| treillis(k.0, k.1));
    }
    let res = match mode {
        "exact" => run::<Rational>(&ctx, &faces, &data["taches"], mode),
        "intervalle" => {
            let r = run::<Iv>(&ctx, &faces, &data["taches"], mode);
            // garde : aucune borne non finie
            fn walk(v: &Value) {
                match v {
                    Value::Array(a) if a.len() == 2 && a[0].is_f64() => {
                        assert_finite(&Iv { lo: a[0].as_f64().unwrap(), hi: a[1].as_f64().unwrap() })
                    }
                    Value::Array(a) => a.iter().for_each(walk),
                    Value::Object(o) => o.values().for_each(walk),
                    _ => {}
                }
            }
            walk(&r);
            r
        }
        _ => return Err("mode : exact ou intervalle".into()),
    };
    Ok(res)
}
