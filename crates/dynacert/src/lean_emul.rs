//! lean_emul: exact integer emulation of the checks that the Lean kernel re-runs on a tube certificate
//! (generic judge of the chaos-in-Lean work).
//!
//! Goal: know within seconds, before a Lean build of several hours, whether every slice passes.
//! This module copies the Lean functions exactly (nested integer lists, no normalisation), as
//! `gen_g.py` did (commands emul, emulpass). The shape of the lists matters: `allNE` refuses an
//! empty list, so two equal polynomials with different shapes can give two different verdicts. We therefore
//! keep the same shapes as Lean, operation by operation.
//!
//! This is not a proof: the proof is the Lean kernel. The second judge remains gen_g.py.
//! Created on 2026-12-20. Comparison with gen_g.py: tests/lean_emul.rs.
//!
//! Input (api command `lean_emul`):
//!   `field`   : 3 components, each a list of [[e_x, e_y, e_z], "p/q"] (degree ≤ 2);
//!   `cert`    : the node file (section {i, c}, names, vertices {v: {noeuds: [{g, gd, …}], h}});
//!   `vertices` : (optional) subset of vertices; `slices`: (optional) {v: [k0, k1]}.
//! Output: per vertex, a string of slice verdicts (6 characters 0/1 per slice: D T U+ U− S+ S−) and a
//! string of passage verdicts (V true, Z off the plane, R outside the rectangles, 0 failure).
use crate::api::q;
use rayon::prelude::*;
use rug::{Integer, Rational};
use serde_json::{json, Value};
use std::collections::BTreeMap;

/// Constants of the Lean format (CertCalcG.lean). They are not settings: changing them changes
/// the certificate that Lean reads.
pub struct Rules {
    /// QField.m: common denominator of the nodes = m · 2^40, K_F = m · 2^121.
    pub m: u32,
}
impl Rules {
    pub fn standard() -> Self {
        Rules { m: 25 }
    }
}

// ------------------------------------------------------------------ nested lists, Lean operations
pub trait Ring: Clone + Send + Sync {
    fn add(&self, o: &Self) -> Self;
    fn mul(&self, o: &Self) -> Self;
    fn neg(&self) -> Self;
    fn zero() -> Self;
}
impl Ring for Integer {
    fn add(&self, o: &Self) -> Self {
        Integer::from(self + o)
    }
    fn mul(&self, o: &Self) -> Self {
        Integer::from(self * o)
    }
    fn neg(&self) -> Self {
        Integer::from(-self)
    }
    fn zero() -> Self {
        Integer::new()
    }
}
impl<T: Ring> Ring for Vec<T> {
    /// addL: termwise sum, then the tail of the longer one.
    fn add(&self, o: &Self) -> Self {
        let n = self.len().min(o.len());
        let mut r: Vec<T> = (0..n).map(|i| self[i].add(&o[i])).collect();
        r.extend_from_slice(&self[n..]);
        r.extend_from_slice(&o[n..]);
        r
    }
    /// mulL: r ← addL [a·b | b ∈ m] (0 :: r), a ranging over l backwards.
    fn mul(&self, o: &Self) -> Self {
        let mut r: Vec<T> = Vec::new();
        for a in self.iter().rev() {
            let ab: Vec<T> = o.iter().map(|b| a.mul(b)).collect();
            let mut zr = Vec::with_capacity(r.len() + 1);
            zr.push(T::zero());
            zr.extend(r);
            r = ab.add(&zr);
        }
        r
    }
    fn neg(&self) -> Self {
        self.iter().map(|a| a.neg()).collect()
    }
    fn zero() -> Self {
        Vec::new()
    }
}
type L1 = Vec<Integer>;
type L2 = Vec<L1>;
type L3 = Vec<L2>;

fn sub<T: Ring>(a: &T, b: &T) -> T {
    a.add(&b.neg())
}

/// bern: Bernstein coefficients by the Lean algorithm (bstep, pas).
fn bern<T: Ring>(l: &[T]) -> Vec<T> {
    let mut qv: Vec<T> = Vec::new();
    for c in l {
        if qv.is_empty() {
            qv = vec![c.clone()];
            continue;
        }
        let mut out = Vec::with_capacity(qv.len() + 1);
        out.push(qv[0].clone());
        let mut p = qv[0].clone();
        for x in &qv[1..] {
            out.push(p.add(x));
            p = x.clone();
        }
        out.push(p.add(c));
        qv = out;
    }
    qv
}
fn pos3(p: &L3) -> bool {
    let b = bern(p);
    !b.is_empty()
        && b.iter().all(|q| {
            let bq = bern(q);
            !bq.is_empty()
                && bq.iter().all(|r| {
                    let br = bern(r);
                    !br.is_empty() && br.iter().all(|a| *a > 0)
                })
        })
}
fn sign3(p: &L3) -> bool {
    pos3(p) || pos3(&p.neg())
}
fn is_zero3(p: &L3) -> bool {
    p.iter().all(|q| q.iter().all(|r| r.iter().all(|a| *a == 0)))
}

// ------------------------------------------------------------------ data
#[derive(Clone)]
struct Node {
    v: BTreeMap<&'static str, [Integer; 3]>,
}
const KEYS: [&str; 9] = ["g", "gd", "gdd", "c1", "c1d", "c1dd", "c2", "c2d", "c2dd"];

fn integer(x: &Value, den: &Integer) -> Result<Integer, String> {
    let r = q(x)? * Rational::from((den.clone(), 1));
    if *r.denom() != 1 {
        return Err(format!("value off the grid 1/{den}: {x}"));
    }
    Ok(r.numer().clone())
}

struct Field {
    terms: [Vec<(Integer, usize, [usize; 3])>; 3],
}

struct Context {
    field: Field,
    kf: Integer,
    s: Integer,
    sec_i: usize,
    sec_n: Integer,
    sj: usize,
    sk: usize,
}

fn read_field(d: &Value) -> Result<(Vec<Vec<([usize; 3], Rational)>>, Integer), String> {
    let c = d.as_array().filter(|a| a.len() == 3).ok_or("field: 3 components expected")?;
    let mut out = Vec::new();
    let mut s = Integer::from(1);
    for comp in c {
        let mut v = Vec::new();
        for t in comp.as_array().ok_or("unreadable component")? {
            let e = t[0].as_array().ok_or("unreadable exponent")?;
            let e: Vec<usize> =
                e.iter().map(|x| x.as_u64().map(|x| x as usize).ok_or("exponent")).collect::<Result<_, _>>()?;
            if e.len() != 3 || e.iter().sum::<usize>() > 2 {
                return Err("monomial of degree > 2 or dimension ≠ 3".into());
            }
            let c = q(&t[1])?;
            s = s.lcm(c.denom());
            v.push(([e[0], e[1], e[2]], c));
        }
        out.push(v);
    }
    Ok((out, s))
}

// ------------------------------------------------------------------ Hermite curves and tubes
fn k81() -> Integer {
    Integer::from(1) << 81
}
fn k41() -> Integer {
    Integer::from(1) << 41
}

fn herm(
    p0: &Integer,
    d0: &Integer,
    e0: &Integer,
    p1: &Integer,
    d1: &Integer,
    e1: &Integer,
    h: &Integer,
    deriv: bool,
) -> L1 {
    let a = k81() * p0;
    let b = k41() * d0 * h;
    let c = Integer::from(e0 * h) * h;
    let e = Integer::from(e1 * h) * h;
    let d = k41() * d1 * h;
    let f = k81() * p1;
    let c3 = Integer::from(-10 * &a) - 6 * &b - 3 * &c + &e - 4 * &d + 10 * &f;
    let c4 = Integer::from(15 * &a) + 8 * &b + 3 * &c - 2 * &e + 7 * &d - 15 * &f;
    let c5 = Integer::from(-6 * &a) - 3 * &b - &c + &e - 3 * &d + 6 * &f;
    if deriv {
        vec![b, 2 * c, 3 * c3, 4 * c4, 5 * c5]
    } else {
        vec![a, b, c, c3, c4, c5]
    }
}

struct Curves {
    g: [L1; 3],
    c1: [L1; 3],
    c2: [L1; 3],
    dg: [L1; 3],
    dc1: [L1; 3],
    dc2: [L1; 3],
}

fn curves(n0: &Node, n1: &Node, h: &Integer) -> Curves {
    let cv = |key: &str, i: usize, der: bool| {
        let k1 = format!("{key}d");
        let k2 = format!("{key}dd");
        herm(
            &n0.v[key][i],
            &n0.v[k1.as_str()][i],
            &n0.v[k2.as_str()][i],
            &n1.v[key][i],
            &n1.v[k1.as_str()][i],
            &n1.v[k2.as_str()][i],
            h,
            der,
        )
    };
    let t = |key: &str, der: bool| [cv(key, 0, der), cv(key, 1, der), cv(key, 2, der)];
    Curves {
        g: t("g", false),
        c1: t("c1", false),
        c2: t("c2", false),
        dg: t("g", true),
        dc1: t("c1", true),
        dc2: t("c2", true),
    }
}

fn lift0(p: &L1) -> L3 {
    p.iter().map(|a| vec![vec![a.clone()]]).collect()
}
fn lift1(p: &L1) -> L3 {
    p.iter().map(|a| vec![vec![], vec![Integer::from(2 * a)]]).collect()
}
fn lift2(p: &L1) -> L3 {
    p.iter().map(|a| vec![vec![Integer::new(), Integer::from(2 * a)]]).collect()
}
fn cst(c: Integer) -> L3 {
    vec![vec![vec![c]]]
}

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Pos,
    Neg,
    Free,
}
fn zconst(m: Mode, c: &L1) -> L1 {
    if m == Mode::Pos {
        c.clone()
    } else {
        c.neg()
    }
}

fn phi(m0: Mode, m1: Mode, g: &L1, c1: &L1, c2: &L1) -> L3 {
    let a = lift0(&g.add(&zconst(m0, c1).add(&zconst(m1, c2))));
    let z0 = if m0 == Mode::Free { lift1(c1) } else { vec![] };
    let z1 = if m1 == Mode::Free { lift2(c2) } else { vec![] };
    a.add(&z0.add(&z1))
}

fn field_p(cx: &Context, x: &[L3; 3]) -> [L3; 3] {
    let un = |i: usize| -> L3 {
        let mut out: Option<L3> = None;
        for (n, k, e) in &cx.field.terms[i] {
            let mut f: Vec<&L3> = Vec::new();
            for j in 0..3 {
                for _ in 0..e[j] {
                    f.push(&x[j]);
                }
            }
            let mut kfk = Integer::from(1);
            for _ in 0..*k {
                kfk *= &cx.kf;
            }
            let c = cst(Integer::from(n * &kfk));
            let t = if f.is_empty() {
                c
            } else {
                let mut m = f[0].clone();
                for u in &f[1..] {
                    m = m.mul(*u);
                }
                c.mul(&m)
            };
            out = Some(match out {
                None => t,
                Some(o) => o.add(&t),
            });
        }
        out.unwrap_or_default()
    };
    [un(0), un(1), un(2)]
}

fn cross<T: Ring>(a: &[T; 3], b: &[T; 3]) -> [T; 3] {
    [
        sub(&a[1].mul(&b[2]), &a[2].mul(&b[1])),
        sub(&a[2].mul(&b[0]), &a[0].mul(&b[2])),
        sub(&a[0].mul(&b[1]), &a[1].mul(&b[0])),
    ]
}
fn dot(a: &[L3; 3], b: &[L3; 3]) -> L3 {
    a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2]))
}

fn xs(c: &Curves, m0: Mode, m1: Mode) -> [L3; 3] {
    [0, 1, 2].map(|i| phi(m0, m1, &c.g[i], &c.c1[i], &c.c2[i]))
}
fn ds(c: &Curves, m0: Mode, m1: Mode) -> [L3; 3] {
    [0, 1, 2].map(|i| phi(m0, m1, &c.dg[i], &c.dc1[i], &c.dc2[i]))
}

fn face(cx: &Context, c: &Curves, m0: Mode, m1: Mode, second: bool) -> L3 {
    let x = xs(c, m0, m1);
    let d = ds(c, m0, m1);
    let v = field_p(cx, &x);
    let w =
        if second { cross(&c.c2.clone().map(|q| lift0(&q)), &d) } else { cross(&d, &c.c1.clone().map(|q| lift0(&q))) };
    dot(&v, &w)
}

/// checkTr: (D) (T) (U+) (U−) (S+) (S−) of a slice.
fn slice(cx: &Context, n0: &Node, n1: &Node, h: &Integer) -> [bool; 6] {
    let c = curves(n0, n1, h);
    let x = xs(&c, Mode::Free, Mode::Free);
    let d = ds(&c, Mode::Free, Mode::Free);
    let m = cross(&c.c1, &c.c2);
    let mm = m.map(|q| lift0(&q));
    let v = field_p(cx, &x);
    let dd = dot(&d, &mm);
    let d0 = dot(&v, &mm);
    // c = cn / cd with cn = 2^39, cd = h (c = 1 / (2 h_real), "h" mode of gen_g.py)
    let cn = Integer::from(1) << 39;
    let cd = h.clone();
    let wp = sub(&cst(cd).mul(&d0), &cst(Integer::from(&cx.s * &cx.kf) * cn).mul(&dd));
    [
        pos3(&dd),
        pos3(&wp),
        pos3(&face(cx, &c, Mode::Pos, Mode::Free, true)),
        pos3(&face(cx, &c, Mode::Neg, Mode::Free, true).neg()),
        pos3(&face(cx, &c, Mode::Free, Mode::Pos, false).neg()),
        pos3(&face(cx, &c, Mode::Free, Mode::Neg, false)),
    ]
}

// ------------------------------------------------------------------ passages (Pass)
type Rect = [Integer; 6];
fn rect_of(cx: &Context, n: &Node) -> Rect {
    [
        n.v["g"][cx.sj].clone(),
        n.v["g"][cx.sk].clone(),
        n.v["c1"][cx.sj].clone(),
        n.v["c1"][cx.sk].clone(),
        n.v["c2"][cx.sj].clone(),
        n.v["c2"][cx.sk].clone(),
    ]
}
fn rdet(r: &Rect) -> Integer {
    Integer::from(&r[2] * &r[5]) - Integer::from(&r[4] * &r[3])
}
fn outside(r: &Rect, p: &L3) -> bool {
    let dt = rdet(r);
    let b = cst(k81() * &dt * &dt);
    pos3(&sub(&cst(dt.clone()).mul(p), &b)) || pos3(&sub(&cst(dt).mul(p).neg(), &b))
}
fn excluded(cx: &Context, r: &Rect, c: &Curves) -> bool {
    let [sx, sy, f1x, f1y, f2x, f2y] = r;
    let x = phi(Mode::Free, Mode::Free, &c.g[cx.sj], &c.c1[cx.sj], &c.c2[cx.sj]);
    let y = phi(Mode::Free, Mode::Free, &c.g[cx.sk], &c.c1[cx.sk], &c.c2[cx.sk]);
    let xs_ = sub(&x, &cst(k81() * sx));
    let ys_ = sub(&y, &cst(k81() * sy));
    let ap = sub(&cst(f2y.clone()).mul(&xs_), &cst(f2x.clone()).mul(&ys_));
    let bp = sub(&cst(f1x.clone()).mul(&ys_), &cst(f1y.clone()).mul(&xs_));
    rdet(r) != 0 && (outside(r, &ap) || outside(r, &bp))
}
fn suffixes(p: &L3) -> L3 {
    let mut r: L3 = Vec::new();
    for a in p.iter().rev() {
        let h = r.first().cloned().unwrap_or_default();
        r.insert(0, a.add(&h));
    }
    r
}
/// passTr: 'V' (first or last slice correct), 'Z' (off the plane), 'R' (outside the rectangles), '0' (failure).
fn passage(cx: &Context, rects: &[Rect], first_: bool, last_: bool, n0: &Node, n1: &Node, h: &Integer) -> char {
    let c = curves(n0, n1, h);
    let z =
        sub(&phi(Mode::Free, Mode::Free, &c.g[cx.sec_i], &c.c1[cx.sec_i], &c.c2[cx.sec_i]), &cst(k81() * &cx.sec_n));
    let ok = |b: bool| if b { 'V' } else { '0' };
    if first_ {
        let t: L3 = z.get(1..).map(|s| s.to_vec()).unwrap_or_default();
        return ok(is_zero3(&vec![z.first().cloned().unwrap_or_default()]) && sign3(&t));
    }
    if last_ {
        let qq: L3 = suffixes(&z).get(1..).map(|s| s.to_vec()).unwrap_or_default().neg();
        let one_minus_s: L3 = vec![vec![vec![Integer::from(1)]], vec![vec![Integer::from(-1)]]];
        return ok(is_zero3(&sub(&z, &one_minus_s.mul(&qq))) && sign3(&qq));
    }
    if sign3(&z) {
        return 'Z';
    }
    if rects.iter().all(|r| excluded(cx, r, &c)) {
        'R'
    } else {
        '0'
    }
}

// ------------------------------------------------------------------ api command
pub fn call_json(d: &Value, rules: &Rules) -> Result<Value, String> {
    let (field_q, s) = read_field(&d["field"])?;
    let cert = &d["cert"];
    let m = Integer::from(rules.m);
    let den = Integer::from(&m << 40u32);
    let kf = Integer::from(&m << 121u32);
    let sec_i = cert["section"]["i"].as_u64().ok_or("unreadable section.i")? as usize;
    if sec_i > 2 {
        return Err("section.i > 2".into());
    }
    let sec_n = integer(&cert["section"]["c"], &den)?;
    let mut terms: [Vec<(Integer, usize, [usize; 3])>; 3] = Default::default();
    for (i, comp) in field_q.iter().enumerate() {
        for (e, c) in comp {
            let n = Rational::from(&s * c);
            if *n.denom() != 1 {
                return Err("S · c is not an integer".into());
            }
            terms[i].push((n.numer().clone(), 2 - e.iter().sum::<usize>(), *e));
        }
    }
    let (sj, sk) = match sec_i {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    let cx = Context { field: Field { terms }, kf, s, sec_i, sec_n, sj, sk };
    let names: Vec<String> = cert["names"]
        .as_array()
        .ok_or("unreadable names")?
        .iter()
        .map(|x| x.as_str().map(String::from).ok_or("unreadable name"))
        .collect::<Result<_, _>>()?;
    let h40 = Integer::from(1) << 40;
    let mut vertices: BTreeMap<String, (Vec<Node>, Integer)> = BTreeMap::new();
    for v in &names {
        let sv = &cert["vertices"][v];
        let mut nds = Vec::new();
        for n in sv["nodes"].as_array().ok_or(format!("unreadable nodes of {v}"))? {
            let mut map = BTreeMap::new();
            for k in KEYS {
                let a = n[k].as_array().filter(|a| a.len() == 3).ok_or(format!("unreadable {v}.{k}"))?;
                map.insert(k, [integer(&a[0], &den)?, integer(&a[1], &den)?, integer(&a[2], &den)?]);
            }
            nds.push(Node { v: map });
        }
        let hs: Vec<Integer> =
            sv["h"].as_array().ok_or("unreadable h")?.iter().map(|x| integer(x, &h40)).collect::<Result<_, _>>()?;
        if hs.is_empty() || hs.iter().any(|x| *x != hs[0]) {
            return Err(format!("{v}: non-constant step h"));
        }
        if nds.len() < 2 {
            return Err(format!("{v}: fewer than two nodes"));
        }
        vertices.insert(v.clone(), (nds, hs[0].clone()));
    }
    let input_ok = |n: &Node| n.v["g"][sec_i] == cx.sec_n && n.v["c1"][sec_i] == 0 && n.v["c2"][sec_i] == 0;
    for v in &names {
        let (n, _) = &vertices[v];
        if !input_ok(&n[0]) || !input_ok(n.last().unwrap()) {
            return Err(format!("{v}: entry rectangle outside the section"));
        }
    }
    let rects: Vec<Rect> = names.iter().map(|v| rect_of(&cx, &vertices[v].0[0])).collect();
    let choice: Vec<String> = match d.get("vertices").and_then(|x| x.as_array()) {
        Some(a) => a.iter().filter_map(|x| x.as_str().map(String::from)).collect(),
        None => names.clone(),
    };
    let mut tasks_ = Vec::new();
    for v in &choice {
        let (n, _) = vertices.get(v).ok_or(format!("unknown vertex {v}"))?;
        let nt = n.len() - 1;
        let (k0, k1) = match d.get("slices").and_then(|t| t.get(v)).and_then(|x| x.as_array()) {
            Some(a) => (a[0].as_u64().unwrap_or(0) as usize, (a[1].as_u64().unwrap_or(nt as u64) as usize).min(nt)),
            None => (0, nt),
        };
        for k in k0..k1 {
            tasks_.push((v.clone(), k));
        }
    }
    let res: Vec<(String, usize, [bool; 6], char)> = tasks_
        .par_iter()
        .map(|(v, k)| {
            let (n, h) = &vertices[v];
            let l = n.len() - 1;
            (
                v.clone(),
                *k,
                slice(&cx, &n[*k], &n[*k + 1], h),
                passage(&cx, &rects, *k == 0, *k == l - 1, &n[*k], &n[*k + 1], h),
            )
        })
        .collect();
    let mut par: BTreeMap<String, (String, String, usize)> = BTreeMap::new();
    let (mut ko_t, mut ko_p) = (Vec::new(), Vec::new());
    let mut stats: BTreeMap<char, usize> = BTreeMap::new();
    for (v, k, t, p) in &res {
        let e = par.entry(v.clone()).or_insert((String::new(), String::new(), *k));
        for b in t {
            e.0.push(if *b { '1' } else { '0' });
        }
        e.1.push(*p);
        if !t.iter().all(|b| *b) {
            ko_t.push(json!([v, k]));
        }
        if *p == '0' {
            ko_p.push(json!([v, k]));
        }
        *stats.entry(*p).or_default() += 1;
    }
    Ok(json!({
        "vertices": par.iter().map(|(v, (t, p, k0))| (v.clone(), json!({"k0": k0, "slices": t, "passages": p}))).collect::<serde_json::Map<_, _>>(),
        "failing_slices_ko": ko_t, "failing_passages": ko_p,
        "passage_stats": stats.iter().map(|(c, n)| (c.to_string(), json!(n))).collect::<serde_json::Map<_, _>>(),
        "n": res.len(),
    }))
}
