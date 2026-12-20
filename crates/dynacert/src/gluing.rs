//! Heterogeneous certified Morse graph: gluing of zone certificates (THEORIE-RZ,
//! part II, theorems MZ-1, MZ-2 and junction lemmas MZ-R1 to MZ-R3).
//!
//! The zones (nodes) carry certificates of different kinds, already judged by their modules: local wall
//! (`degenerate`), Poincaré return (`flow`, `return_`), Dulac (`dulac`), isolating block… This module redoes none of these
//! computations. It does three things:
//! 1. the graph of non-excluded passages between zones: strongly connected components (`analysis::components`); a
//!    component is trivial if it is a single zone without a loop; the total of the bounds is returned only if every
//!    component is trivial (MZ-2);
//! 2. the junctions, checked exactly:
//!    - "section"     (MZ-R1): zero counters of the same displacement on pieces of the same section;
//!                      exact covering, non-zero and matching signs at the junctions;
//!    - "polygon"    (MZ-R2): simple polygon without contact (det(edge, V) of constant sign, exact Bernstein); it
//!                      excludes passages in one direction and no periodic orbit crosses it;
//!    - "confinement" (MZ-R3): j0 ≤ r_min e^{−2πC} and r_max e^{2πC} ≤ j1 (π and exp from `degenerate`);
//! 3. a report: components, total or "out of scope", hypotheses taken from the calling module (not checked here).
//! Written on 2026-12-20. Statements: AI-written proof, not yet reviewed.
use crate::bernstein::Prepare;
use crate::poly::{BoxDomain, Poly};
use crate::verdict::{positive, Issue};
use rug::Rational;
use serde_json::{json, Value};
use std::cmp::Ordering;

#[derive(Clone, Debug)]
pub struct Zone {
    pub name: String,
    pub kind: String,
    /// certified bound on the number of periodic orbits **contained** in the zone; None = unknown
    pub bound: Option<u64>,
}

#[derive(Debug)]
pub struct Component {
    pub zones: Vec<usize>,
    pub trivial: bool,
}

/// Strongly connected components of the graph of non-excluded passages (arcs (i, j), loops allowed).
pub fn components(n: usize, arcs: &[(usize, usize)]) -> Vec<Component> {
    let mut a = vec![vec![0usize; n]; n];
    for &(i, j) in arcs {
        a[i][j] += 1;
    }
    crate::analysis::components(&a)
        .into_iter()
        .map(|c| {
            let trivial = c.len() == 1 && a[c[0]][c[0]] == 0;
            Component { zones: c, trivial }
        })
        .collect()
}

/// MZ-2: total = Σ bounds if every component is trivial and every bound is known.
pub fn total(zones: &[Zone], comps: &[Component]) -> Option<u64> {
    if comps.iter().all(|c| c.trivial) && zones.iter().all(|z| z.bound.is_some()) {
        Some(zones.iter().map(|z| z.bound.unwrap()).sum())
    } else {
        None
    }
}

// ---------- MZ-R1: section ----------

#[derive(Clone, Debug)]
pub struct Segment {
    pub lo: Rational,
    pub hi: Rational,
    pub count: u64,
    /// certified sign of the displacement at the ends (+1, −1; 0 = not certified)
    pub sign_lo: i8,
    pub sign_hi: i8,
}

/// Returns Ok(total) if the segments cover [a, b] exactly, end to end, with non-zero signs that agree at the
/// junctions (so no zero of the displacement is counted twice or missed there).
pub fn section_junction(segments: &[Segment], a: &Rational, b: &Rational) -> Result<u64, String> {
    let mut s = segments.to_vec();
    s.sort_by(|x, y| x.lo.cmp(&y.lo));
    if s.is_empty() || s[0].lo != *a || s.last().unwrap().hi != *b {
        return Err("the segments do not cover [a, b] exactly".into());
    }
    for w in s.windows(2) {
        if w[0].hi != w[1].lo {
            return Err(format!("gap or overlap at {} / {}", w[0].hi, w[1].lo));
        }
        if w[0].sign_hi == 0 || w[1].sign_lo == 0 {
            return Err(format!("sign not certified at junction {}", w[0].hi));
        }
        if w[0].sign_hi != w[1].sign_lo {
            return Err(format!("conflicting signs at junction {}: inconsistent certificates", w[0].hi));
        }
    }
    if s.iter().any(|x| x.lo >= x.hi) {
        return Err("empty or reversed segment".into());
    }
    Ok(s.iter().map(|x| x.count).sum())
}

// ---------- MZ-R2: polygon without contact ----------

/// Sparse polynomial in (x, y): list of ((i, j), coefficient).
pub type Sparse2 = Vec<((usize, usize), Rational)>;

fn u_mul(a: &[Rational], b: &[Rational]) -> Vec<Rational> {
    let mut c = vec![Rational::new(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            c[i + j] += Rational::from(x * y);
        }
    }
    c
}
fn u_add(a: &mut Vec<Rational>, b: &[Rational], f: &Rational) {
    if a.len() < b.len() {
        a.resize(b.len(), Rational::new());
    }
    for (i, y) in b.iter().enumerate() {
        a[i] += Rational::from(y * f);
    }
}
fn u_pow(a: &[Rational], k: usize) -> Vec<Rational> {
    let mut r = vec![Rational::from(1)];
    for _ in 0..k {
        r = u_mul(&r, a);
    }
    r
}

/// p(γ(t)) in t, γ(t) = (x0 + t ex, y0 + t ey), exact coefficients.
fn on_edge(p: &Sparse2, x0: &Rational, y0: &Rational, ex: &Rational, ey: &Rational) -> Vec<Rational> {
    let lx = [x0.clone(), ex.clone()];
    let ly = [y0.clone(), ey.clone()];
    let mut s = vec![Rational::new()];
    for ((i, j), c) in p {
        u_add(&mut s, &u_mul(&u_pow(&lx, *i), &u_pow(&ly, *j)), c);
    }
    s
}

fn orient(a: &(Rational, Rational), b: &(Rational, Rational), c: &(Rational, Rational)) -> Ordering {
    let v = Rational::from(&b.0 - &a.0) * Rational::from(&c.1 - &a.1)
        - Rational::from(&b.1 - &a.1) * Rational::from(&c.0 - &a.0);
    v.cmp0()
}
fn on_segment(a: &(Rational, Rational), b: &(Rational, Rational), c: &(Rational, Rational)) -> bool {
    let (x0, x1) = if a.0 <= b.0 { (&a.0, &b.0) } else { (&b.0, &a.0) };
    let (y0, y1) = if a.1 <= b.1 { (&a.1, &b.1) } else { (&b.1, &a.1) };
    *x0 <= c.0 && c.0 <= *x1 && *y0 <= c.1 && c.1 <= *y1
}
fn intersect(
    p1: &(Rational, Rational),
    p2: &(Rational, Rational),
    q1: &(Rational, Rational),
    q2: &(Rational, Rational),
) -> bool {
    let (d1, d2, d3, d4) = (orient(q1, q2, p1), orient(q1, q2, p2), orient(p1, p2, q1), orient(p1, p2, q2));
    if d1 != d2
        && d3 != d4
        && d1 != Ordering::Equal
        && d2 != Ordering::Equal
        && d3 != Ordering::Equal
        && d4 != Ordering::Equal
    {
        return true;
    }
    (d1 == Ordering::Equal && on_segment(q1, q2, p1))
        || (d2 == Ordering::Equal && on_segment(q1, q2, p2))
        || (d3 == Ordering::Equal && on_segment(p1, p2, q1))
        || (d4 == Ordering::Equal && on_segment(p1, p2, q2))
}

/// Simple polygon (non-adjacent edges disjoint, adjacent edges not folded back), at least 3 vertices.
pub fn simple_polygon(s: &[(Rational, Rational)]) -> bool {
    let n = s.len();
    if n < 3 {
        return false;
    }
    for i in 0..n {
        let (a, b) = (&s[i], &s[(i + 1) % n]);
        if a == b {
            return false;
        }
        // next edge not folded back onto this one
        let c = &s[(i + 2) % n];
        if orient(a, b, c) == Ordering::Equal && !(on_segment(a, c, b)) {
            return false;
        }
        for j in i + 1..n {
            if j == i || (j + 1) % n == i || (i + 1) % n == j {
                continue;
            }
            if intersect(a, b, &s[j], &s[(j + 1) % n]) {
                return false;
            }
        }
    }
    true
}

#[derive(Debug, PartialEq)]
pub enum Sense {
    Entering,
    Exiting,
}

/// MZ-R2: the field V = (P, Q) crosses the simple polygon in one direction only, vertices included.
/// For each edge e from a to b, f(t) = det(e, V(a + t e)) = e_x Q − e_y P must keep a strict sign on [0, 1]
/// (exact Bernstein judge). Polygon traversed counter-clockwise (area > 0): f > 0 everywhere ⇔ entering.
pub fn transverse_polygon(
    p: &Sparse2,
    q: &Sparse2,
    s: &[(Rational, Rational)],
    depth: usize,
    exact_depth: usize,
) -> Result<Sense, String> {
    if !simple_polygon(s) {
        return Err("polygon not simple".into());
    }
    let n = s.len();
    let mut aire = Rational::new();
    for i in 0..n {
        let (a, b) = (&s[i], &s[(i + 1) % n]);
        aire += Rational::from(&a.0 * &b.1) - Rational::from(&b.0 * &a.1);
    }
    let direct = aire.cmp0() == Ordering::Greater;
    let mut sign: Option<bool> = None;
    for i in 0..n {
        let (a, b) = (&s[i], &s[(i + 1) % n]);
        let (ex, ey) = (Rational::from(&b.0 - &a.0), Rational::from(&b.1 - &a.1));
        let mut f = vec![Rational::new()];
        u_add(&mut f, &on_edge(q, &a.0, &a.1, &ex, &ey), &ex);
        u_add(&mut f, &on_edge(p, &a.0, &a.1, &ex, &ey), &Rational::from(-&ey));
        let poly = Poly { deg: vec![f.len() - 1], c: f.clone() };
        let negp = Poly { deg: vec![f.len() - 1], c: f.iter().map(|x| Rational::from(-x)).collect() };
        let b01: BoxDomain = vec![(Rational::new(), Rational::from(1))];
        // one variable: direct exact judge (with intervals only, a contact edge would be subdivided down to
        // the maximum depth without ever concluding; exact arithmetic returns "false" at the first vertex with the wrong sign)
        let _ = exact_depth;
        let ok = |pp: &Poly<Rational>| positive(&Prepare::<Rational>::new(pp), &b01, depth).outcome == Issue::Proved;
        let s_arete = if ok(&poly) {
            true
        } else if ok(&negp) {
            false
        } else {
            return Err(format!("edge {i}: field contact (sign of det(e, V) not constant or not proved)"));
        };
        if sign.is_some_and(|x| x != s_arete) {
            return Err(format!("edge {i}: crossing direction differs from the previous edges"));
        }
        sign = Some(s_arete);
    }
    let left = sign.unwrap();
    Ok(if left == direct { Sense::Entering } else { Sense::Exiting })
}

// ---------- MZ-R3: confinement ----------

/// Exact check of j0 ≤ r_min · e^{−2πC} and r_max · e^{2πC} ≤ j1 (C ≥ 0).
pub fn confinement_junction(
    c: &Rational,
    r_min: &Rational,
    r_max: &Rational,
    j0: &Rational,
    j1: &Rational,
) -> Result<(), String> {
    if c.cmp0() == Ordering::Less {
        return Err("C ≥ 0 expected".into());
    }
    let (pi, err) = crate::degenerate::rational_pi();
    let x = Rational::from(2) * Rational::from(&pi + &err) * c;
    let e = crate::degenerate::exp_upper(&x); // e ≥ e^{2πC}
    let low = Rational::from(r_min / &e); // ≤ r_min e^{−2πC}
    let high = Rational::from(r_max * &e); // ≥ r_max e^{2πC}
    if *j0 > low {
        return Err(format!("j0 = {j0} exceeds r_min·e^(−2πC) ≥ {}", low.to_f64()));
    }
    if high > *j1 {
        return Err(format!("r_max·e^(2πC) ≤ {} exceeds j1 = {j1}", high.to_f64()));
    }
    Ok(())
}

// ---------- JSON input (command "gluing") ----------

fn q(v: &Value) -> Result<Rational, String> {
    crate::api::q(v)
}
fn sparse2(v: &Value) -> Result<Sparse2, String> {
    v.as_array()
        .ok_or("polynomial in (x, y) expected")?
        .iter()
        .map(|t| {
            let e = t[0].as_array().ok_or("exponents")?;
            Ok(((e[0].as_u64().ok_or("exponent")? as usize, e[1].as_u64().ok_or("exponent")? as usize), q(&t[1])?))
        })
        .collect()
}
fn sign(v: &Value) -> i8 {
    v.as_i64().map_or(0, |x| x.signum() as i8)
}

pub fn call_json(d: &Value, depth: usize, exact_depth: usize) -> Result<Value, String> {
    let zones: Vec<Zone> = d["zones"]
        .as_array()
        .ok_or("zones absent")?
        .iter()
        .map(|z| Zone {
            name: z["name"].as_str().unwrap_or("?").to_string(),
            kind: z["kind"].as_str().unwrap_or("?").to_string(),
            bound: z["bound"].as_u64(),
        })
        .collect();
    let n = zones.len();
    let arcs: Vec<(usize, usize)> = d["arcs"].as_array().map_or(Ok(vec![]), |a| {
        a.iter()
            .map(|x| {
                let (i, j) = (x[0].as_u64().ok_or("arc")? as usize, x[1].as_u64().ok_or("arc")? as usize);
                if i >= n || j >= n {
                    Err("arc out of range".to_string())
                } else {
                    Ok((i, j))
                }
            })
            .collect::<Result<Vec<_>, String>>()
    })?;
    let comps = components(n, &arcs);
    let tot = total(&zones, &comps);
    let mut junctions = vec![];
    for r in d["junctions"].as_array().map_or(&vec![], |a| a) {
        let kind = r["kind"].as_str().unwrap_or("?");
        let res: Result<Value, String> = match kind {
            "section" => (|| {
                let segments: Vec<Segment> = r["segments"]
                    .as_array()
                    .ok_or("segments")?
                    .iter()
                    .map(|s| {
                        Ok(Segment {
                            lo: q(&s["lo"])?,
                            hi: q(&s["hi"])?,
                            count: s["count"].as_u64().ok_or("count")?,
                            sign_lo: sign(&s["sign_lo"]),
                            sign_hi: sign(&s["sign_hi"]),
                        })
                    })
                    .collect::<Result<_, String>>()?;
                let c = r["covers"].as_array().ok_or("covers")?;
                section_junction(&segments, &q(&c[0])?, &q(&c[1])?).map(|t| json!({"total_count": t}))
            })(),
            "polygon" => (|| {
                let p = sparse2(&r["field"]["P"])?;
                let qq = sparse2(&r["field"]["Q"])?;
                let s: Vec<(Rational, Rational)> = r["vertices"]
                    .as_array()
                    .ok_or("vertices")?
                    .iter()
                    .map(|v| Ok((q(&v[0])?, q(&v[1])?)))
                    .collect::<Result<_, String>>()?;
                transverse_polygon(&p, &qq, &s, depth, exact_depth)
                    .map(|x| json!({"direction": if x == Sense::Entering { "entering" } else { "exiting" }}))
            })(),
            "confinement" => (|| {
                let seg = r["segment"].as_array().ok_or("segment")?;
                confinement_junction(&q(&r["c"])?, &q(&r["r_min"])?, &q(&r["r_max"])?, &q(&seg[0])?, &q(&seg[1])?)
                    .map(|_| json!({}))
            })(),
            s => Err(format!("unknown junction \"{s}\"")),
        };
        junctions.push(match res {
            Ok(mut v) => {
                v["kind"] = json!(kind);
                v["outcome"] = json!("proved");
                v
            }
            Err(e) => json!({"kind": kind, "outcome": "refusal", "reason": e}),
        });
    }
    let junctions_ok = junctions.iter().all(|r| r["outcome"] == "proved");
    Ok(json!({
        "components": comps.iter().map(|c| json!({"zones": c.zones.iter().map(|&i| zones[i].name.clone()).collect::<Vec<_>>(), "trivial": c.trivial})).collect::<Vec<_>>(),
        "total": if junctions_ok { tot } else { None },
        "out_of_scope": comps.iter().filter(|c| !c.trivial).map(|c| c.zones.iter().map(|&i| zones[i].name.clone()).collect::<Vec<_>>())
            .chain(zones.iter().filter(|z| z.bound.is_none()).map(|z| vec![z.name.clone()])).collect::<Vec<_>>(),
        "junctions": junctions,
        "caller_hypotheses": ["(H-U) no full orbit in the transit (certificate of the calling module)",
                                "each zone bound counts the periodic orbits contained in the zone (attribution lemma)",
                                "every missing arc is excluded by a certificate (theorem M, polygon MZ-R2, …)"],
        "statement": "THEORIE-RZ, MZ-2: every periodic orbit of Z lies in a zone of a trivial component; total = Σ bounds",
    }))
}
