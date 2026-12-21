//! Separatrix loop of a planar saddle and the barrier lemma EX-B (THEORIE-EX §4, research notes exclusion-cycles).
//!
//! Data: a planar polynomial field with parameters q in a box Q, a line H = {a·(z − p0) = 0} with a direction v
//! along it, the half-lines H⁺ = {p0 + s v : s > 0} and R⁻ = {p0 − s v : s ≥ 0}, and an approximate saddle.
//! Certified, for every q ∈ Q at once (q is carried as a state with zero derivative):
//! 1. **Block.** In eigen-coordinates z = c0 + E w of the nominal saddle, B = [−δ, δ]² with the cone condition
//!    sym(M·E⁻¹ DF E) positive definite (M = diag(1, −1)) on every cell of B × Q, the faces u = ±δ leaving
//!    (±G_u > 0) and the faces s = ±δ entering (±G_s < 0). Then B holds a unique equilibrium p(q), a saddle (index −1):
//!    degree of the field on ∂B is −1, and two equilibria would contradict the growth of Q(Δ) = Δu² − Δs² (the mean
//!    of positive definite matrices along a segment is positive definite). Along its unstable branch Q(z − p) > 0
//!    grows, so Δu keeps one sign and the branch leaves B through the face u = σ_u δ (the s faces enter); backward,
//!    the stable branch leaves B through s = σ_s δ.
//! 2. **Arcs.** The whole exit face is integrated forward (`flow::integrate_` to get below H, then
//!    `flow::first_return`) up to its first crossing of H⁺, at x_u; the entry face backward up to its first crossing
//!    of H⁺, at x_s. Tubes before `first_return` must not meet H⁺; the tubes of `first_return` that meet H⁺ have
//!    a·F > 0, so the certified crossing is the first contact of the arc with H⁺. a·F > 0 on the gap between x_u and
//!    x_s. K = unstable arc ∪ gap ∪ stable arc is a Jordan curve through p (the two arcs are distinct orbits, or two
//!    disjoint pieces of one homoclinic orbit, and they meet H⁺ only at their ends).
//! 3. **Winding.** Every box of K that meets R⁻ has a·F of one sign; along each run of such boxes g = a·(z − p0) is
//!    monotone, and the run crosses R⁻ once exactly when g changes sign between the boxes around it. The signed
//!    count must be ±1: p0 lies inside K.
//!
//! Conclusion (lemma EX-B): under (A0) — the only equilibrium of positive index is p0, of index +1, the others have
//! index −1; not checked here — every periodic orbit lies inside K, so none meets {p0 + s v : s > s_max}, where
//! s_max bounds the gap. That is (A4) of UF-A with b = 0 beyond s_max (THEORIE-UNIFORME §6).
//! Written on 2026-12-20; not yet reviewed.

use crate::arith::{Iv, Num};
use crate::flow::section::problem_field;
use crate::flow::{self, eval_serie, Field, Hyperplane, Issue, Set, SparseField};
use rug::Rational;
use serde_json::{json, Value};

/// Fixed rules of the module (one value, one reason).
#[derive(Clone, Debug)]
pub struct Rules {
    /// half-widths δ of the block tried, largest first (a large block shortens the arcs, a small one passes the cone
    /// test more easily)
    pub deltas: Vec<f64>,
    /// cells per side of the block for the cone test and per face for the face test
    pub pieces: usize,
    /// longest time of flight of an arc (search and proof)
    pub tmax: f64,
    /// Newton iterations for the nominal saddle (quadratic convergence)
    pub newton: usize,
    /// distance from the saddle of the floating-point start of a branch (search only)
    pub offset: f64,
}
impl Rules {
    pub fn standard() -> Self {
        Rules { deltas: (4..=10).map(|k| 0.5f64.powi(k)).collect(), pieces: 16, tmax: 100.0, newton: 50, offset: 1e-7 }
    }
    fn json(&self) -> Value {
        json!({"deltas": self.deltas, "pieces": self.pieces, "tmax": self.tmax, "newton": self.newton, "offset": self.offset})
    }
}

fn pt(x: f64) -> Iv {
    Iv::point(x)
}

/// a / d for an interval d that does not contain 0
fn div(a: &Iv, d: &Iv) -> Option<Iv> {
    if d.lo > 0.0 {
        Some(a.div_pos(d))
    } else if d.hi < 0.0 {
        Some(a.div_pos(&d.neg()).neg())
    } else {
        None
    }
}

/// The line, its direction and the parameter count.
struct Line {
    a: [f64; 2],
    p0: [f64; 2],
    v: [f64; 2],
    m: usize,
}
impl Line {
    fn g(&self, z: &[Iv]) -> Iv {
        pt(self.a[0]).mul(&z[0].sub(&pt(self.p0[0]))).add(&pt(self.a[1]).mul(&z[1].sub(&pt(self.p0[1]))))
    }
    fn s(&self, z: &[Iv]) -> Iv {
        pt(self.v[0]).mul(&z[0].sub(&pt(self.p0[0]))).add(&pt(self.v[1]).mul(&z[1].sub(&pt(self.p0[1]))))
    }
    fn af(&self, c: &Field, z: &[Iv]) -> Option<Iv> {
        let f = c.value(z)?;
        Some(pt(self.a[0]).mul(&f[0]).add(&pt(self.a[1]).mul(&f[1])))
    }
    fn gf(&self, z: &[f64]) -> f64 {
        self.a[0] * (z[0] - self.p0[0]) + self.a[1] * (z[1] - self.p0[1])
    }
    fn sf(&self, z: &[f64]) -> f64 {
        self.v[0] * (z[0] - self.p0[0]) + self.v[1] * (z[1] - self.p0[1])
    }
    /// the hyperplane of the line in the extended space (state, parameters), normal ±a
    fn plane(&self, sign: f64) -> Hyperplane {
        let mut a = vec![sign * self.a[0], sign * self.a[1]];
        let mut p0 = self.p0.to_vec();
        a.resize(2 + self.m, 0.0);
        p0.resize(2 + self.m, 0.0);
        Hyperplane { a, p0 }
    }
    /// the box meets H⁺ (closed at p0)
    fn meets_plus(&self, z: &[Iv]) -> bool {
        let g = self.g(z);
        g.lo <= 0.0 && g.hi >= 0.0 && self.s(z).hi >= 0.0
    }
    /// the box meets R⁻
    fn meets_minus(&self, z: &[Iv]) -> bool {
        let g = self.g(z);
        g.lo <= 0.0 && g.hi >= 0.0 && self.s(z).lo <= 0.0
    }
}

/// The field with every coefficient negated (backward time), from the problem's JSON.
fn negated(problem: &Value) -> Value {
    let mut p = problem.clone();
    let key = if p.get("field").is_some() { "field" } else { "champ" };
    if let Some(comps) = p[key].as_array_mut() {
        for comp in comps {
            if let Some(mons) = comp.as_array_mut() {
                for t in mons {
                    if let Some(c) = t[2].as_str() {
                        let n = match c.strip_prefix('-') {
                            Some(r) => r.to_string(),
                            None => format!("-{c}"),
                        };
                        t[2] = json!(n);
                    }
                }
            }
        }
    }
    p
}

fn mid_value(c: &Field, z: &[f64]) -> Vec<f64> {
    let b: Vec<Iv> = z.iter().map(|x| pt(*x)).collect();
    c.value(&b).map(|f| f.iter().map(|x| x.mid()).collect()).unwrap_or_else(|| vec![f64::NAN; z.len()])
}

fn mid_jacobian(c: &Field, z: &[f64]) -> Vec<Vec<f64>> {
    let b: Vec<Iv> = z.iter().map(|x| pt(*x)).collect();
    c.jacobian(&b).map(|j| j.iter().map(|r| r.iter().map(|x| x.mid()).collect()).collect()).unwrap_or_default()
}

/// Floating-point orbit (search layer): times and points, until tmax or an overflow.
fn orbit(sys: &SparseField<f64>, u0: &[f64], tmax: f64) -> Vec<(f64, Vec<f64>)> {
    let r = crate::orbits::Rules::standard();
    let mut out = vec![(0.0, u0.to_vec())];
    let mut u = u0.to_vec();
    let mut t = 0.0;
    while t < tmax && u.iter().all(|x| x.is_finite() && x.abs() < 1e6) {
        let (c, h) = crate::orbits::step_system(sys, &u, 2, &r);
        u = c.iter().map(|s| eval_serie(s, h)).collect();
        t += h;
        out.push((t, u.clone()));
    }
    out
}

/// Search: does the floating-point branch from u0 reach H⁺ crossing with sign·a·F > 0 before any other contact with
/// H⁺? Returns (pre-integration time, time of the hit).
fn branch_search(
    c: &Field,
    sys: &SparseField<f64>,
    u0: &[f64],
    line: &Line,
    sign: f64,
    tmax: f64,
) -> Option<(f64, f64)> {
    let o = orbit(sys, u0, tmax);
    let mut prev_contact: Option<usize> = None;
    for k in 1..o.len() {
        let (g0, g1) = (line.gf(&o[k - 1].1), line.gf(&o[k].1));
        if g0 == 0.0 || g0.signum() == g1.signum() {
            continue;
        }
        let th = g0 / (g0 - g1);
        let zc: Vec<f64> = (0..2).map(|i| o[k - 1].1[i] + th * (o[k].1[i] - o[k - 1].1[i])).collect();
        if line.sf(&zc) <= 0.0 {
            prev_contact = Some(k);
            continue;
        }
        let f = mid_value(c, &o[k].1);
        if sign * (line.a[0] * f[0] + line.a[1] * f[1]) <= 0.0 {
            return None;
        }
        // pre-integration: to the point of the last stretch where sign·g is lowest (well before H)
        let t_pre = match prev_contact {
            None => 0.0,
            Some(j) => {
                let best = (j..k).min_by(|&x, &y| (sign * line.gf(&o[x].1)).total_cmp(&(sign * line.gf(&o[y].1))))?;
                o[best].0
            }
        };
        return Some((t_pre, o[k].0));
    }
    None
}

/// The block test (module comment, step 1).
fn block_ok(c: &Field, c0: &[f64; 2], e: &[[f64; 2]; 2], q: &[Iv], delta: f64, pieces: usize) -> Option<bool> {
    let det = pt(e[0][0]).mul(&pt(e[1][1])).sub(&pt(e[0][1]).mul(&pt(e[1][0])));
    let inv = [
        [div(&pt(e[1][1]), &det)?, div(&pt(e[0][1]).neg(), &det)?],
        [div(&pt(e[1][0]).neg(), &det)?, div(&pt(e[0][0]), &det)?],
    ];
    let z = |w: &[Iv; 2]| -> Vec<Iv> {
        let mut out: Vec<Iv> =
            (0..2).map(|i| pt(c0[i]).add(&pt(e[i][0]).mul(&w[0])).add(&pt(e[i][1]).mul(&w[1]))).collect();
        out.extend_from_slice(q);
        out
    };
    let g = |w: &[Iv; 2]| -> Option<[Iv; 2]> {
        let f = c.value(&z(w))?;
        Some([inv[0][0].mul(&f[0]).add(&inv[0][1].mul(&f[1])), inv[1][0].mul(&f[0]).add(&inv[1][1].mul(&f[1]))])
    };
    let cell = |k: usize| -> Iv {
        let w = 2.0 * delta / pieces as f64;
        let hi = if k + 1 == pieces { delta } else { -delta + w * (k + 1) as f64 };
        Iv { lo: -delta + w * k as f64, hi }
    };
    let d = pt(delta);
    for k in 0..pieces {
        for sgn in [1.0, -1.0] {
            // u faces leave, s faces enter
            let gu = g(&[d.mul(&pt(sgn)), cell(k)])?;
            if !(pt(sgn).mul(&gu[0]).lo > 0.0) {
                return Some(false);
            }
            let gs = g(&[cell(k), d.mul(&pt(sgn))])?;
            if !(pt(sgn).mul(&gs[1]).hi < 0.0) {
                return Some(false);
            }
        }
    }
    for i in 0..pieces {
        for j in 0..pieces {
            let jac = c.jacobian(&z(&[cell(i), cell(j)]))?;
            // A = E⁻¹ J E (state block)
            let je: Vec<Vec<Iv>> = (0..2)
                .map(|r| (0..2).map(|k| jac[r][0].mul(&pt(e[0][k])).add(&jac[r][1].mul(&pt(e[1][k])))).collect())
                .collect();
            let a: Vec<Vec<Iv>> = (0..2)
                .map(|r| (0..2).map(|k| inv[r][0].mul(&je[0][k]).add(&inv[r][1].mul(&je[1][k]))).collect())
                .collect();
            let s11 = a[0][0];
            let s22 = a[1][1].neg();
            let s12 = a[0][1].sub(&a[1][0]).mul(&pt(0.5));
            if !(s11.lo > 0.0 && s22.lo > 0.0 && s11.mul(&s22).sub(&s12.mul(&s12)).lo > 0.0) {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// Hull of a list of boxes.
fn hull(bs: &[Vec<Iv>]) -> Vec<Iv> {
    let mut h = bs[0].clone();
    for b in &bs[1..] {
        for (x, y) in h.iter_mut().zip(b) {
            *x = x.hull(y);
        }
    }
    h
}

/// Proof of one arc (module comment, step 2): tubes in the integration's time order and the crossing box.
fn arc(c: &Field, x0: &Set, line: &Line, sign: f64, t_pre: f64, tmax: f64) -> Result<(Vec<Vec<Iv>>, Vec<Iv>), String> {
    let mut tubes = vec![];
    let mut set = x0.clone();
    if t_pre > 0.0 {
        let e = match flow::integrate_(c, x0, &pt(t_pre), false) {
            Issue::Proved(e) => e,
            Issue::NotConcluded(s) => return Err(format!("arc, first stretch: {s}")),
        };
        for (t, _) in &e.tubes {
            if line.meets_plus(t) {
                return Err("arc, first stretch: a tube meets the half-line H+".into());
            }
            tubes.push(t.clone());
        }
        set = e.end_;
    }
    let start = match &set {
        Set::BoxDomain(b) => b.clone(),
        Set::Doubleton { center, b, r } => (0..center.len())
            .map(|i| b[i].iter().zip(r).fold(center[i], |s, (bij, rj)| s.add(&pt(*bij).mul(rj))))
            .collect(),
    };
    if !(pt(sign).mul(&line.g(&start)).hi < 0.0) {
        return Err("arc: the set is not strictly before the line when the return starts".into());
    }
    let (e, _) = match flow::first_return(c, &set, &line.plane(sign), &pt(tmax)) {
        Issue::Proved(r) => r,
        Issue::NotConcluded(s) => return Err(format!("arc, return to the line: {s}")),
    };
    for (t, _) in &e.tubes {
        if line.meets_plus(t) {
            let af = line.af(c, t).ok_or("arc: field undefined on a tube")?;
            if !(line.s(t).lo > 0.0 && pt(sign).mul(&af).lo > 0.0) {
                return Err("arc: a tube touches H+ without a transverse crossing".into());
            }
        }
        tubes.push(t.clone());
    }
    let x = match e.end_ {
        Set::BoxDomain(b) => b,
        _ => return Err("arc: crossing box expected".into()),
    };
    if !(line.s(&x).lo > 0.0) {
        return Err("arc: the crossing is not on H+".into());
    }
    Ok((tubes, x))
}

/// Signed number of crossings of R⁻ by the closed chain of boxes K (module comment, step 3), with the forward field.
fn winding(c: &Field, line: &Line, k: &[Vec<Iv>]) -> Result<i64, String> {
    let n = k.len();
    let sign_g = |b: &Vec<Iv>| -> Result<f64, String> {
        let g = line.g(b);
        if g.lo > 0.0 {
            Ok(1.0)
        } else if g.hi < 0.0 {
            Ok(-1.0)
        } else {
            Err("winding: a box next to a run meets the line".into())
        }
    };
    // start the scan at a box that does not meet R⁻
    let first = (0..n).find(|&i| !line.meets_minus(&k[i])).ok_or("winding: every box meets R-")?;
    let mut total = 0i64;
    let mut i = 0;
    while i < n {
        let idx = (first + i) % n;
        if !line.meets_minus(&k[idx]) {
            i += 1;
            continue;
        }
        let before = &k[(first + i - 1) % n];
        let mut sgn = 0.0;
        while i < n && line.meets_minus(&k[(first + i) % n]) {
            let b = &k[(first + i) % n];
            if !(line.s(b).hi < 0.0) {
                return Err("winding: a box meets the line on both sides of p0".into());
            }
            let af = line.af(c, b).ok_or("winding: field undefined on a box")?;
            let s = if af.lo > 0.0 {
                1.0
            } else if af.hi < 0.0 {
                -1.0
            } else {
                return Err("winding: a box on R- is not transverse".into());
            };
            if sgn != 0.0 && s != sgn {
                return Err("winding: transversality changes sign along a run".into());
            }
            sgn = s;
            i += 1;
        }
        let after = &k[(first + i) % n];
        let (gb, ga) = (sign_g(before)?, sign_g(after)?);
        if gb != ga {
            if ga != sgn {
                return Err("winding: a crossing against the field".into());
            }
            total += sgn as i64;
        }
    }
    Ok(total)
}

fn read_q(v: &Value) -> Result<Rational, String> {
    let s = v.as_str().ok_or("rational \"p/q\" expected")?;
    s.parse::<Rational>().map_err(|e| format!("unreadable rational {s}: {e}"))
}

fn read2(v: &Value, what: &str) -> Result<[f64; 2], String> {
    let a = v.as_array().filter(|a| a.len() == 2).ok_or(format!("{what}: two numbers expected"))?;
    let x = |u: &Value| u.as_f64().ok_or(format!("{what}: number expected"));
    Ok([x(&a[0])?, x(&a[1])?])
}

/// JSON entry: {"problem": problem/1 (n = 2), "box"?: parameter sub-box, "saddle": [x, y] (approximate),
/// "line": {"p0": [x, y], "a": [a1, a2], "v": [v1, v2]}}. p0 must be the equilibrium of index +1 of (A0).
pub fn call_json(d: &Value) -> Result<Value, String> {
    let t0 = std::time::Instant::now();
    let r = Rules::standard();
    let problem = &d["problem"];
    let (c, m, pbox) = problem_field(problem)?;
    if c.n != 2 + m {
        return Err("separatrix: planar problems only (n = 2)".into());
    }
    let (cb, _, _) = problem_field(&negated(problem))?;
    let qr: Vec<(Rational, Rational)> = match d.get("box") {
        None | Some(Value::Null) => pbox.clone(),
        Some(b) => {
            let l = b.as_array().ok_or("box: list of intervals expected")?;
            if l.len() != m {
                return Err("box: one interval per parameter".into());
            }
            let mut out = vec![];
            for (iv, (lo, hi)) in l.iter().zip(&pbox) {
                let (a, b) = (read_q(&iv[0])?, read_q(&iv[1])?);
                if a < *lo || b > *hi || a > b {
                    return Err("box: outside the problem's parameter box".into());
                }
                out.push((a, b));
            }
            out
        }
    };
    let q: Vec<Iv> = qr.iter().map(|(a, b)| Iv { lo: Iv::from_q(a).lo, hi: Iv::from_q(b).hi }).collect();
    let qmid: Vec<f64> = q.iter().map(|x| x.mid()).collect();
    let l = &d["line"];
    let line = Line { a: read2(&l["a"], "line.a")?, p0: read2(&l["p0"], "line.p0")?, v: read2(&l["v"], "line.v")?, m };
    // exact checks: v is a unit vector along the line (a·v = 0, |v| = 1, a ≠ 0), so s is the abscissa on H
    let ex = |x: f64| Rational::from_f64(x).ok_or("line: finite numbers expected");
    let (a1, a2, v1, v2) = (ex(line.a[0])?, ex(line.a[1])?, ex(line.v[0])?, ex(line.v[1])?);
    if Rational::from(&a1 * &v1) + Rational::from(&a2 * &v2) != 0
        || Rational::from(&v1 * &v1) + Rational::from(&v2 * &v2) != 1
        || (a1 == 0 && a2 == 0)
    {
        return Err("line: need a ≠ 0, a·v = 0 and |v| = 1 exactly".into());
    }
    // search: nominal saddle (Newton) and its eigen-directions
    let mut z: Vec<f64> = read2(&d["saddle"], "saddle")?.to_vec();
    z.extend_from_slice(&qmid);
    for _ in 0..r.newton {
        let f = mid_value(&c, &z);
        let j = mid_jacobian(&c, &z);
        if j.is_empty() {
            return Err("separatrix: polynomial field expected".into());
        }
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        z[0] -= (f[0] * j[1][1] - j[0][1] * f[1]) / det;
        z[1] -= (j[0][0] * f[1] - j[1][0] * f[0]) / det;
    }
    let j = mid_jacobian(&c, &z);
    let (lam, vec) =
        crate::orbits::eigen2(&[j[0][..2].to_vec(), j[1][..2].to_vec()]).ok_or("saddle: complex eigenvalues")?;
    if !(lam[0] * lam[1] < 0.0) {
        return Err("saddle: eigenvalues of one sign".into());
    }
    // columns of E: unstable, then stable direction
    let (iu, is) = if lam[0] > 0.0 { (0, 1) } else { (1, 0) };
    let e = [[vec[0][iu], vec[0][is]], [vec[1][iu], vec[1][is]]];
    let c0 = [z[0], z[1]];
    let fwd = SparseField::from_field(&c).to_f64();
    let bwd = SparseField::from_field(&cb).to_f64();
    let start = |col: usize, sg: f64, eps: f64| -> Vec<f64> {
        let mut u = vec![c0[0] + sg * eps * e[0][col], c0[1] + sg * eps * e[1][col]];
        u.extend_from_slice(&qmid);
        u
    };
    let pick = |field: &Field, sys: &SparseField<f64>, col: usize, sign: f64| {
        [1.0, -1.0].into_iter().find_map(|sg| {
            branch_search(field, sys, &start(col, sg, r.offset), &line, sign, r.tmax).map(|(tp, th)| (sg, tp, th))
        })
    };
    let (su, _, thu) = pick(&c, &fwd, 0, 1.0).ok_or("search: no unstable branch reaches H+")?;
    let (ss, _, ths) = pick(&cb, &bwd, 1, -1.0).ok_or("search: no stable branch reaches H+ backward")?;
    // proof
    let mut log = vec![];
    for &delta in &r.deltas {
        match block_ok(&c, &c0, &e, &q, delta, r.pieces) {
            Some(true) => {}
            _ => {
                log.push(json!({"delta": delta, "block": "not concluded"}));
                continue;
            }
        }
        let bz: Vec<Iv> = {
            let w = Iv { lo: -delta, hi: delta };
            let mut b: Vec<Iv> =
                (0..2).map(|i| pt(c0[i]).add(&pt(e[i][0]).mul(&w)).add(&pt(e[i][1]).mul(&w))).collect();
            b.extend_from_slice(&q);
            b
        };
        if line.meets_plus(&bz) || line.meets_minus(&bz) {
            log.push(json!({"delta": delta, "block": "meets the line"}));
            continue;
        }
        // exit face u = σ_u δ (forward) and entry face s = σ_s δ (backward), as Lohner sets c + B r
        let face = |col: usize, sg: f64| -> Set {
            let other = 1 - col;
            let mut center: Vec<Iv> = (0..2).map(|i| pt(c0[i]).add(&pt(e[i][col]).mul(&pt(sg * delta)))).collect();
            center.extend(qmid.iter().map(|x| pt(*x)));
            let mut b = vec![vec![0.0; 2 + m]; 2 + m];
            for i in 0..2 {
                b[i][0] = e[i][other];
                b[i][1] = e[i][col];
            }
            for k in 0..m {
                b[2 + k][2 + k] = 1.0;
            }
            let mut rr = vec![Iv { lo: -delta, hi: delta }, Iv::zero()];
            rr.extend(q.iter().zip(&qmid).map(|(x, mq)| x.sub(&pt(*mq))));
            Set::Doubleton { center, b, r: rr }
        };
        // times of flight from the face itself (the search above started much closer to the saddle)
        let (tpu, _) =
            branch_search(&c, &fwd, &start(0, su, delta), &line, 1.0, r.tmax).ok_or("search from the exit face")?;
        let (tps, _) =
            branch_search(&cb, &bwd, &start(1, ss, delta), &line, -1.0, r.tmax).ok_or("search from the entry face")?;
        let u_arc = arc(&c, &face(0, su), &line, 1.0, tpu, r.tmax);
        let s_arc = arc(&cb, &face(1, ss), &line, -1.0, tps, r.tmax);
        let ((ut, ux), (st, sx)) = match (u_arc, s_arc) {
            (Ok(a), Ok(b)) => (a, b),
            (a, b) => {
                log.push(json!({"delta": delta, "unstable": a.err(), "stable": b.err()}));
                continue;
            }
        };
        let gap = hull(&[ux.clone(), sx.clone()]);
        let af_gap = line.af(&c, &gap).ok_or("gap: field undefined")?;
        if !(af_gap.lo > 0.0 && line.s(&gap).lo > 0.0) {
            log.push(json!({"delta": delta, "gap": "not transverse"}));
            continue;
        }
        // K in its own order: block, unstable arc, gap, stable arc (forward time), back to the block
        let mut chain = vec![bz.clone()];
        chain.extend(ut.iter().cloned());
        chain.push(gap.clone());
        chain.extend(st.iter().rev().cloned());
        let w = match winding(&c, &line, &chain) {
            Ok(w) => w,
            Err(s) => {
                log.push(json!({"delta": delta, "winding": s}));
                continue;
            }
        };
        if w.abs() != 1 {
            log.push(json!({"delta": delta, "winding": w}));
            continue;
        }
        let s_gap = line.s(&gap);
        let sv = |b: &Vec<Iv>| json!([line.s(b).lo, line.s(b).hi]);
        return Ok(json!({
            "outcome": "proved", "theorem": "EX-B",
            "statement": format!("for every parameter in the box, the separatrix arcs of the saddle and the segment of \
                the line between their first hits of H+ form a Jordan curve K with p0 inside (winding {w}); under (A0) \
                every periodic orbit lies inside K and none meets p0 + s v for s > {}", s_gap.hi),
            "hypotheses": ["(A0): p0 is the only equilibrium of positive index, of index +1; every other equilibrium has index -1 (not checked by this module)"],
            "c": s_gap.hi, "x_unstable": sv(&ux), "x_stable": sv(&sx), "gap": [s_gap.lo, s_gap.hi], "winding": w,
            "block": {"delta": delta, "centre": c0, "eigenvectors": e, "eigenvalues": [lam[iu], lam[is]], "branches": [su, ss]},
            "tubes": [ut.len(), st.len()], "box": q.iter().map(|x| [x.lo, x.hi]).collect::<Vec<_>>(),
            "log": log, "rules": r.json(), "seconds": t0.elapsed().as_secs_f64(),
            "search": {"unstable": [tpu, thu], "stable": [tps, ths]}
        }));
    }
    Ok(json!({"outcome": "not_concluded", "log": log, "rules": r.json(), "seconds": t0.elapsed().as_secs_f64()}))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rotation() -> Field {
        // x' = −y, y' = x, one parameter (unused)
        let p = json!({"n": 2, "parametres": ["q"], "pave": [["0", "0"]],
            "champ": [[[[0, 1], [0], "-1"]], [[[1, 0], [0], "1"]]]});
        problem_field(&p).unwrap().0
    }

    fn circle(cx: f64, cy: f64) -> Vec<Vec<Iv>> {
        (0..64)
            .map(|k| {
                let t = std::f64::consts::TAU * k as f64 / 64.0;
                let (x, y) = (cx + t.cos(), cy + t.sin());
                vec![Iv { lo: x - 0.06, hi: x + 0.06 }, Iv { lo: y - 0.06, hi: y + 0.06 }, Iv::zero()]
            })
            .collect()
    }

    #[test]
    fn winding_counts_one_turn_and_zero() {
        let c = rotation();
        let line = Line { a: [0.0, 1.0], p0: [0.0, 0.0], v: [1.0, 0.0], m: 1 };
        assert_eq!(winding(&c, &line, &circle(0.0, 0.0)).unwrap().abs(), 1);
        // the same loop around (3, 0) never meets R⁻
        assert_eq!(winding(&c, &line, &circle(3.0, 0.0)).unwrap(), 0);
    }
}
