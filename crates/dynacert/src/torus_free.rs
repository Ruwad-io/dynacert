//! Certified converse KAM for a Hamiltonian flow with two degrees of freedom: boxes of initial conditions
//! through which no invariant surface transverse to a direction field passes (criterion C-KF′,
//! pistes/g-conservatif/THEORIE-CONSERVATIF.md §5 bis).
//!
//! Setting: R⁴ with coordinates (x, y, p_x, p_y), ω = dx∧dp_x + dy∧dp_y, polynomial H, V = J∇H. A second
//! polynomial K (an approximate integral, any polynomial is allowed) gives the direction field
//! ξ = |∇H|² ∇K − (∇K·∇H) ∇H, tangent to the energy levels. U = {s_U > 0} with
//! s_U = |∇H|² |∇K|² − (∇K·∇H)² − (∇K·V)² (|∇H|⁴ s_U = λ(ξ) of §5 bis, remark 2): there ξ is not collinear to V.
//!
//! Criterion (C-KF′, three-time form). For x₀ ∈ B and times t_a, t_b, t_c (any signs), let
//! ζ_t = DΦ_t(x₀)⁻¹ ξ(x_t) and P_t = (ω(ξ(x₀), ζ_t), ω(ν₀, ζ_t)) = (ω(DΦ_t ξ(x₀), ξ(x_t)), ω(DΦ_t ν₀, ξ(x_t))),
//! with ν₀ = |∇H|² Jξ − (∇H·Jξ) ∇H tangent to the level and ω(ξ(x₀), ν₀) ≠ 0. If the orbit stays in U on the
//! time window and 0 is inside the triangle (P_a, P_b, P_c) (three determinants of one strict sign), the curve
//! t ↦ [ζ_t] lies in no open half-plane, so x₀ is on no invariant surface transverse to ξ.
//! Everything below is checked in interval arithmetic over the whole box: enclosures of Φ_t and DΦ_t from
//! `flow` (Lohner), U on every step tube of the window. The times come from a floating-point proposer (not
//! part of the proof).
//!
//! Written on 2026-12-20 (thread "G conservative"); not yet reviewed.
use crate::arith::{Iv, Num};
use crate::flow::{self, Field, Issue, Set};
use crate::orbits::Flow;
use crate::poly::Poly;
use crate::walls::FloatField;
use rayon::prelude::*;
use rug::Rational;
use serde_json::{json, Value};

/// Polynomial in (x, y, p_x, p_y): monomials (exponents, rational coefficient).
pub type Mono = Vec<(Vec<usize>, Rational)>;

/// Fixed rules of the module (one value, one reason).
#[derive(Clone, Debug)]
pub struct Rules {
    /// sampling step of the proposer (the angle moves little over 0.05 on the Hénon–Heiles test)
    pub sample: f64,
    /// longest time the proposer explores in each direction
    pub t_max: f64,
    /// the proposer asks every circular gap between the three angles to be < π − margin, so that the
    /// interval triangle test has room (an integrable torus gives a largest gap → π from above)
    pub margin: f64,
    /// once the samples surround 0 at time T, sampling goes on until extend·T to find a sturdier triangle
    pub extend: f64,
    /// maximum splitting depth of a box
    pub depth: usize,
    /// bisection depth of the U test on one step tube
    pub u_depth: usize,
    /// the proposer stops a direction of time where s_U < u_floor (s_U ≈ 0.02 at the centre of a 0.02-wide step
    /// tube was not provable: keep a margin of the order of the tube width times |∇s_U|)
    pub u_floor: f64,
}
impl Rules {
    pub fn standard() -> Self {
        Rules { sample: 0.05, t_max: 50.0, margin: 0.1, extend: 1.2, depth: 14, u_depth: 8, u_floor: 2e-4 }
    }
}

fn deriv(m: &Mono, i: usize) -> Mono {
    m.iter()
        .filter(|(e, _)| e[i] > 0)
        .map(|(e, c)| {
            let mut f = e.clone();
            f[i] -= 1;
            (f, Rational::from(c * e[i] as u32))
        })
        .collect()
}
fn mono_mul(a: &Mono, b: &Mono) -> Mono {
    let mut out: Mono = vec![];
    for (ea, ca) in a {
        for (eb, cb) in b {
            let e: Vec<usize> = ea.iter().zip(eb).map(|(x, y)| x + y).collect();
            let c = Rational::from(ca * cb);
            match out.iter_mut().find(|(f, _)| *f == e) {
                Some((_, d)) => *d += c,
                None => out.push((e, c)),
            }
        }
    }
    out.retain(|(_, c)| *c != 0);
    out
}
fn mono_add(a: &Mono, b: &Mono, sb: i32) -> Mono {
    let mut out = a.clone();
    for (e, c) in b {
        let c = Rational::from(c * sb);
        match out.iter_mut().find(|(f, _)| f == e) {
            Some((_, d)) => *d += c,
            None => out.push((e.clone(), c)),
        }
    }
    out.retain(|(_, c)| *c != 0);
    out
}
fn mono_dot(a: &[Mono], b: &[Mono]) -> Mono {
    a.iter().zip(b).fold(vec![], |s, (x, y)| mono_add(&s, &mono_mul(x, y), 1))
}
fn ev(m: &Mono, u: &[Iv]) -> Iv {
    let mut s = Iv::zero();
    for (e, c) in m {
        let mut t = Iv::from_q(c);
        for (v, &k) in e.iter().enumerate() {
            for _ in 0..k {
                t = t.mul(&u[v]);
            }
        }
        s = s.add(&t);
    }
    s
}
fn dot(a: &[Iv; 4], b: &[Iv; 4]) -> Iv {
    (0..4).fold(Iv::zero(), |s, i| s.add(&a[i].mul(&b[i])))
}
/// ω(a, b) = a_x b_px − a_px b_x + a_y b_py − a_py b_y
fn omega(a: &[Iv; 4], b: &[Iv; 4]) -> Iv {
    a[0].mul(&b[2]).sub(&a[2].mul(&b[0])).add(&a[1].mul(&b[3])).sub(&a[3].mul(&b[1]))
}
fn mat_vec(m: &[Vec<Iv>], v: &[Iv; 4]) -> [Iv; 4] {
    std::array::from_fn(|i| (0..4).fold(Iv::zero(), |s, j| s.add(&m[i][j].mul(&v[j]))))
}
fn pt(a: f64) -> Iv {
    Iv { lo: a, hi: a }
}

/// The problem: H, K and everything derived from them.
pub struct Problem {
    dh: Vec<Mono>,
    dk: Vec<Mono>,
    /// s_U as a polynomial, and its gradient (for the centred form on wide tubes)
    su: Mono,
    dsu: Vec<Mono>,
    fwd: Field,
    bwd: Field,
    fwd_f: Flow,
    bwd_f: Flow,
}

impl Problem {
    pub fn new(h: &Mono, k: &Mono) -> Self {
        let dh: Vec<Mono> = (0..4).map(|i| deriv(h, i)).collect();
        let dk: Vec<Mono> = (0..4).map(|i| deriv(k, i)).collect();
        // V = (H_px, H_py, −H_x, −H_y)
        let neg = |m: &Mono| -> Mono { m.iter().map(|(e, c)| (e.clone(), Rational::from(-c))).collect() };
        let v: Vec<Mono> = vec![dh[2].clone(), dh[3].clone(), neg(&dh[0]), neg(&dh[1])];
        let make = |s: i32| -> (Field, Flow) {
            let comp: Vec<Mono> = v.iter().map(|m| if s > 0 { m.clone() } else { neg(m) }).collect();
            let num = comp
                .iter()
                .map(|m| {
                    let deg: Vec<usize> = (0..4).map(|v| m.iter().map(|(e, _)| e[v]).max().unwrap_or(0)).collect();
                    Poly::<Iv>::from_monomials(deg, m)
                })
                .collect();
            let ff = FloatField {
                n: 4,
                comp: comp.iter().map(|m| m.iter().map(|(e, c)| (e.clone(), c.to_f64())).collect()).collect(),
            };
            (Field::rational(4, num, vec![None; 4]), Flow::new(ff))
        };
        let (fwd, fwd_f) = make(1);
        let (bwd, bwd_f) = make(-1);
        let vv = vec![dh[2].clone(), dh[3].clone(), neg(&dh[0]), neg(&dh[1])];
        let (a, b) = (mono_dot(&dk, &dh), mono_dot(&dk, &vv));
        let su = mono_add(
            &mono_add(&mono_mul(&mono_dot(&dh, &dh), &mono_dot(&dk, &dk)), &mono_mul(&a, &a), -1),
            &mono_mul(&b, &b),
            -1,
        );
        let dsu = (0..4).map(|i| deriv(&su, i)).collect();
        Problem { dh, dk, su, dsu, fwd, bwd, fwd_f, bwd_f }
    }
    fn grads(&self, u: &[Iv]) -> ([Iv; 4], [Iv; 4], [Iv; 4]) {
        let gh: [Iv; 4] = std::array::from_fn(|i| ev(&self.dh[i], u));
        let gk: [Iv; 4] = std::array::from_fn(|i| ev(&self.dk[i], u));
        let v = [gh[2], gh[3], gh[0].neg(), gh[1].neg()];
        (gh, gk, v)
    }
    /// ξ = |∇H|² ∇K − (∇K·∇H) ∇H
    pub fn xi(&self, u: &[Iv]) -> [Iv; 4] {
        let (gh, gk, _) = self.grads(u);
        let (n2, c) = (dot(&gh, &gh), dot(&gk, &gh));
        std::array::from_fn(|i| n2.mul(&gk[i]).sub(&c.mul(&gh[i])))
    }
    /// ν = |∇H|² Jξ − (∇H·Jξ) ∇H, tangent to the level
    fn nu(&self, u: &[Iv], xi: &[Iv; 4]) -> [Iv; 4] {
        let (gh, _, _) = self.grads(u);
        let jx = [xi[2], xi[3], xi[0].neg(), xi[1].neg()];
        let (n2, c) = (dot(&gh, &gh), dot(&gh, &jx));
        std::array::from_fn(|i| n2.mul(&jx[i]).sub(&c.mul(&gh[i])))
    }
    /// s_U = |∇H|²|∇K|² − (∇K·∇H)² − (∇K·V)² (> 0 on U)
    pub fn s_u(&self, u: &[Iv]) -> Iv {
        let (gh, gk, v) = self.grads(u);
        let a = dot(&gk, &gh);
        let b = dot(&gk, &v);
        dot(&gh, &gh).mul(&dot(&gk, &gk)).sub(&a.mul(&a)).sub(&b.mul(&b))
    }

    /// Centred (mean-value) form of s_U on a box: s_U(c) + Σ ∂_i s_U(box) (box_i − c_i).
    pub fn s_u_centred(&self, b: &[Iv]) -> Iv {
        let c: Vec<Iv> = b.iter().map(|x| pt(0.5 * (x.lo + x.hi))).collect();
        (0..4).fold(ev(&self.su, &c), |s, i| s.add(&ev(&self.dsu[i], b).mul(&b[i].sub(&c[i]))))
    }

    /// s_U > 0 on the whole box, by bisection of the widest side (the step tubes are ≈ 2·10⁻² wide and the
    /// plain interval value of s_U over them straddles 0 even when s_U ≈ 0.02 at the centre).
    pub fn u_on(&self, b: &[Iv], depth: usize) -> bool {
        if self.s_u(b).pos() || self.s_u_centred(b).pos() {
            return true;
        }
        if depth == 0 {
            return false;
        }
        let i = (0..4).max_by(|&i, &j| (b[i].hi - b[i].lo).partial_cmp(&(b[j].hi - b[j].lo)).unwrap()).unwrap();
        let m = 0.5 * (b[i].lo + b[i].hi);
        let (mut l, mut u) = (b.to_vec(), b.to_vec());
        l[i].hi = m;
        u[i].lo = m;
        self.u_on(&l, depth - 1) && self.u_on(&u, depth - 1)
    }

    /// Floating-point proposer (not part of the proof): three signed times whose points P surround 0.
    /// Candidates, tried in order: the earliest triple, then the one with the most angular room.
    pub fn propose(&self, u0: &[f64; 4], r: &Rules) -> Option<Vec<[f64; 3]>> {
        let p = |u: &[f64]| -> Vec<Iv> { u.iter().map(|&a| pt(a)).collect() };
        let x0 = self.xi(&p(u0));
        let n0 = self.nu(&p(u0), &x0);
        let mid = |v: &[Iv; 4]| -> [f64; 4] { std::array::from_fn(|i| 0.5 * (v[i].lo + v[i].hi)) };
        let (x0f, n0f) = (mid(&x0), mid(&n0));
        let angle_at = |u: &[f64]| -> Option<(f64, f64)> {
            let d: Vec<Vec<f64>> = (0..4).map(|a| (0..4).map(|b| u[4 + 4 * a + b]).collect()).collect();
            let ap = |w: &[f64; 4]| -> [Iv; 4] { std::array::from_fn(|i| pt((0..4).map(|j| d[i][j] * w[j]).sum())) };
            let z = self.xi(&p(&u[..4]));
            let (a, b) = (omega(&ap(&x0f), &z), omega(&ap(&n0f), &z));
            let (a, b) = (0.5 * (a.lo + a.hi), 0.5 * (b.lo + b.hi));
            if !(a.is_finite() && b.is_finite()) || u[..4].iter().any(|c| c.abs() > 10.0) {
                return None;
            }
            Some((a, b))
        };
        // Samples (signed time, angle of P_t). No lifting: P can pass close to 0, where the angle jumps by
        // nearly π between two samples and a lifted angle is ambiguous. 0 is inside the hull of the samples
        // when the largest circular gap between their angles is < π; three samples then suffice.
        let mut samples: Vec<(f64, (f64, f64))> = vec![(0.0, angle_at(&self.unit(u0))?)];
        let mut st: Vec<(Vec<f64>, bool)> = vec![(self.unit(u0), true), (self.unit(u0), true)];
        let mut t = 0.0;
        let mut k = 0usize;
        let mut t_found: Option<f64> = None;
        while t < r.t_max && (st[0].1 || st[1].1) {
            t += r.sample;
            k += 1;
            for (d, fl) in [&self.fwd_f, &self.bwd_f].into_iter().enumerate() {
                if !st[d].1 {
                    continue;
                }
                let u = fl.advance(&st[d].0, r.sample, true);
                let su = self.s_u(&p(&u[..4]));
                match angle_at(&u) {
                    Some(a) if 0.5 * (su.lo + su.hi) >= r.u_floor => {
                        samples.push((if d == 0 { t } else { -t }, a));
                        st[d].0 = u;
                    }
                    // escape, overflow, or too close to the excluded set for the interval check
                    _ => st[d].1 = false,
                }
            }
            if k % 10 == 0 && t_found.is_none() && surround(&samples, std::f64::consts::PI - r.margin).is_some() {
                t_found = Some(t);
            }
            if t_found.is_some_and(|tf| t >= r.extend * tf) {
                break;
            }
        }
        t_found?;
        let mut c = vec![];
        c.extend(surround(&samples, std::f64::consts::PI - r.margin));
        c.extend(best_triangle(&samples));
        Some(c)
    }
    /// Floating-point P_t at one point (the proposer's quantity; used by the containment test).
    pub fn p_float(&self, u0: &[f64; 4], t: f64) -> (f64, f64) {
        let p = |u: &[f64]| -> Vec<Iv> { u.iter().map(|&a| pt(a)).collect() };
        let x0 = self.xi(&p(u0));
        let n0 = self.nu(&p(u0), &x0);
        let fl = if t >= 0.0 { &self.fwd_f } else { &self.bwd_f };
        let u = fl.advance(&self.unit(u0), t.abs(), true);
        let d: Vec<Vec<Iv>> = (0..4).map(|a| (0..4).map(|b| pt(u[4 + 4 * a + b])).collect()).collect();
        let z = self.xi(&p(&u[..4]));
        let (a, b) = (omega(&mat_vec(&d, &x0), &z), omega(&mat_vec(&d, &n0), &z));
        (0.5 * (a.lo + a.hi), 0.5 * (b.lo + b.hi))
    }
    /// Interval P_t over a box, with the width of the end hull and of DΦ (diagnostics).
    pub fn p_interval(&self, b: &[Iv], t: f64) -> Result<([Iv; 2], f64, f64), String> {
        let x0 = self.xi(b);
        let n0 = self.nu(b, &x0);
        let field = if t > 0.0 { &self.fwd } else { &self.bwd };
        let e = match flow::integrate_(field, &Set::BoxDomain(b.to_vec()), &pt(t.abs()), true) {
            Issue::Proved(e) => e,
            Issue::NotConcluded(m) => return Err(m),
        };
        let wd = e.dphi.as_ref().map_or(f64::NAN, |d| d.iter().flatten().map(|x| x.hi - x.lo).fold(0.0, f64::max));
        let we = match &e.end_ {
            Set::BoxDomain(x) => x.iter().map(|x| x.hi - x.lo).fold(0.0, f64::max),
            _ => f64::NAN,
        };
        let (p, _) = self.point(b, &x0, &n0, t)?;
        Ok((p, we, wd))
    }
    /// u0 followed by the identity matrix (state of the variational system)
    fn unit(&self, u0: &[f64; 4]) -> Vec<f64> {
        let mut u: Vec<f64> = u0.to_vec();
        for a in 0..4 {
            for b in 0..4 {
                u.push(if a == b { 1.0 } else { 0.0 });
            }
        }
        u
    }

    /// Point P_t over the box, and the step tubes of the window [0, t] (or [t, 0]).
    fn point(&self, b: &[Iv], x0: &[Iv; 4], n0: &[Iv; 4], t: f64) -> Result<([Iv; 2], Vec<Vec<Iv>>), String> {
        if t == 0.0 {
            return Ok(([omega(x0, x0), omega(n0, x0)], vec![b.to_vec()]));
        }
        let field = if t > 0.0 { &self.fwd } else { &self.bwd };
        let e = match flow::integrate_(field, &Set::BoxDomain(b.to_vec()), &pt(t.abs()), true) {
            Issue::Proved(e) => e,
            Issue::NotConcluded(m) => return Err(m),
        };
        let d = e.dphi.ok_or("no DΦ")?;
        let end = match &e.end_ {
            Set::BoxDomain(x) => x.clone(),
            Set::Doubleton { center, b, r } => {
                (0..4).map(|i| (0..4).fold(center[i], |s, j| s.add(&pt(b[i][j]).mul(&r[j])))).collect()
            }
        };
        let z = self.xi(&end);
        let eta = mat_vec(&d, x0);
        let mu = mat_vec(&d, n0);
        Ok(([omega(&eta, &z), omega(&mu, &z)], e.tubes.into_iter().map(|(tube, _)| tube).collect()))
    }

    /// Interval check of criterion C-KF′ on the box `b` with the times `ts`.
    pub fn check(&self, b: &[Iv], ts: &[f64; 3]) -> Result<(), String> {
        let x0 = self.xi(b);
        let n0 = self.nu(b, &x0);
        if !omega(&x0, &n0).pos() && !omega(&x0, &n0).neg().pos() {
            return Err("ω(ξ, ν) not of one sign".into());
        }
        let r = Rules::standard();
        if !self.u_on(b, r.u_depth) {
            return Err("box not in U".into());
        }
        // U over the whole window: the step tubes of the longest forward and backward times cover it
        let (tmin, tmax) = ts.iter().fold((0.0f64, 0.0f64), |(l, h), &t| (l.min(t), h.max(t)));
        let mut ps = vec![];
        for &t in ts {
            let (p, tubes) = self.point(b, &x0, &n0, t)?;
            if t == tmax || t == tmin {
                for tube in &tubes {
                    if !self.u_on(tube, r.u_depth) {
                        return Err(format!("orbit may leave U before t = {t:.2}"));
                    }
                }
            }
            ps.push(p);
        }
        let det = |p: &[Iv; 2], q: &[Iv; 2]| p[0].mul(&q[1]).sub(&p[1].mul(&q[0]));
        let d = [det(&ps[0], &ps[1]), det(&ps[1], &ps[2]), det(&ps[2], &ps[0])];
        if d.iter().all(|x| x.pos()) || d.iter().all(|x| x.neg().pos()) {
            Ok(())
        } else {
            Err(format!(
                "0 not proved inside the triangle: P = {:?}, det = {:?}",
                ps.iter().map(|q| [[q[0].lo, q[0].hi], [q[1].lo, q[1].hi]]).collect::<Vec<_>>(),
                d.iter().map(|x| [x.lo, x.hi]).collect::<Vec<_>>()
            ))
        }
    }
}

/// Three samples whose angles leave circular gaps all < `gap` (so 0 is inside their triangle), preferring
/// small times: candidates are scanned by increasing |t|.
fn surround(samples: &[(f64, (f64, f64))], gap: f64) -> Option<[f64; 3]> {
    let tau = std::f64::consts::TAU;
    let mut v: Vec<(f64, f64)> = samples.iter().map(|&(t, (a, b))| (b.atan2(a).rem_euclid(tau), t)).collect();
    v.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
    let n = v.len();
    if n < 3 {
        return None;
    }
    let ccw = |i: usize, j: usize| (v[j].0 - v[i].0).rem_euclid(tau);
    // farthest sample counterclockwise from i within the gap
    let far = |i: usize| -> usize {
        let mut j = i;
        for s in 1..n {
            let c = (i + s) % n;
            if ccw(i, c) < gap {
                j = c;
            } else {
                break;
            }
        }
        j
    };
    let mut best: Option<([f64; 3], f64)> = None;
    for i in 0..n {
        let j = far(i);
        if j == i {
            continue;
        }
        let k = far(j);
        if k == j || k == i || ccw(k, i) >= gap || ccw(i, j) + ccw(j, k) + ccw(k, i) > tau + 1e-9 {
            continue;
        }
        let ts = [v[i].1, v[j].1, v[k].1];
        let cost = ts.iter().fold(0.0f64, |m, t| m.max(t.abs()));
        if best.as_ref().is_none_or(|b| cost < b.1) {
            best = Some((ts, cost));
        }
    }
    best.map(|b| b.0)
}

/// Among (at most 150 evenly kept) samples, the triple maximising the smallest of the three sines
/// det(P, Q)/(|P||Q|) over its sides: the angular room left to the interval test (absolute determinants
/// would favour long times, where |DΦ| and the enclosures grow together).
fn best_triangle(samples: &[(f64, (f64, f64))]) -> Option<[f64; 3]> {
    let m = samples.len().div_ceil(150).max(1);
    let v: Vec<&(f64, (f64, f64))> = samples.iter().step_by(m).collect();
    let det = |p: (f64, f64), q: (f64, f64)| (p.0 * q.1 - p.1 * q.0) / (p.0.hypot(p.1) * q.0.hypot(q.1));
    let mut best: Option<([f64; 3], f64)> = None;
    for i in 0..v.len() {
        for j in i + 1..v.len() {
            let dij = det(v[i].1, v[j].1);
            for k in j + 1..v.len() {
                let (djk, dki) = (det(v[j].1, v[k].1), det(v[k].1, v[i].1));
                let s = if dij > 0.0 { dij.min(djk).min(dki) } else { (-dij).min(-djk).min(-dki) };
                if s > 0.0 && best.as_ref().is_none_or(|b| s > b.1) {
                    best = Some(([v[i].0, v[j].0, v[k].0], s));
                }
            }
        }
    }
    best.map(|b| b.0)
}

fn box_mid(b: &[Iv]) -> [f64; 4] {
    std::array::from_fn(|i| 0.5 * (b[i].lo + b[i].hi))
}

/// Certify every box of a cover of `region` (4 intervals), discarding the boxes where H misses [e_lo, e_hi].
/// Returns (certified boxes with their times, failed boxes).
pub fn cover(
    p: &Problem,
    h: &Mono,
    region: &[Iv],
    e_band: (f64, f64),
    pieces: usize,
    r: &Rules,
) -> (Vec<(Vec<Iv>, [f64; 3])>, Vec<(Vec<Iv>, String)>) {
    let free: Vec<usize> = (0..4).filter(|&i| region[i].hi > region[i].lo).collect();
    let mut start = vec![region.to_vec()];
    for &i in &free {
        start = start
            .into_iter()
            .flat_map(|b| {
                (0..pieces).map(move |k| {
                    let w = (b[i].hi - b[i].lo) / pieces as f64;
                    let mut c = b.clone();
                    c[i] = Iv {
                        lo: if k == 0 { b[i].lo } else { b[i].lo + k as f64 * w },
                        hi: if k + 1 == pieces { b[i].hi } else { b[i].lo + (k + 1) as f64 * w },
                    };
                    c
                })
            })
            .collect();
    }
    let res: Vec<(Vec<(Vec<Iv>, [f64; 3])>, Vec<(Vec<Iv>, String)>)> = start
        .into_par_iter()
        .map(|b0| {
            let (mut ok, mut ko) = (vec![], vec![]);
            let mut stack = vec![(b0, 0usize)];
            while let Some((b, dep)) = stack.pop() {
                let e = ev(h, &b);
                if e.hi < e_band.0 || e.lo > e_band.1 {
                    continue; // outside the energy band: nothing to prove
                }
                let why = match p.propose(&box_mid(&b), r) {
                    None => "proposer: no time found".to_string(),
                    Some(cands) => {
                        let mut why = String::new();
                        let mut done = None;
                        for ts in cands {
                            match flow::without_panic(|| Some(p.check(&b, &ts)))
                                .unwrap_or(Err("arithmetic panic".into()))
                            {
                                Ok(()) => {
                                    done = Some(ts);
                                    break;
                                }
                                Err(m) => why = m,
                            }
                        }
                        if let Some(ts) = done {
                            ok.push((b, ts));
                            continue;
                        }
                        why
                    }
                };
                if dep >= r.depth {
                    ko.push((b, why));
                    continue;
                }
                let i = *free
                    .iter()
                    .max_by(|&&i, &&j| (b[i].hi - b[i].lo).partial_cmp(&(b[j].hi - b[j].lo)).unwrap())
                    .unwrap();
                let m = 0.5 * (b[i].lo + b[i].hi);
                let (mut l, mut u) = (b.clone(), b.clone());
                l[i].hi = m;
                u[i].lo = m;
                stack.push((l, dep + 1));
                stack.push((u, dep + 1));
            }
            (ok, ko)
        })
        .collect();
    let (mut ok, mut ko) = (vec![], vec![]);
    for (a, b) in res {
        ok.extend(a);
        ko.extend(b);
    }
    (ok, ko)
}

fn read_mono(v: &Value) -> Result<Mono, String> {
    v.as_array()
        .ok_or("polynomial: list of [exponents, \"p/q\"]")?
        .iter()
        .map(|t| {
            let e: Vec<usize> =
                t[0].as_array().ok_or("exponents")?.iter().map(|x| x.as_u64().unwrap_or(0) as usize).collect();
            if e.len() != 4 {
                return Err("4 variables (x, y, px, py) expected".to_string());
            }
            let q: Rational =
                t[1].as_str().ok_or("coefficient \"p/q\"")?.parse().map_err(|_| "coefficient".to_string())?;
            Ok((e, q))
        })
        .collect()
}

/// JSON: {"h": poly, "k": poly, "region": [[lo, hi] × 4], "energy": [e_lo, e_hi], "pieces": n}.
/// Output: counts, failed boxes, and the rules used.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let h = read_mono(&d["h"])?;
    let k = read_mono(&d["k"])?;
    let reg = d["region"].as_array().ok_or("region: 4 intervals")?;
    if reg.len() != 4 {
        return Err("region: 4 intervals".into());
    }
    let region: Vec<Iv> =
        reg.iter().map(|v| Iv { lo: v[0].as_f64().unwrap_or(0.0), hi: v[1].as_f64().unwrap_or(0.0) }).collect();
    let en = d["energy"].as_array().ok_or("energy: [lo, hi]")?;
    let band = (en[0].as_f64().ok_or("energy")?, en[1].as_f64().ok_or("energy")?);
    let pieces = d["pieces"].as_u64().unwrap_or(8) as usize;
    let r = Rules::standard();
    let p = Problem::new(&h, &k);
    let (ok, ko) = cover(&p, &h, &region, band, pieces, &r);
    Ok(json!({
        "verdict": if ko.is_empty() { "certified" } else { "partial" },
        "certified_boxes": ok.len(),
        "failed_boxes": ko.len(),
        "failures": ko.iter().take(50).map(|(b, m)| json!({"box": b.iter().map(|x| [x.lo, x.hi]).collect::<Vec<_>>(), "why": m})).collect::<Vec<_>>(),
        "rules": {"sample": r.sample, "t_max": r.t_max, "margin": r.margin, "extend": r.extend, "depth": r.depth, "u_depth": r.u_depth, "u_floor": r.u_floor},
    }))
}
