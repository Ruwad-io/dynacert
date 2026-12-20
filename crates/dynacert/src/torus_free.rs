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
    /// angular margin required by the proposer beyond π (an integrable torus gives a span → π from below)
    pub margin: f64,
    /// maximum splitting depth of a box
    pub depth: usize,
    /// bisection depth of the U test on one step tube
    pub u_depth: usize,
    /// the proposer stops a direction of time where s_U < u_floor (s_U ≈ 0.02 at the centre of a 0.02-wide step
    /// tube was not provable: keep a margin of the order of the tube width times |∇s_U|)
    pub u_floor: f64,
    /// U is checked on the tubes of a chain of integrations of this length (one step each, so the tube width
    /// is ≈ speed × u_chunk ≈ 4·10⁻³ instead of ≈ 2·10⁻² for the 1/40 steps of `flow`)
    pub u_chunk: f64,
}
impl Rules {
    pub fn standard() -> Self {
        Rules { sample: 0.05, t_max: 60.0, margin: 0.05, depth: 14, u_depth: 8, u_floor: 0.002, u_chunk: 1.0 / 160.0 }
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
            (Field { n: 4, num, den: vec![None; 4] }, Flow::new(ff))
        };
        let (fwd, fwd_f) = make(1);
        let (bwd, bwd_f) = make(-1);
        Problem { dh, dk, fwd, bwd, fwd_f, bwd_f }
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

    /// s_U > 0 on the whole box, by bisection of the widest side (the step tubes are ≈ 2·10⁻² wide and the
    /// plain interval value of s_U over them straddles 0 even when s_U ≈ 0.02 at the centre).
    pub fn u_on(&self, b: &[Iv], depth: usize) -> bool {
        if self.s_u(b).pos() {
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
    pub fn propose(&self, u0: &[f64; 4], r: &Rules) -> Option<[f64; 3]> {
        let p = |u: &[f64]| -> Vec<Iv> { u.iter().map(|&a| pt(a)).collect() };
        let x0 = self.xi(&p(u0));
        let n0 = self.nu(&p(u0), &x0);
        let mid = |v: &[Iv; 4]| -> [f64; 4] { std::array::from_fn(|i| 0.5 * (v[i].lo + v[i].hi)) };
        let (x0f, n0f) = (mid(&x0), mid(&n0));
        let angle_at = |u: &[f64]| -> Option<f64> {
            let d: Vec<Vec<f64>> = (0..4).map(|a| (0..4).map(|b| u[4 + 4 * a + b]).collect()).collect();
            let ap = |w: &[f64; 4]| -> [Iv; 4] { std::array::from_fn(|i| pt((0..4).map(|j| d[i][j] * w[j]).sum())) };
            let z = self.xi(&p(&u[..4]));
            let (a, b) = (omega(&ap(&x0f), &z), omega(&ap(&n0f), &z));
            let (a, b) = (0.5 * (a.lo + a.hi), 0.5 * (b.lo + b.hi));
            if !(a.is_finite() && b.is_finite()) || u[..4].iter().any(|c| c.abs() > 10.0) {
                return None;
            }
            Some(b.atan2(a))
        };
        let mut samples: Vec<(f64, f64)> = vec![]; // (signed time, lifted angle)
                                                   // both directions of time advance in lockstep, so the first success has the smallest max |t|
        let mut st: Vec<(Vec<f64>, f64, bool)> = vec![];
        for _ in 0..2 {
            let mut u: Vec<f64> = u0.to_vec();
            for a in 0..4 {
                for b in 0..4 {
                    u.push(if a == b { 1.0 } else { 0.0 });
                }
            }
            let a0 = angle_at(&u)?;
            st.push((u, a0, true));
        }
        samples.push((0.0, st[0].1));
        let mut t = 0.0;
        while t < r.t_max && (st[0].2 || st[1].2) {
            t += r.sample;
            for (k, fl) in [&self.fwd_f, &self.bwd_f].into_iter().enumerate() {
                if !st[k].2 {
                    continue;
                }
                let u = fl.advance(&st[k].0, r.sample, true);
                let Some(a) = angle_at(&u) else {
                    st[k].2 = false;
                    continue;
                };
                let su = self.s_u(&p(&u[..4]));
                if 0.5 * (su.lo + su.hi) < r.u_floor {
                    st[k].2 = false; // too close to the excluded set for the interval check: this direction stops
                    continue;
                }
                let tau = std::f64::consts::TAU;
                let mut d = (a - st[k].1.rem_euclid(tau) + std::f64::consts::PI).rem_euclid(tau) - std::f64::consts::PI;
                if !d.is_finite() {
                    st[k].2 = false;
                    continue;
                }
                d = d.clamp(-1.0, 1.0); // a larger jump means coarse sampling: stay conservative
                st[k].1 += d;
                st[k].0 = u;
                samples.push((if k == 0 { t } else { -t }, st[k].1));
            }
            let (lo, hi) = samples.iter().fold((f64::MAX, f64::MIN), |(l, h), x| (l.min(x.1), h.max(x.1)));
            if hi - lo >= std::f64::consts::PI + r.margin {
                let tl = samples.iter().find(|x| x.1 == lo).unwrap().0;
                let th = samples.iter().find(|x| x.1 == hi).unwrap().0;
                let target = 0.5 * (lo + hi);
                let tm = samples
                    .iter()
                    .min_by(|p, q| (p.1 - target).abs().partial_cmp(&(q.1 - target).abs()).unwrap())
                    .unwrap()
                    .0;
                return Some([tl, tm, th]);
            }
        }
        None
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

    /// The orbit of the box stays in U over [0, t] (or [t, 0]): chain of short integrations, U on every tube.
    fn u_window(&self, b: &[Iv], t: f64, r: &Rules) -> Result<(), String> {
        if t == 0.0 {
            return if self.u_on(b, r.u_depth) { Ok(()) } else { Err("box not in U".into()) };
        }
        let field = if t > 0.0 { &self.fwd } else { &self.bwd };
        let n = (t.abs() / r.u_chunk).ceil() as usize;
        let dt = t.abs() / n as f64;
        let mut set = Set::BoxDomain(b.to_vec());
        for k in 0..n {
            let e = match flow::integrate_(field, &set, &pt(dt), k == 0) {
                Issue::Proved(e) => e,
                Issue::NotConcluded(m) => return Err(format!("U window: {m}")),
            };
            for (tube, _) in &e.tubes {
                if !self.u_on(tube, r.u_depth) {
                    return Err(format!("orbit may leave U near t = {:.3}", (k as f64) * dt * t.signum()));
                }
            }
            set = e.end_;
        }
        Ok(())
    }

    /// Interval check of criterion C-KF′ on the box `b` with the times `ts`.
    pub fn check(&self, b: &[Iv], ts: &[f64; 3]) -> Result<(), String> {
        let x0 = self.xi(b);
        let n0 = self.nu(b, &x0);
        if !omega(&x0, &n0).pos() && !omega(&x0, &n0).neg().pos() {
            return Err("ω(ξ, ν) not of one sign".into());
        }
        let mut ps = vec![];
        for &t in ts {
            let (p, _) = self.point(b, &x0, &n0, t)?;
            ps.push(p);
        }
        // U over the whole window, in each direction of time (the longest time covers the shorter ones)
        let r = Rules::standard();
        let (tmin, tmax) = ts.iter().fold((0.0f64, 0.0f64), |(l, h), &t| (l.min(t), h.max(t)));
        self.u_window(b, tmax, &r)?;
        self.u_window(b, tmin, &r)?;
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
                    Some(ts) => {
                        match flow::without_panic(|| Some(p.check(&b, &ts))).unwrap_or(Err("arithmetic panic".into())) {
                            Ok(()) => {
                                ok.push((b, ts));
                                continue;
                            }
                            Err(m) => m,
                        }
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
        "rules": {"sample": r.sample, "t_max": r.t_max, "margin": r.margin, "depth": r.depth, "u_depth": r.u_depth, "u_floor": r.u_floor, "u_chunk": r.u_chunk},
    }))
}
