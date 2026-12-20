//! Certified topological chaos of polynomial maps over a box of parameters (THEORIE-GD, theorem C).
//!
//! The map. F(x; λ) = (F_1, …, F_n), each F_i a sparse polynomial in the state x ∈ R^n and the parameters
//! λ ∈ R^p with rational coefficients; λ ranges over a box Λ = Π [lo_k, hi_k]. Example (a test, not code):
//! gradient descent with a large step on a small network, reduced exactly to polynomial coordinates.
//!
//! The certificate is the one of `learning_cover` (same judge, same search): parallelepipeds with u unstable
//! coordinates, covering relations (M) and (S) of Zgliczyński–Gidea proved with outward-rounded intervals, pairwise
//! disjoint boxes, h_top(F(·; λ)) ≥ log ρ(A) for every λ ∈ Λ. A box Λ that is not proved is split along its widest
//! parameter. The judge and the snap-back search are the generic functions of `learning_cover`; this module adds
//! the map (`CoverMap`) with its parameter box, a homoclinic search at saddles (charts pushed forward along the
//! unstable direction and pulled back along the stable ones, THEORIE-GD theorem H), and certified periodic orbits
//! of prime period k (Krawczyk by multiple shooting, attraction by an interval bound on the monodromy).
use crate::arith::{Iv, Num};
use crate::learning_cover::{
    eigen, fixed_points, judge, preimages, snap_back_chains, snap_back_charts, snap_back_edges, Chart, CoverMap, Rules,
};
use rug::ops::Pow;
use rug::Rational;
use serde_json::{json, Value};

/// Fixed internal settings (REGLES-CODE §2). The search scales are those of a map whose interesting set has size
/// of order 1 (polynomial coordinates of a trained network; prototype THEORIE-GD §7: |x| ≤ 2).
pub fn rules() -> Rules {
    let mut r = Rules::standard();
    // boxes around the repelling fixed point, in units of its unit eigenvectors
    r.radii = vec![0.1, 0.05, 0.02, 0.01, 0.005];
    // fixed points and preimages are sought in [−3, 3]^n (the prototype's invariant set lies in [−2, 2]^2)
    r.seed_box = 3.0;
    r.seed_grid = 32;
    // snap-back starts at these distances from the fixed point
    r.start_radii = vec![0.01, 0.02, 0.05, 0.1, 0.2];
    r.chain_max = 8;
    r
}

type QI = (Rational, Rational);

/// A box of polynomial maps.
#[derive(Clone, Debug)]
pub struct Family {
    pub n: usize,
    pub params: Vec<QI>,
    /// components[i] = list of (exponents over (x_1..x_n, λ_1..λ_p), coefficient)
    pub components: Vec<Vec<(Vec<u32>, Rational)>>,
}

/// The maps of a family as a `CoverMap`: interval parameters for the proof, midpoint parameters for the search.
pub struct PolyMap {
    n: usize,
    /// per component: monomials (state exponents, interval coefficient times parameter powers, floating midpoint)
    terms: Vec<Vec<(Vec<u32>, Iv, f64)>>,
}

fn iv_of(a: &QI) -> Iv {
    Iv::from_q(&a.0).hull(&Iv::from_q(&a.1))
}

/// x^e with the even-power rule (an even power of an interval that contains 0 starts at 0).
fn ipow(x: &Iv, e: u32) -> Iv {
    let mut r = Iv::point(1.0);
    for _ in 0..e {
        r = r.mul(x);
    }
    if e % 2 == 0 && e > 0 && x.lo <= 0.0 && x.hi >= 0.0 {
        r = Iv { lo: 0.0, hi: r.hi };
    }
    r
}

impl Family {
    pub fn from_json(v: &Value) -> Result<Family, String> {
        let n = v["dim"].as_u64().ok_or("poly_cover: dim missing")? as usize;
        let params = v["params"]
            .as_array()
            .map(|a| {
                a.iter()
                    .map(|p| match p {
                        Value::Array(b) if b.len() == 2 => {
                            let lo = crate::input::q(&b[0])?;
                            let hi = crate::input::q(&b[1])?;
                            if lo > hi {
                                return Err("poly_cover: parameter lo > hi".to_string());
                            }
                            Ok((lo, hi))
                        }
                        x => {
                            let q = crate::input::q(x)?;
                            Ok((q.clone(), q))
                        }
                    })
                    .collect::<Result<Vec<QI>, String>>()
            })
            .unwrap_or(Ok(vec![]))?;
        let comps = v["components"].as_array().ok_or("poly_cover: components missing")?;
        if n == 0 || comps.len() != n {
            return Err("poly_cover: one component per state coordinate".into());
        }
        let width = n + params.len();
        let components = comps
            .iter()
            .map(|c| {
                c.as_array()
                    .ok_or("poly_cover: component = list of [exponents, coefficient]".to_string())?
                    .iter()
                    .map(|t| {
                        let e = t[0].as_array().ok_or("poly_cover: exponents missing")?;
                        if e.len() != width {
                            return Err(format!("poly_cover: {width} exponents expected (state, then parameters)"));
                        }
                        let e = e
                            .iter()
                            .map(|k| {
                                k.as_u64()
                                    .and_then(|k| u32::try_from(k).ok())
                                    .ok_or("poly_cover: exponent (natural number below 2^32)".to_string())
                            })
                            .collect::<Result<Vec<u32>, String>>()?;
                        Ok((e, crate::input::q(&t[1])?))
                    })
                    .collect()
            })
            .collect::<Result<Vec<_>, String>>()?;
        Ok(Family { n, params, components })
    }

    pub fn to_json(&self) -> Value {
        json!({"dim": self.n,
               "params": self.params.iter().map(|(a, b)| json!([a.to_string(), b.to_string()])).collect::<Vec<_>>(),
               "components": self.components.iter().map(|c| c.iter().map(|(e, q)| json!([e, q.to_string()])).collect::<Vec<_>>()).collect::<Vec<_>>()})
    }

    pub fn map(&self) -> PolyMap {
        let piv: Vec<Iv> = self.params.iter().map(iv_of).collect();
        let pmid: Vec<f64> = self.params.iter().map(|(a, b)| (Rational::from(a + b) / 2u32).to_f64()).collect();
        let terms = self
            .components
            .iter()
            .map(|c| {
                c.iter()
                    .map(|(e, q)| {
                        let mut k = Iv::from_q(q);
                        let mut kf = q.to_f64();
                        for (j, p) in piv.iter().enumerate() {
                            k = k.mul(&ipow(p, e[self.n + j]));
                            kf *= pmid[j].powi(e[self.n + j] as i32);
                        }
                        (e[..self.n].to_vec(), k, kf)
                    })
                    .collect()
            })
            .collect();
        PolyMap { n: self.n, terms }
    }

    pub fn midpoint(&self) -> Family {
        let mut f = self.clone();
        for p in f.params.iter_mut() {
            let m = Rational::from(&p.0 + &p.1) / 2u32;
            *p = (m.clone(), m);
        }
        f
    }

    /// Parameters that range over an interval (lo < hi).
    fn free(&self) -> Vec<usize> {
        (0..self.params.len()).filter(|&k| self.params[k].0 < self.params[k].1).collect()
    }

    /// The lifted family (x, λ) ↦ (F(x; λ), λ) over the free parameters λ: a point family on R^{n+p} (THEORIE-GD,
    /// proposition H′); fixed parameters are substituted exactly.
    pub fn lifted(&self) -> Family {
        let free = self.free();
        let w = self.n + free.len();
        let lift_term = |(e, q): &(Vec<u32>, Rational)| -> (Vec<u32>, Rational) {
            let mut ee = e[..self.n].to_vec();
            let mut qq = q.clone();
            for (k, (lo, _)) in self.params.iter().enumerate() {
                match free.iter().position(|&j| j == k) {
                    Some(_) => {}
                    None => qq *= Rational::from(lo.pow(e[self.n + k])),
                }
            }
            ee.extend(free.iter().map(|&k| e[self.n + k]));
            (ee, qq)
        };
        let mut components: Vec<Vec<(Vec<u32>, Rational)>> =
            self.components.iter().map(|c| c.iter().map(lift_term).collect()).collect();
        for k in 0..free.len() {
            let mut e = vec![0u32; w];
            e[self.n + k] = 1;
            components.push(vec![(e, Rational::from(1))]);
        }
        Family { n: w, params: vec![], components }
    }

    /// Centre λ₀ and half-widths w (doubles) with λ₀ − w ≤ lo and hi ≤ λ₀ + w exactly, for every free parameter.
    fn centre_halfwidths(&self) -> (Vec<f64>, Vec<f64>) {
        self.free()
            .into_iter()
            .map(|k| {
                let (lo, hi) = &self.params[k];
                let c = (Rational::from(lo + hi) / 2u32).to_f64();
                let mut w = (Rational::from(hi - lo) / 2u32).to_f64();
                let cq = Rational::from_f64(c).unwrap();
                loop {
                    let wq = Rational::from_f64(w).unwrap();
                    let (below, above): (Rational, Rational) = ((&cq - &wq).into(), (&cq + &wq).into());
                    if below <= *lo && above >= *hi {
                        break;
                    }
                    w = w.next_up();
                }
                (c, w)
            })
            .unzip()
    }

    /// Split along the widest parameter (None for a point family).
    pub fn split(&self) -> Option<(Family, Family)> {
        let (j, w) = self
            .params
            .iter()
            .enumerate()
            .map(|(j, p)| (j, Rational::from(&p.1 - &p.0)))
            .max_by(|a, b| a.1.cmp(&b.1))?;
        if w == 0 {
            return None;
        }
        let c = Rational::from(&self.params[j].0 + &self.params[j].1) / 2u32;
        let (mut a, mut b) = (self.clone(), self.clone());
        a.params[j].1 = c.clone();
        b.params[j].0 = c;
        Some((a, b))
    }
}

impl CoverMap for PolyMap {
    fn dim(&self) -> usize {
        self.n
    }
    fn eval_iv(&self, x: &[Iv]) -> Vec<Iv> {
        self.terms
            .iter()
            .map(|c| {
                c.iter().fold(Iv::zero(), |a, (e, k, _)| {
                    a.add(&e.iter().enumerate().fold(*k, |m, (i, &p)| m.mul(&ipow(&x[i], p))))
                })
            })
            .collect()
    }
    fn jac_box_iv(&self, x: &[Iv]) -> Vec<Vec<Iv>> {
        self.terms
            .iter()
            .map(|c| {
                (0..self.n)
                    .map(|j| {
                        c.iter().filter(|(e, _, _)| e[j] > 0).fold(Iv::zero(), |a, (e, k, _)| {
                            let m = e.iter().enumerate().fold(k.mul(&Iv::from_i64(e[j] as i64)), |m, (i, &p)| {
                                m.mul(&ipow(&x[i], if i == j { p - 1 } else { p }))
                            });
                            a.add(&m)
                        })
                    })
                    .collect()
            })
            .collect()
    }
    fn step_f(&self, x: &[f64]) -> Vec<f64> {
        self.terms
            .iter()
            .map(|c| {
                c.iter().map(|(e, _, k)| e.iter().enumerate().fold(*k, |m, (i, &p)| m * x[i].powi(p as i32))).sum()
            })
            .collect()
    }
    fn jac_f(&self, x: &[f64]) -> Vec<Vec<f64>> {
        self.terms
            .iter()
            .map(|c| {
                (0..self.n)
                    .map(|j| {
                        c.iter()
                            .filter(|(e, _, _)| e[j] > 0)
                            .map(|(e, _, k)| {
                                e.iter().enumerate().fold(k * e[j] as f64, |m, (i, &p)| {
                                    m * x[i].powi(if i == j { p as i32 - 1 } else { p as i32 })
                                })
                            })
                            .sum()
                    })
                    .collect()
            })
            .collect()
    }
}

/// Number of local preimages added in front of a snap-back chain (the start z_0 is pulled back towards z* along
/// the inverse branch of F at z*, where F expands: each step divides the distance by about min |λ|).
const PULL_BACK_MAX: usize = 16;

/// One Newton solve of F(w) = target from w0 (floating point, search only).
fn solve_preimage<M: CoverMap>(map: &M, w0: &[f64], target: &[f64]) -> Option<Vec<f64>> {
    let n = map.dim();
    let mut w = w0.to_vec();
    for _ in 0..50 {
        let fw = map.step_f(&w);
        let e = nalgebra::DVector::from_fn(n, |i, _| fw[i] - target[i]);
        if !e.iter().all(|x| x.is_finite()) {
            return None;
        }
        if e.norm() < 1e-14 {
            return Some(w);
        }
        let j = map.jac_f(&w);
        let d = nalgebra::DMatrix::from_fn(n, n, |a, b| j[a][b]).lu().solve(&e)?;
        for i in 0..n {
            w[i] -= d[i];
        }
    }
    None
}

/// The chain itself, then the chain with 1, 2, … local preimages of its start added in front, each closer to z*.
fn pull_back<M: CoverMap>(map: &M, zs: &[f64], orb: &[Vec<f64>]) -> Vec<Vec<Vec<f64>>> {
    let dist = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt();
    let mut out = vec![orb.to_vec()];
    let mut cur = orb.to_vec();
    for _ in 0..PULL_BACK_MAX {
        let z0 = &cur[0];
        // linear guess: the preimage under the linearisation at z*
        let j = map.jac_f(zs);
        let n = zs.len();
        let Some(ji) = nalgebra::DMatrix::from_fn(n, n, |a, b| j[a][b]).try_inverse() else { break };
        let d = nalgebra::DVector::from_fn(n, |i, _| z0[i] - zs[i]);
        let g = ji * d;
        let w0: Vec<f64> = (0..n).map(|i| zs[i] + g[i]).collect();
        let Some(w) = solve_preimage(map, &w0, z0) else { break };
        if dist(&w, zs) >= dist(z0, zs) || dist(&w, zs) < 1e-9 {
            break;
        }
        cur.insert(0, w);
        out.push(cur.clone());
    }
    out
}

/// Radii of the box around z* for a chain starting at z_0. With w = V^{-1}(z_0 − z*) in eigenvector units,
/// the self-cover and the edge to z_0 need max_k |w_k|/|λ_k| < r < max_k |w_k| (z_0 outside the box, inside its
/// image). Radii at the fractions `RADIUS_FRACTIONS` of that window, then the fixed list of the rules.
const RADIUS_FRACTIONS: [f64; 4] = [0.2, 0.35, 0.5, 0.65];
fn radii_for(zs: &[f64], lams: &[f64], vecs: &[Vec<f64>], z0: &[f64], fixed: &[f64]) -> Vec<f64> {
    let n = zs.len();
    let v = nalgebra::DMatrix::from_fn(n, n, |i, j| vecs[j][i]);
    let mut out = vec![];
    if let Some(vi) = v.try_inverse() {
        let d = nalgebra::DVector::from_fn(n, |i, _| z0[i] - zs[i]);
        let w = vi * d;
        let lo = (0..n).map(|k| w[k].abs() / lams[k].abs()).fold(0.0, f64::max);
        let hi = (0..n).map(|k| w[k].abs()).fold(0.0, f64::max);
        if lo < hi {
            out.extend(RADIUS_FRACTIONS.iter().map(|t| lo + t * (hi - lo)));
        }
    }
    out.extend_from_slice(fixed);
    out
}

// ---------------------------------------------------------------------------------------------------------------
// Homoclinic search at a saddle (u = 1): THEORIE-GD §6 quater, theorem H.
// ---------------------------------------------------------------------------------------------------------------

/// Longest excursion N (iterations from the local unstable manifold back to the local stable manifold).
const HOMOCLINIC_MAX: usize = 30;
/// Samples of the fundamental domain [s₀, λ² s₀] of the local unstable manifold (λ² handles λ < 0).
const HOMOCLINIC_SAMPLES: usize = 2000;
/// Start of the fundamental domain, in units of the unit unstable eigenvector.
const HOMOCLINIC_S0: f64 = 1e-4;
/// A landing counts when both eigen-coordinates of F^N(q₀) − z* are below this.
const HOMOCLINIC_LAND: f64 = 0.05;
/// Ratios r / s of the box around z* to the start of the excursion (s < r < |λ| s).
const HOMOCLINIC_RATIOS: [f64; 4] = [1.15, 1.3, 1.5, 1.7];

fn mat(m: &[Vec<f64>]) -> nalgebra::DMatrix<f64> {
    nalgebra::DMatrix::from_fn(m.len(), m.len(), |r, c| m[r][c])
}

/// Transverse homoclinic candidates q₀ → q₁ → … → q_N of a saddle z* with one unstable eigenvalue: q₀ on the
/// linear unstable direction, q_N where the unstable eigen-coordinate changes sign (refined by bisection).
/// Floating point: a candidate, never a proof.
fn homoclinic_orbits<M: CoverMap>(map: &M, zs: &[f64], lams: &[f64], vecs: &[Vec<f64>]) -> Vec<Vec<Vec<f64>>> {
    let n = zs.len();
    let v = nalgebra::DMatrix::from_fn(n, n, |i, j| vecs[j][i]);
    let Some(vi) = v.try_inverse() else { return vec![] };
    let lu = lams[0].abs();
    let coords = |p: &[f64]| -> Vec<f64> {
        let d = nalgebra::DVector::from_fn(n, |i, _| p[i] - zs[i]);
        let w = &vi * d;
        w.iter().copied().collect()
    };
    let start = |sign: f64, s: f64| -> Vec<f64> { (0..n).map(|i| zs[i] + sign * s * vecs[0][i]).collect() };
    let iterate = |p: &[f64], k: usize| -> Option<Vec<f64>> {
        let mut x = p.to_vec();
        for _ in 0..k {
            x = map.step_f(&x);
            if x.iter().any(|t| !t.is_finite() || t.abs() > 1e6) {
                return None;
            }
        }
        Some(x)
    };
    let mut out: Vec<(usize, f64, Vec<Vec<f64>>)> = vec![];
    for sign in [1.0, -1.0] {
        let ss: Vec<f64> = (0..=HOMOCLINIC_SAMPLES)
            .map(|k| HOMOCLINIC_S0 * lu.powf(2.0 * k as f64 / HOMOCLINIC_SAMPLES as f64))
            .collect();
        // orbit of every sample, advanced one step per excursion length
        let mut pts: Vec<Option<Vec<f64>>> = ss.iter().map(|&s| Some(start(sign, s))).collect();
        for nn in 1..=HOMOCLINIC_MAX {
            pts = pts.iter().map(|p| p.as_ref().and_then(|p| iterate(p, 1))).collect();
            if nn < 2 {
                continue;
            }
            for k in 0..HOMOCLINIC_SAMPLES {
                let (Some(a), Some(b)) = (&pts[k], &pts[k + 1]) else { continue };
                let (wa, wb) = (coords(a), coords(b));
                if wa[0].signum() == wb[0].signum() || wa.iter().chain(wb.iter()).any(|t| t.abs() > HOMOCLINIC_LAND) {
                    continue;
                }
                // bisection on s for the zero of the unstable coordinate of F^N(q₀(s))
                let (mut lo, mut hi, mut flo) = (ss[k], ss[k + 1], wa[0]);
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    let Some(pm) = iterate(&start(sign, mid), nn) else { break };
                    let fm = coords(&pm)[0];
                    if fm.signum() == flo.signum() {
                        lo = mid;
                        flo = fm;
                    } else {
                        hi = mid;
                    }
                }
                let s = 0.5 * (lo + hi);
                let mut orb = vec![start(sign, s)];
                for _ in 0..nn {
                    let next = map.step_f(orb.last().unwrap());
                    orb.push(next);
                }
                let land = coords(orb.last().unwrap()).iter().fold(0.0f64, |m, t| m.max(t.abs()));
                out.push((nn, land, orb));
            }
        }
    }
    out.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.partial_cmp(&b.1).unwrap()));
    out.into_iter().map(|t| t.2).collect()
}

/// Charts along a homoclinic orbit q₀ … q_N of the saddle z*: box 0 around z* (eigen-directions, radius r), boxes
/// 1 … N−1 around q₁ … q_{N−1}. Unstable direction pushed forward from the unstable eigenvector, stable directions
/// pulled back from the stable eigenvectors at q_N; the unstable size shrinks by θ/μᵘ going backward from r at z*,
/// the stable sizes grow by θ μˢ going forward from r (μ = stretching of the direction by DF along the orbit).
fn homoclinic_charts<M: CoverMap>(
    map: &M,
    zs: &[f64],
    vecs: &[Vec<f64>],
    orb: &[Vec<f64>],
    r: f64,
    th: f64,
) -> Option<Vec<Chart>> {
    let n = zs.len();
    let nn = orb.len() - 1;
    let jac: Vec<nalgebra::DMatrix<f64>> = orb.iter().map(|q| mat(&map.jac_f(q))).collect();
    let col = |k: usize| nalgebra::DVector::from_fn(n, |i, _| vecs[k][i]);
    // unstable directions e_j (j = 0 … N), stretching μᵘ_j = |DF(q_j) e_j|
    let mut e = vec![col(0)];
    let mut mu_u = vec![];
    for j in 0..nn {
        let w = &jac[j] * &e[j];
        let nw = w.norm();
        if !(nw > 0.0) {
            return None;
        }
        mu_u.push(nw);
        e.push(w / nw);
    }
    // stable directions f_{j,k}, pulled back from the stable eigenvectors at q_N
    let mut f: Vec<Vec<nalgebra::DVector<f64>>> = vec![vec![]; nn + 1];
    f[nn] = (1..n).map(col).collect();
    let mut mu_s: Vec<Vec<f64>> = vec![vec![]; nn];
    for j in (0..nn).rev() {
        let ji = jac[j].clone().try_inverse()?;
        let mut fj = vec![];
        let mut mj = vec![];
        for g in &f[j + 1] {
            let w = &ji * g;
            let nw = w.norm();
            if !(nw > 0.0) {
                return None;
            }
            mj.push(1.0 / nw);
            fj.push(w / nw);
        }
        f[j] = fj;
        mu_s[j] = mj;
    }
    // sizes: unstable backward from r, stable forward from r
    let mut a = vec![0.0; nn + 1];
    a[nn] = r;
    for j in (1..nn).rev() {
        a[j] = th * a[j + 1] / mu_u[j];
    }
    let mut b: Vec<Vec<f64>> = vec![vec![r; n - 1]; nn + 1];
    for j in 1..nn {
        for k in 0..n - 1 {
            b[j][k] = th * mu_s[j - 1][k] * b[j - 1][k];
        }
    }
    let mut charts =
        vec![Chart::new(zs.to_vec(), (0..n).map(|i| (0..n).map(|k| vecs[k][i] * r).collect()).collect(), 1)?];
    for j in 1..nn {
        let m: Vec<Vec<f64>> = (0..n)
            .map(|i| (0..n).map(|k| if k == 0 { e[j][i] * a[j] } else { f[j][k - 1][i] * b[j][k - 1] }).collect())
            .collect();
        charts.push(Chart::new(orb[j].clone(), m, 1)?);
    }
    Some(charts)
}

/// Largest distance (max eigen-coordinate) from z* at which an excursion may start: the box around z* is a few
/// times this size and must stay in the region where F is close to its linear part.
const HOMOCLINIC_START_MAX: f64 = 0.3;

type Found = (f64, Vec<Chart>, Vec<(usize, usize)>, Value);

/// Homoclinic certificates proved on the midpoint map, best absolute margin first (at most `rules.candidates`).
fn homoclinic_found<M: CoverMap>(mid: &M, zs: &[f64], lams: &[f64], vecs: &[Vec<f64>], rules: &Rules) -> Vec<Found> {
    let n = zs.len();
    let v = nalgebra::DMatrix::from_fn(n, n, |i, j| vecs[j][i]);
    let Some(vi) = v.try_inverse() else { return vec![] };
    let coords = |p: &[f64]| -> Vec<f64> {
        let d = nalgebra::DVector::from_fn(n, |i, _| p[i] - zs[i]);
        (&vi * d).iter().copied().collect()
    };
    let mut found: Vec<Found> = vec![];
    for orb in homoclinic_orbits(mid, zs, lams, vecs).iter().take(rules.candidates) {
        for i in 0..orb.len().saturating_sub(3) {
            let w = coords(&orb[i]);
            let s = w[0].abs();
            if w.iter().any(|t| t.abs() > HOMOCLINIC_START_MAX) {
                break;
            }
            let sub = &orb[i..];
            for ratio in HOMOCLINIC_RATIOS {
                let r = ratio * s;
                for &th in &rules.thetas {
                    let Some(charts) = homoclinic_charts(mid, zs, vecs, sub, r, th) else { continue };
                    let edges = snap_back_edges(sub.len() - 3);
                    let rep = judge(mid, &charts, &edges, rules);
                    if rep["proved"] != true {
                        continue;
                    }
                    let m = rep["edge_margins"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .map(|x| x.as_f64().unwrap())
                        .fold(f64::INFINITY, f64::min)
                        * r;
                    found.push((
                        m,
                        charts,
                        edges,
                        json!({"kind": "homoclinic", "fixed_point": zs, "eigenvalues": lams, "orbit": sub,
                               "radius": r, "theta": th, "midpoint_margin": m}),
                    ));
                }
            }
        }
    }
    found.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
    found.truncate(rules.candidates);
    found
}

/// Judge over the parameter box, splitting it when needed: (all proved, leaves, worst report).
fn judge_box(
    f: &Family,
    charts: &[Chart],
    edges: &[(usize, usize)],
    rules: &Rules,
    depth: usize,
) -> (bool, usize, Value) {
    let rep = judge(&f.map(), charts, edges, rules);
    if rep["proved"] == true {
        return (true, 1, rep);
    }
    match (depth, f.split()) {
        (d, Some((a, b))) if d > 0 => {
            let ra = judge_box(&a, charts, edges, rules, d - 1);
            if !ra.0 {
                return ra;
            }
            let rb = judge_box(&b, charts, edges, rules, d - 1);
            let h = ra.2["entropy_lower_bound"]
                .as_f64()
                .unwrap_or(0.0)
                .min(rb.2["entropy_lower_bound"].as_f64().unwrap_or(0.0));
            let mut worst = if rb.0 { ra.2 } else { rb.2 };
            worst["entropy_lower_bound"] = json!(h);
            (ra.0 && rb.0, ra.1 + rb.1, worst)
        }
        _ => (false, 1, rep),
    }
}

/// Parameter-following charts (THEORIE-GD, proposition H′). For charts N_v = c_v + M_v B proved on the midpoint map
/// F(·; λ₀), the lifted charts Ñ_v = (c_v, λ₀) + [[M_v, D_v W], [0, W]] B carry, over each λ of the box
/// λ₀ + W[−1, 1], the chart c_v + D_v (λ − λ₀) + M_v B of F(·; λ). The slopes D_v (n × p) minimise the first-order
/// defect Σ |M_w^{-1}(D_w − ∂ₓF(c_v) D_v − ∂_λF(c_v))|² over the tracking edges v → w (those with F(c_v) in N_w);
/// an edge whose target is far from F(c_v) has a margin of order one and needs no tracking. Floating point (search
/// only): the judge on the lifted map decides. Returns the lifted charts and the slopes.
fn follow_charts(f: &Family, charts: &[Chart], edges: &[(usize, usize)]) -> Option<(Vec<Chart>, Vec<Vec<Vec<f64>>>)> {
    let (n, p) = (f.n, f.free().len());
    let lift = f.lifted().map();
    let (lam0, w) = f.centre_halfwidths();
    let nv = charts.len();
    let at = |c: &[f64]| -> Vec<f64> { c.iter().chain(lam0.iter()).copied().collect() };
    let lmid = |ch: &Chart| nalgebra::DMatrix::from_fn(n, n, |i, j| ch.l[i][j].mid());
    let tracking: Vec<(usize, usize)> = edges
        .iter()
        .copied()
        .filter(|&(v, wv)| {
            let y = lift.step_f(&at(&charts[v].c));
            let d = nalgebra::DVector::from_fn(n, |i, _| y[i] - charts[wv].c[i]);
            (lmid(&charts[wv]) * d).amax() <= 1.0
        })
        .collect();
    // one least-squares problem per parameter: unknowns D_v[·, k] stacked, rows L_w (D_w − A_v D_v − b_v)
    let rows = n * tracking.len().max(1);
    let mut d: Vec<Vec<Vec<f64>>> = vec![vec![vec![0.0; p]; n]; nv];
    for k in 0..p {
        let mut a = nalgebra::DMatrix::<f64>::zeros(rows, n * nv);
        let mut rhs = nalgebra::DVector::<f64>::zeros(rows);
        for (e, &(v, wv)) in tracking.iter().enumerate() {
            let jac = lift.jac_f(&at(&charts[v].c));
            let lw = lmid(&charts[wv]);
            let av = nalgebra::DMatrix::from_fn(n, n, |i, j| jac[i][j]);
            let bv = nalgebra::DVector::from_fn(n, |i, _| jac[i][n + k]);
            let la = &lw * &av;
            for i in 0..n {
                for j in 0..n {
                    a[(e * n + i, wv * n + j)] += lw[(i, j)];
                    a[(e * n + i, v * n + j)] -= la[(i, j)];
                }
            }
            let lb = &lw * bv;
            for i in 0..n {
                rhs[e * n + i] = lb[i];
            }
        }
        let sol = a.svd(true, true).solve(&rhs, 1e-12).ok()?;
        for v in 0..nv {
            for i in 0..n {
                d[v][i][k] = sol[v * n + i];
            }
        }
    }
    let lifted = charts
        .iter()
        .enumerate()
        .map(|(v, ch)| {
            let m: Vec<Vec<f64>> = (0..n + p)
                .map(|i| {
                    (0..n + p)
                        .map(|j| match (i < n, j < n) {
                            (true, true) => ch.m[i][j],
                            (true, false) => d[v][i][j - n] * w[j - n],
                            (false, true) => 0.0,
                            (false, false) => {
                                if i == j {
                                    w[i - n]
                                } else {
                                    0.0
                                }
                            }
                        })
                        .collect()
                })
                .collect();
            Chart::new(at(&ch.c), m, ch.u)?.with_fibre(p)
        })
        .collect::<Option<Vec<_>>>()?;
    Some((lifted, d))
}

/// Judge over the parameter box with parameter-following charts (proposition H′), splitting the box when needed; on
/// a half box the centres move to first order, c_v + D_v (λ₀′ − λ₀). (all proved, leaves, worst report, lifted
/// charts of the first leaf).
fn judge_follow(
    f: &Family,
    charts: &[Chart],
    edges: &[(usize, usize)],
    rules: &Rules,
    depth: usize,
) -> (bool, usize, Value, Vec<Value>) {
    if f.params.iter().all(|(lo, hi)| lo == hi) {
        let (ok, leaves, rep) = judge_box(f, charts, edges, rules, 0);
        return (ok, leaves, rep, vec![]);
    }
    let Some((lifted, d)) = follow_charts(f, charts, edges) else {
        return (false, 1, json!({"proved": false, "follow": "singular"}), vec![]);
    };
    let rep = judge(&f.lifted().map(), &lifted, edges, rules);
    if rep["proved"] == true {
        let leaf = json!({"family": f.to_json(), "charts": lifted.iter().map(|c| c.to_json()).collect::<Vec<_>>()});
        return (true, 1, rep, vec![leaf]);
    }
    let Some((a, b)) = f.split().filter(|_| depth > 0) else { return (false, 1, rep, vec![]) };
    let (lam0, _) = f.centre_halfwidths();
    let moved = |g: &Family| -> Option<Vec<Chart>> {
        let (l1, _) = g.centre_halfwidths();
        charts
            .iter()
            .enumerate()
            .map(|(v, ch)| {
                let c = (0..f.n)
                    .map(|i| ch.c[i] + (0..l1.len()).map(|k| d[v][i][k] * (l1[k] - lam0[k])).sum::<f64>())
                    .collect();
                Chart::new(c, ch.m.clone(), ch.u)
            })
            .collect()
    };
    let mut leaves = vec![];
    let mut count = 0;
    let mut worst = Value::Null;
    let mut h = f64::INFINITY;
    for g in [a, b] {
        let Some(cg) = moved(&g) else { return (false, count + 1, rep, vec![]) };
        let (ok, k, r, lv) = judge_follow(&g, &cg, edges, rules, depth - 1);
        count += k;
        if !ok {
            return (false, count, r, vec![]);
        }
        h = h.min(r["entropy_lower_bound"].as_f64().unwrap_or(0.0));
        worst = r;
        leaves.extend(lv);
    }
    worst["entropy_lower_bound"] = json!(h);
    (true, count, worst, leaves)
}

/// Snap-back search on the midpoint map; the chart set with the largest absolute margin (midpoint margin times
/// chart radius) is judged on the whole box.
fn search_one(f: &Family, rules: &Rules) -> Value {
    let mid = f.midpoint().map();
    let mut tried = vec![];
    for zs in &fixed_points(&mid, rules) {
        let Some((lams, vecs)) = eigen(&mid.jac_f(zs)) else {
            tried.push(json!({"fixed_point": zs, "skipped": "complex, repeated or unit eigenvalue"}));
            continue;
        };
        let u = lams.iter().filter(|l| l.abs() > 1.0).count();
        if u == 0 {
            tried.push(json!({"fixed_point": zs, "eigenvalues": lams, "skipped": "attracting"}));
            continue;
        }
        if u == 1 && zs.len() > 1 {
            // candidates in order of absolute margin; the first one that holds on the whole box is kept
            let found = homoclinic_found(&mid, zs, &lams, &vecs, rules);
            let mut first: Option<Value> = None;
            for (_, charts, edges, extra) in found {
                let (ok, leaves, rep, lifted) = judge_follow(f, &charts, &edges, rules, rules.param_depth);
                let r = json!({"proved": ok, "parameter_leaves": leaves, "report": rep, "search": extra,
                               "family": f.to_json(),
                               "charts": charts.iter().map(|c| c.to_json()).collect::<Vec<_>>(),
                               "lifted_leaves": lifted,
                               "edges": edges.iter().map(|(a, b)| json!([a, b])).collect::<Vec<_>>()});
                if ok {
                    return r;
                }
                first.get_or_insert(r);
            }
            if let Some(r) = first {
                tried.push(json!({"fixed_point": zs, "eigenvalues": lams, "homoclinic_midpoint_only": r["search"]}));
                continue;
            }
        }
        let chains = snap_back_chains(&mid, zs, rules);
        let mut best: Option<(f64, Vec<Chart>, Vec<(usize, usize)>, Value)> = None;
        let extended: Vec<Vec<Vec<f64>>> =
            chains.iter().take(rules.candidates).flat_map(|orb| pull_back(&mid, zs, orb)).collect();
        for orb in &extended {
            for r in radii_for(zs, &lams, &vecs, &orb[0], &rules.radii) {
                for &th in &rules.thetas {
                    let Some(charts) = snap_back_charts(&mid, zs, &vecs, u, orb, r, th) else { continue };
                    let edges = snap_back_edges(orb.len() - 1);
                    let rep = judge(&mid, &charts, &edges, rules);
                    if rep["proved"] != true {
                        continue;
                    }
                    let m = rep["edge_margins"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .map(|x| x.as_f64().unwrap())
                        .fold(f64::INFINITY, f64::min);
                    // Robustness to the parameter box scales with the absolute margin, so the
                    // midpoint margin is weighted by the chart radius.
                    let m = m * r;
                    if best.as_ref().is_none_or(|b| m > b.0) {
                        best = Some((
                            m,
                            charts,
                            edges,
                            json!({"fixed_point": zs, "eigenvalues": lams, "orbit": orb,
                                                               "radius": r, "theta": th, "midpoint_margin": m}),
                        ));
                    }
                }
            }
        }
        if let Some((_, charts, edges, extra)) = best {
            let (ok, leaves, rep, lifted) = judge_follow(f, &charts, &edges, rules, rules.param_depth);
            return json!({"proved": ok, "parameter_leaves": leaves, "report": rep, "search": extra,
                          "family": f.to_json(),
                          "charts": charts.iter().map(|c| c.to_json()).collect::<Vec<_>>(),
                          "lifted_leaves": lifted,
                          "edges": edges.iter().map(|(a, b)| json!([a, b])).collect::<Vec<_>>()});
        }
        tried.push(json!({"fixed_point": zs, "eigenvalues": lams, "chains": chains.len(),
                          "preimages": preimages(&mid, zs, rules).len()}));
    }
    json!({"proved": false, "tried": tried, "family": f.to_json()})
}

/// Search on a parameter box; a box whose certificate fails is split and each half searched again.
fn search_box(f: &Family, rules: &Rules, depth: usize, leaves: &mut Vec<Value>) -> bool {
    let r = search_one(f, rules);
    if r["proved"] == true {
        leaves.push(r);
        return true;
    }
    match (depth, f.split()) {
        (d, Some((a, b))) if d > 0 => {
            let ra = search_box(&a, rules, d - 1, leaves);
            let rb = search_box(&b, rules, d - 1, leaves);
            ra && rb
        }
        _ => {
            leaves.push(r);
            false
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Periodic orbits (period doubling): Krawczyk test for F^k − id over the parameter box.
// ---------------------------------------------------------------------------------------------------------------

/// Half-widths tried for the Krawczyk box around a floating periodic point.
const PERIODIC_RADII: [f64; 8] = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5];
/// Iterations used to find attracting periodic orbits of the midpoint map from the seed grid.
const PERIODIC_TRANSIENT: usize = 20_000;
/// Terms of the series that builds the Lyapunov matrix of a contracting monodromy.
const LYAPUNOV_TERMS: usize = 5_000;

fn ivmatmul(a: &[Vec<Iv>], b: &[Vec<Iv>]) -> Vec<Vec<Iv>> {
    let n = a.len();
    (0..n)
        .map(|i| (0..n).map(|j| (0..n).fold(Iv::point(0.0), |acc, k| acc.add(&a[i][k].mul(&b[k][j])))).collect())
        .collect()
}

/// Krawczyk test by multiple shooting: unknowns (z_0, …, z_{k−1}) ∈ X = Π (m_j + [−r, r]^n), equations
/// G_j = F(z_j) − z_{j+1 mod k}. K ⊂ int X proves a unique zero of G in X for every parameter of the box (the
/// parameters enter as intervals): a periodic orbit through the k boxes. No iterate of a box is ever formed, so
/// there is no wrapping. Returns the largest |K − m| / r if proved.
fn krawczyk_periodic<M: CoverMap>(map: &M, orbit: &[Vec<f64>], r: f64) -> Option<f64> {
    let k = orbit.len();
    let n = orbit[0].len();
    let nk = n * k;
    let xb: Vec<Vec<Iv>> = orbit.iter().map(|m| m.iter().map(|&c| Iv { lo: c - r, hi: c + r }).collect()).collect();
    // G at the centre (point intervals, interval parameters), and DG over X (block bidiagonal, cyclic)
    let mut gm: Vec<Iv> = Vec::with_capacity(nk);
    for j in 0..k {
        let pm: Vec<Iv> = orbit[j].iter().map(|&c| Iv::point(c)).collect();
        let fz = map.eval_iv(&pm);
        let nxt = &orbit[(j + 1) % k];
        for i in 0..n {
            gm.push(fz[i].sub(&Iv::point(nxt[i])));
        }
    }
    let dfx: Vec<Vec<Vec<Iv>>> = xb.iter().map(|x| map.jac_box_iv(x)).collect();
    // floating DG at the centre and its inverse Y
    let mut dgf = nalgebra::DMatrix::<f64>::zeros(nk, nk);
    for j in 0..k {
        let jf = map.jac_f(&orbit[j]);
        let jn = (j + 1) % k;
        for a in 0..n {
            for b in 0..n {
                dgf[(j * n + a, j * n + b)] += jf[a][b];
            }
            dgf[(j * n + a, jn * n + a)] -= 1.0;
        }
    }
    let y = dgf.try_inverse()?;
    // entry (row, col) of DG over X as an interval
    let dg = |row: usize, col: usize| -> Iv {
        let (j, a) = (row / n, row % n);
        let (l, b) = (col / n, col % n);
        let mut v = Iv::point(0.0);
        if l == j {
            v = v.add(&dfx[j][a][b]);
        }
        if l == (j + 1) % k && a == b {
            v = v.sub(&Iv::point(1.0));
        }
        v
    };
    let dgx: Vec<Vec<Iv>> = (0..nk).map(|row| (0..nk).map(|col| dg(row, col)).collect()).collect();
    let rad = Iv { lo: -r, hi: r };
    let mut worst: f64 = 0.0;
    for i in 0..nk {
        let mi = orbit[i / n][i % n];
        let mut ki = Iv::point(mi);
        for jj in 0..nk {
            ki = ki.sub(&Iv::point(y[(i, jj)]).mul(&gm[jj]));
        }
        for jj in 0..nk {
            let mut c = Iv::point(if i == jj { 1.0 } else { 0.0 });
            for l in 0..nk {
                if y[(i, l)] != 0.0 {
                    c = c.sub(&Iv::point(y[(i, l)]).mul(&dgx[l][jj]));
                }
            }
            ki = ki.add(&c.mul(&rad));
        }
        if !(ki.lo > mi - r && ki.hi < mi + r) {
            return None;
        }
        worst = worst.max((ki.lo - mi).abs().max((ki.hi - mi).abs()) / r);
    }
    Some(worst)
}

/// Discrete Lyapunov test: X = Σ_j (Mᵀ)^j M^j from the floating monodromy M (if the series converges), then
/// −(AᵀXA − X) ≻ 0 for every A of the interval matrix, by Gershgorin with outward rounding. Proves that every A
/// of the hull is a contraction in the X-norm, hence spectral radius < 1.
fn lyapunov_contracts(mf: &nalgebra::DMatrix<f64>, a: &[Vec<Iv>]) -> bool {
    let n = mf.nrows();
    let mut x = nalgebra::DMatrix::<f64>::identity(n, n);
    let mut p = mf.clone();
    for _ in 0..LYAPUNOV_TERMS {
        let t = p.transpose() * &p;
        let small = t.amax() < 1e-14 * x.amax();
        x += t;
        if small {
            break;
        }
        p = mf * p;
        if !p.amax().is_finite() || p.amax() > 1e12 {
            return false;
        }
    }
    let xi: Vec<Vec<Iv>> = (0..n).map(|i| (0..n).map(|j| Iv::point(x[(i, j)])).collect()).collect();
    let at: Vec<Vec<Iv>> = (0..n).map(|i| (0..n).map(|j| a[j][i]).collect()).collect();
    let q = ivmatmul(&ivmatmul(&at, &xi), a);
    (0..n).all(|i| {
        let d = xi[i][i].sub(&q[i][i]);
        let off: f64 = (0..n)
            .filter(|&j| j != i)
            .map(|j| {
                let v = xi[i][j].sub(&q[i][j]);
                v.lo.abs().max(v.hi.abs())
            })
            .sum();
        d.lo > off
    })
}

/// Attracting periodic points of exact period k of the midpoint map (iterating from the seed grid).
fn periodic_points<M: CoverMap>(map: &M, k: usize, rules: &Rules) -> Vec<Vec<f64>> {
    let n = map.dim();
    let g = rules.seed_grid.min(12);
    let mut out: Vec<Vec<f64>> = vec![];
    let total = g.pow(n as u32);
    for idx in 0..total {
        let mut z: Vec<f64> = (0..n)
            .map(|d| {
                let t = (idx / g.pow(d as u32)) % g;
                -rules.seed_box + 2.0 * rules.seed_box * (t as f64 + 0.5) / g as f64
            })
            .collect();
        let mut ok = true;
        for _ in 0..PERIODIC_TRANSIENT {
            z = map.step_f(&z);
            if z.iter().any(|t| !t.is_finite() || t.abs() > 1e6) {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        let mut w = z.clone();
        for _ in 0..k {
            w = map.step_f(&w);
        }
        let back = (0..n).map(|i| (w[i] - z[i]).abs()).fold(0.0, f64::max);
        let mut v = z.clone();
        let mut prime = true;
        for d in 1..k {
            v = map.step_f(&v);
            if k % d == 0 && (0..n).map(|i| (v[i] - z[i]).abs()).fold(0.0, f64::max) < 1e-6 {
                prime = false;
            }
        }
        if back < 1e-9 && prime && !out.iter().any(|o| (0..n).map(|i| (o[i] - z[i]).abs()).fold(0.0, f64::max) < 1e-6) {
            out.push(z);
        }
    }
    out
}

/// Certified periodic orbit of prime period k (prime period from pairwise disjoint boxes around the k points),
/// for every parameter of the box; it is proved attracting when ‖V⁻¹ D(F^k)(X) V‖_∞ < 1 (V the eigenbasis of the
/// floating monodromy, D(F^k)(X) the interval product of DF over the k boxes), or else by a discrete Lyapunov
/// matrix (complex multipliers).
fn periodic_one(f: &Family, k: usize, rules: &Rules) -> Value {
    let mid = f.midpoint().map();
    let map = f.map();
    for z in periodic_points(&mid, k, rules) {
        let n = z.len();
        let mut orbit = vec![z.clone()];
        for _ in 1..k {
            let next = mid.step_f(orbit.last().unwrap());
            orbit.push(next);
        }
        let mut exists: Option<Value> = None;
        for &r in &PERIODIC_RADII {
            let Some(q) = krawczyk_periodic(&map, &orbit, r) else { continue };
            // the k boxes must be pairwise disjoint for prime period k
            let disjoint = (0..k).all(|a| {
                (a + 1..k).all(|b| (0..n).any(|i| (orbit[a][i] - orbit[b][i]).abs() > 2.0 * r * (1.0 + 1e-9)))
            });
            if !disjoint {
                continue;
            }
            // attraction: ‖V⁻¹ DF(X_{k−1}) ⋯ DF(X_0) V‖_∞ < 1, V the eigenbasis of the floating monodromy
            let xb: Vec<Vec<Iv>> =
                orbit.iter().map(|m| m.iter().map(|&c| Iv { lo: c - r, hi: c + r }).collect()).collect();
            let mut dx: Vec<Vec<Iv>> =
                (0..n).map(|i| (0..n).map(|j| Iv::point(if i == j { 1.0 } else { 0.0 })).collect()).collect();
            let mut df = nalgebra::DMatrix::<f64>::identity(n, n);
            for j in 0..k {
                dx = ivmatmul(&map.jac_box_iv(&xb[j]), &dx);
                df = mat(&mid.jac_f(&orbit[j])) * df;
            }
            let attracting = eigen(&(0..n).map(|i| (0..n).map(|j| df[(i, j)]).collect()).collect::<Vec<_>>())
                .and_then(|(_, vecs)| {
                    let v = nalgebra::DMatrix::from_fn(n, n, |i, j| vecs[j][i]);
                    let vi = v.clone().try_inverse()?;
                    let vi_iv: Vec<Vec<Iv>> = (0..n).map(|i| (0..n).map(|j| Iv::point(vi[(i, j)])).collect()).collect();
                    let v_iv: Vec<Vec<Iv>> = (0..n).map(|i| (0..n).map(|j| Iv::point(v[(i, j)])).collect()).collect();
                    let a = ivmatmul(&ivmatmul(&vi_iv, &dx), &v_iv);
                    let norm = (0..n)
                        .map(|i| (0..n).map(|j| a[i][j].lo.abs().max(a[i][j].hi.abs())).sum::<f64>())
                        .fold(0.0, f64::max);
                    Some(norm < 1.0)
                })
                .unwrap_or(false)
                || lyapunov_contracts(&df, &dx);
            let rep = json!({"proved": true, "period": k, "orbit": orbit, "radius": r, "krawczyk_ratio": q,
                             "attracting_proved": attracting, "family": f.to_json()});
            // smaller boxes bound D(F^k) more tightly: keep looking for a proof of attraction
            if attracting {
                return rep;
            }
            exists.get_or_insert(rep);
        }
        if let Some(rep) = exists {
            return rep;
        }
    }
    json!({"proved": false, "period": k, "family": f.to_json()})
}

fn periodic_box(f: &Family, k: usize, rules: &Rules, depth: usize, leaves: &mut Vec<Value>) -> bool {
    let r = periodic_one(f, k, rules);
    if r["proved"] == true {
        leaves.push(r);
        return true;
    }
    match (depth, f.split()) {
        (d, Some((a, b))) if d > 0 => {
            let ra = periodic_box(&a, k, rules, d - 1, leaves);
            let rb = periodic_box(&b, k, rules, d - 1, leaves);
            ra && rb
        }
        _ => {
            leaves.push(r);
            false
        }
    }
}

/// JSON command `poly_cover`.
/// - task "search": {"family": …, "split_depth": k (optional, default 0)} → certificates covering the box: a
///   transverse homoclinic orbit of a saddle with one unstable direction, else a snap-back repeller;
/// - task "periodic": {"family": …, "period": k, "split_depth": …} → an orbit of prime period k for every
///   parameter of each box (Krawczyk by multiple shooting), and whether it is proved attracting;
/// - task "verify": {"family": …, "charts": […], "edges": […]} → judge only (the box is split when needed).
pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = rules();
    let fam = Family::from_json(&d["family"])?;
    match d["task"].as_str().ok_or("poly_cover: task missing (search | periodic | verify)")? {
        "search" => {
            let depth = d["split_depth"].as_u64().unwrap_or(0) as usize;
            let mut leaves = vec![];
            let ok = search_box(&fam, &rules, depth, &mut leaves);
            let h = leaves
                .iter()
                .map(|l| l["report"]["entropy_lower_bound"].as_f64().unwrap_or(0.0))
                .fold(f64::INFINITY, f64::min);
            Ok(json!({"proved": ok, "entropy_lower_bound": if ok { h } else { 0.0 }, "boxes": leaves,
                      "rules": {"radii": rules.radii, "seed_box": rules.seed_box, "seed_grid": rules.seed_grid,
                                "start_radii": rules.start_radii, "chain_max": rules.chain_max,
                                "depth": rules.depth, "param_depth": rules.param_depth}}))
        }
        "periodic" => {
            let k =
                d["period"].as_u64().filter(|k| (1..=64).contains(k)).ok_or("poly_cover: period (1 to 64)")? as usize;
            let depth = d["split_depth"].as_u64().unwrap_or(0) as usize;
            let mut leaves = vec![];
            let ok = periodic_box(&fam, k, &rules, depth, &mut leaves);
            let attracting = leaves.iter().all(|l| l["attracting_proved"] == true);
            Ok(json!({"proved": ok, "period": k, "attracting_proved": ok && attracting, "boxes": leaves}))
        }
        "verify" => {
            let charts = d["charts"]
                .as_array()
                .ok_or("poly_cover: charts missing")?
                .iter()
                .map(Chart::from_json)
                .collect::<Result<Vec<_>, String>>()?;
            // charts of the lifted map (x, λ) ↦ (F(x; λ), λ) carry the free parameters as fibre coordinates
            let p = fam.free().len();
            let lifted = charts.iter().any(|c| c.fibre > 0);
            if lifted && charts.iter().any(|c| c.c.len() != fam.n + p || c.fibre != p) {
                return Err("poly_cover: lifted chart dimension or fibre".into());
            }
            if !lifted && charts.iter().any(|c| c.c.len() != fam.n) {
                return Err("poly_cover: chart dimension".into());
            }
            let edges = d["edges"]
                .as_array()
                .ok_or("poly_cover: edges missing")?
                .iter()
                .map(|e| match (e[0].as_u64(), e[1].as_u64()) {
                    (Some(a), Some(b)) if (a as usize) < charts.len() && (b as usize) < charts.len() => {
                        Ok((a as usize, b as usize))
                    }
                    _ => Err("poly_cover: edge [v, w]".to_string()),
                })
                .collect::<Result<Vec<_>, String>>()?;
            if lifted {
                // the λ-range of every chart must contain the parameter box
                let (lam0, w) = fam.centre_halfwidths();
                let inside = charts.iter().all(|c| {
                    (0..p).all(|k| {
                        let i = fam.n + k;
                        c.c[i] == lam0[k]
                            && c.m[i].iter().enumerate().all(|(j, &x)| if j == i { x >= w[k] } else { x == 0.0 })
                    })
                });
                if !inside {
                    return Err("poly_cover: lifted charts do not cover the parameter box".into());
                }
                let rep = judge(&fam.lifted().map(), &charts, &edges, &rules);
                return Ok(json!({"proved": rep["proved"], "parameter_leaves": 1, "report": rep}));
            }
            let (ok, leaves, rep) = judge_box(&fam, &charts, &edges, &rules, rules.param_depth);
            Ok(json!({"proved": ok, "parameter_leaves": leaves, "report": rep}))
        }
        t => Err(format!("poly_cover: unknown task {t}")),
    }
}
