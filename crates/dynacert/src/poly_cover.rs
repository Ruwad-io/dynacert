//! Certified topological chaos of polynomial maps over a box of parameters (THEORIE-GD, theorem C).
//!
//! The map. F(x; λ) = (F_1, …, F_n), each F_i a sparse polynomial in the state x ∈ R^n and the parameters
//! λ ∈ R^p with rational coefficients; λ ranges over a box Λ = Π [lo_k, hi_k]. Example (a test, not code):
//! gradient descent with a large step on a small network, reduced exactly to polynomial coordinates.
//!
//! The certificate is the one of `learning_cover` (same judge, same search): parallelepipeds with u unstable
//! coordinates, covering relations (M) and (S) of Zgliczyński–Gidea proved with outward-rounded intervals, pairwise
//! disjoint boxes, h_top(F(·; λ)) ≥ log ρ(A) for every λ ∈ Λ. A box Λ that is not proved is split along its widest
//! parameter. This module only supplies the map (`CoverMap`) and its parameter box; the judge and the snap-back
//! search are the generic functions of `learning_cover`.
use crate::arith::{Iv, Num};
use crate::learning_cover::{
    eigen, fixed_points, judge, preimages, snap_back_chains, snap_back_charts, snap_back_edges, Chart, CoverMap, Rules,
};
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
            let (ok, leaves, rep) = judge_box(f, &charts, &edges, rules, rules.param_depth);
            return json!({"proved": ok, "parameter_leaves": leaves, "report": rep, "search": extra,
                          "family": f.to_json(),
                          "charts": charts.iter().map(|c| c.to_json()).collect::<Vec<_>>(),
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

/// JSON command `poly_cover`.
/// - task "search": {"family": …, "split_depth": k (optional, default 0)} → snap-back certificates covering the box;
/// - task "verify": {"family": …, "charts": […], "edges": […]} → judge only (the box is split when needed).
pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = rules();
    let fam = Family::from_json(&d["family"])?;
    match d["task"].as_str().ok_or("poly_cover: task missing (search | verify)")? {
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
        "verify" => {
            let charts = d["charts"]
                .as_array()
                .ok_or("poly_cover: charts missing")?
                .iter()
                .map(Chart::from_json)
                .collect::<Result<Vec<_>, String>>()?;
            if charts.iter().any(|c| c.c.len() != fam.n) {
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
            let (ok, leaves, rep) = judge_box(&fam, &charts, &edges, &rules, rules.param_depth);
            Ok(json!({"proved": ok, "parameter_leaves": leaves, "report": rep}))
        }
        t => Err(format!("poly_cover: unknown task {t}")),
    }
}
