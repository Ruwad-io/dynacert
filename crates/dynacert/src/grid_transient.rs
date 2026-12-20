//! Certified transient stability of lossless power networks (pistes THEORIE-RESEAUX-ELECTRIQUES, GR-1 to GR-4).
//!
//! Network: nodes with inertia M_i > 0 (generators) or M_i = 0 (first-order, frequency-dependent loads), damping
//! D_i > 0, injections P_i; lines e = (i, j) with susceptance B_e > 0 (voltage magnitudes already folded in):
//!   M_i θ̈_i + D_i θ̇_i = P_i − Σ_e A_ie B_e sin(θ_i − θ_j).
//! Energy E = ½ Σ M ω² + V, V(θ) = Σ_e h_e(x_e), h_e(x) = −B_e cos x − f_e x for any exact flow f with A f = P.
//!
//! What is proved (each result goes through directed rounding or rationals; floating point only proposes):
//! - GR-4: the pre-fault equilibrium lies in an explicit box X (M-matrix bound on the reduced weighted Laplacian);
//! - GR-1/GR-2: V ≥ c on the boundary of the box Π = {x_e ∈ [−π − a_e, π − a_e]} (a = proposed post-fault
//!   equilibrium), by one exact flow per face; the flows are the classical one and cycle-space corrections proposed
//!   by an LP (dynacert::lp, elastic form), each re-judged edge by edge;
//! - GR-3 / GR-3b: a lower bound T on the critical clearing time of each fault (energy-injection rate, and the
//!   "fault energy" form, which gives T = ∞ when the fault leaves the injections unchanged and the margin allows).
//! A floating-point simulation (RK4, bisection on the clearing time) is reported next to T for comparison; it
//! proves nothing.
//!
//! Written on 2026-12-20 (thread « Certifier la stabilité des réseaux électriques »).
use crate::arith::{Iv, Num};
use crate::lp::{self, Engine, Form, LpProblem, Status};
use nalgebra::{DMatrix, DVector};
use rug::Rational;
use serde_json::{json, Value};
use std::collections::VecDeque;
use std::time::Instant;

/// Fixed settings (REGLES-CODE §2); the report returns them.
#[derive(Clone, Debug)]
pub struct Rules {
    /// Newton iterations for the equilibria (quadratic convergence from the DC start: 60 is ample)
    pub newton_iterations: usize,
    /// Newton stops when max |F| ≤ this × (1 + max |P|)
    pub newton_tolerance: f64,
    /// GR-4: attempts at the enclosure radius (each multiplies it by 4)
    pub enclosure_tries: usize,
    /// GR-2 proposer: sample points per edge in the LP
    pub samples_per_edge: usize,
    /// GR-2 proposer: at most this many face LPs (the weakest face is improved each round)
    pub dual_rounds: usize,
    /// one-variable minimum: pieces of the interval fallback when the critical point cannot be isolated
    pub fallback_pieces: usize,
    /// GR-3: pieces of the Riemann lower sum of ∫ dk / Ψ(k)
    pub riemann_pieces: usize,
    /// simulation: time step = this × the fastest time scale of the network
    pub sim_step_factor: f64,
    /// simulation: time after clearing before the verdict "no slip seen"
    pub sim_horizon: f64,
    /// simulation: bracket [0, cct_max] of the clearing time and bisection steps
    pub cct_max: f64,
    pub cct_bisection_steps: usize,
    /// GR-3c: step = this × the fastest mechanical time scale √(M_i / Σ_e B_e); halved on a failed step
    pub displacement_step_factor: f64,
    /// GR-3c: at most this many steps of the comparison system
    pub displacement_max_steps: usize,
}

impl Rules {
    pub fn standard() -> Self {
        Rules {
            newton_iterations: 60,
            newton_tolerance: 1e-13,
            enclosure_tries: 12,
            samples_per_edge: 24,
            dual_rounds: 200,
            fallback_pieces: 512,
            riemann_pieces: 4000,
            sim_step_factor: 0.1,
            sim_horizon: 20.0,
            cct_max: 5.0,
            cct_bisection_steps: 22,
            displacement_step_factor: 0.01,
            displacement_max_steps: 400_000,
        }
    }
    fn to_json(&self) -> Value {
        json!({"newton_iterations": self.newton_iterations, "newton_tolerance": self.newton_tolerance,
               "enclosure_tries": self.enclosure_tries, "samples_per_edge": self.samples_per_edge,
               "dual_rounds": self.dual_rounds, "fallback_pieces": self.fallback_pieces,
               "riemann_pieces": self.riemann_pieces, "sim_step_factor": self.sim_step_factor,
               "sim_horizon": self.sim_horizon, "cct_max": self.cct_max,
               "cct_bisection_steps": self.cct_bisection_steps,
               "displacement_step_factor": self.displacement_step_factor,
               "displacement_max_steps": self.displacement_max_steps})
    }
}

/// Node data and the union edge list (pairs); a scenario gives B (one value per pair, 0 = absent) and P.
#[derive(Clone, Debug)]
pub struct Grid {
    pub m: Vec<f64>,
    pub d: Vec<f64>,
    pub pairs: Vec<(usize, usize)>,
}

#[derive(Clone, Debug)]
pub struct Data {
    pub b: Vec<f64>,
    pub p: Vec<f64>,
}

impl Grid {
    fn n(&self) -> usize {
        self.m.len()
    }
}

/// Rotating frame: ω_s = Σ P / Σ D (exact) and the shifted injections P − D ω_s (exact, sum zero).
fn frame(g: &Grid, p: &[f64]) -> (Rational, Vec<Rational>) {
    let q = |x: f64| Rational::from_f64(x).expect("finite");
    let sp: Rational = p.iter().map(|&x| q(x)).sum();
    let sd: Rational = g.d.iter().map(|&x| q(x)).sum();
    let w = Rational::from(&sp / &sd);
    let ps = p.iter().zip(&g.d).map(|(&pi, &di)| q(pi) - q(di) * &w).collect();
    (w, ps)
}

/// Active edges (B > 0) of a scenario.
fn active(g: &Grid, b: &[f64]) -> Vec<usize> {
    (0..g.pairs.len()).filter(|&e| b[e] > 0.0).collect()
}

fn connected(n: usize, g: &Grid, act: &[usize]) -> bool {
    let mut adj = vec![vec![]; n];
    for &e in act {
        let (i, j) = g.pairs[e];
        adj[i].push(j);
        adj[j].push(i);
    }
    let mut seen = vec![false; n];
    let mut q = VecDeque::from([0usize]);
    seen[0] = true;
    let mut k = 1;
    while let Some(i) = q.pop_front() {
        for &j in &adj[i] {
            if !seen[j] {
                seen[j] = true;
                k += 1;
                q.push_back(j);
            }
        }
    }
    k == n
}

/// Reduced weighted Laplacian (node 0 grounded), dense.
fn laplacian(g: &Grid, act: &[usize], w: &[f64]) -> DMatrix<f64> {
    let n = g.n();
    let mut l = DMatrix::zeros(n - 1, n - 1);
    for (k, &e) in act.iter().enumerate() {
        let (i, j) = g.pairs[e];
        let we = w[k];
        if i > 0 {
            l[(i - 1, i - 1)] += we;
        }
        if j > 0 {
            l[(j - 1, j - 1)] += we;
        }
        if i > 0 && j > 0 {
            l[(i - 1, j - 1)] -= we;
            l[(j - 1, i - 1)] -= we;
        }
    }
    l
}

fn mismatch(g: &Grid, act: &[usize], b: &[f64], p: &[f64], th: &[f64]) -> Vec<f64> {
    let mut f = p.to_vec();
    for &e in act {
        let (i, j) = g.pairs[e];
        let s = b[e] * (th[i] - th[j]).sin();
        f[i] -= s;
        f[j] += s;
    }
    f
}

/// Search layer: equilibrium of the shifted data by Newton from the DC solution (node 0 at angle 0).
fn equilibrium(g: &Grid, act: &[usize], b: &[f64], p: &[f64], r: &Rules) -> Option<Vec<f64>> {
    let n = g.n();
    let wb: Vec<f64> = act.iter().map(|&e| b[e]).collect();
    let rhs = DVector::from_iterator(n - 1, p[1..].iter().cloned());
    let x0 = laplacian(g, act, &wb).lu().solve(&rhs)?;
    let mut th = vec![0.0; n];
    th[1..].copy_from_slice(x0.as_slice());
    let scale = 1.0 + p.iter().fold(0.0f64, |a, x| a.max(x.abs()));
    for _ in 0..r.newton_iterations {
        let f = mismatch(g, act, b, p, &th);
        if f.iter().fold(0.0f64, |a, x| a.max(x.abs())) <= r.newton_tolerance * scale {
            return Some(th);
        }
        let w: Vec<f64> = act.iter().map(|&e| b[e] * (th[g.pairs[e].0] - th[g.pairs[e].1]).cos()).collect();
        let dx = laplacian(g, act, &w).lu().solve(&DVector::from_iterator(n - 1, f[1..].iter().cloned()))?;
        for i in 1..n {
            th[i] += dx[i - 1];
        }
    }
    let f = mismatch(g, act, b, p, &th);
    (f.iter().fold(0.0f64, |a, x| a.max(x.abs())) <= 1e3 * r.newton_tolerance * scale).then_some(th)
}

fn iv(x: f64) -> Iv {
    Iv::point(x)
}

/// Interval of a quantity known to be ≥ 0 (a square or a product of non-negative factors): clip the lower end.
fn nonneg(x: Iv) -> Iv {
    Iv { lo: x.lo.max(0.0), hi: x.hi.max(0.0) }
}

/// GR-4: box X = θ̃ ± ρ (node 0 exact) holding an equilibrium of the exact shifted data, or None.
fn enclose(g: &Grid, act: &[usize], b: &[f64], pq: &[Rational], th: &[f64], r: &Rules) -> Option<(f64, Vec<Iv>)> {
    let n = g.n();
    let xt: Vec<Iv> = act.iter().map(|&e| iv(th[g.pairs[e].0]).sub(&iv(th[g.pairs[e].1]))).collect();
    let mut res: Vec<Iv> = pq.iter().map(Iv::from_q).collect();
    for (k, &e) in act.iter().enumerate() {
        let (i, j) = g.pairs[e];
        let s = iv(b[e]).mul(&xt[k].sin());
        res[i] = res[i].sub(&s);
        res[j] = res[j].add(&s);
    }
    let rn = res[1..].iter().fold(0.0f64, |a, x| a.max(x.lo.abs()).max(x.hi.abs()));
    let w: Vec<f64> = act.iter().map(|&e| b[e] * (th[g.pairs[e].0] - th[g.pairs[e].1]).cos()).collect();
    let v = laplacian(g, act, &w).lu().solve(&DVector::from_element(n - 1, 1.0))?;
    let mut vv = vec![0.0; n];
    for i in 1..n {
        if !(v[i - 1] > 0.0) {
            return None;
        }
        vv[i] = v[i - 1];
    }
    let vmax = vv.iter().fold(0.0f64, |a, &x| a.max(x));
    let half_pi = Iv::pi().mul(&iv(0.5)).lo;
    let mut rho = (4.0 * vmax * rn).max(1e-14 * (1.0 + th.iter().fold(0.0f64, |a, x| a.max(x.abs()))));
    for _ in 0..r.enclosure_tries {
        let r2 = iv(2.0).mul(&iv(rho));
        let mut ok = true;
        let mut s = vec![Iv::zero(); n];
        for (k, &e) in act.iter().enumerate() {
            let (i, j) = g.pairs[e];
            let xr = Iv { lo: xt[k].sub(&r2).lo, hi: xt[k].add(&r2).hi };
            if !(xr.lo.abs().max(xr.hi.abs()) < half_pi) {
                ok = false;
                break;
            }
            let we = iv(b[e]).mul(&xr.cos());
            let dv = iv(vv[i]).sub(&iv(vv[j]));
            let t = we.mul(&dv);
            s[i] = s[i].add(&t);
            s[j] = s[j].sub(&t);
        }
        if ok {
            let smin = s[1..].iter().fold(f64::INFINITY, |a, x| a.min(x.lo));
            if smin > 0.0 {
                let need = iv(vmax).mul(&iv(rn)).div_pos(&iv(smin)).hi;
                if need <= rho {
                    let th_box = (0..n).map(|i| {
                        if i == 0 {
                            iv(0.0)
                        } else {
                            iv(th[i]).sub(&iv(rho)).hull(&iv(th[i]).add(&iv(rho)))
                        }
                    });
                    return Some((rho, th_box.collect()));
                }
                rho = rho.max(2.0 * need);
                continue;
            }
        }
        rho *= 4.0;
    }
    None
}

/// Lower bound of min over [l, u] of h(x) = −B cos x − f x (B > 0): end points, and the local minima
/// asin(f/B) + 2πk isolated by a verified sign change of h' inside (−π/2, π/2); interval fallback otherwise.
fn edge_min(bq: f64, f: &Rational, l: f64, u: f64, r: &Rules) -> f64 {
    let fi = Iv::from_q(f);
    let h = |x: Iv| iv(bq).mul(&x.cos()).neg().sub(&fi.mul(&x));
    let dh = |x: f64| iv(bq).mul(&iv(x).sin()).sub(&fi);
    let mut lo = h(iv(l)).lo.min(h(iv(u)).lo);
    let ratio = f.to_f64() / bq;
    let mut isolated = None;
    if ratio.abs() < 1.0 - 1e-9 {
        let x0 = ratio.asin();
        for d in [1e-13, 1e-10, 1e-7, 1e-4] {
            let dd = d * (1.0 + x0.abs());
            let (a, c) = (x0 - dd, x0 + dd);
            // Keep the original strict inner bound, deliberately rounded down from π/2.
            const INNER_LIMIT: f64 = 15_707.0 / 10_000.0;
            if a > -INNER_LIMIT && c < INNER_LIMIT && dh(a).hi < 0.0 && dh(c).lo > 0.0 {
                isolated = Some(Iv { lo: a, hi: c });
                break;
            }
        }
    } else if ratio.abs() > 1.0 + 1e-9 {
        isolated = Some(Iv { lo: 0.0, hi: -1.0 }); // h' of constant sign: end points only
    }
    match isolated {
        Some(x0) if x0.lo <= x0.hi => {
            let tp = crate::flow::two_pi();
            let k0 = ((l - x0.hi) / std::f64::consts::TAU).floor() as i64 - 1;
            let k1 = ((u - x0.lo) / std::f64::consts::TAU).ceil() as i64 + 1;
            for k in k0..=k1 {
                let xk = x0.add(&tp.mul(&iv(k as f64)));
                let (a, c) = (xk.lo.max(l), xk.hi.min(u));
                if a <= c {
                    lo = lo.min(h(Iv { lo: a, hi: c }).lo);
                }
            }
            lo
        }
        Some(_) => lo,
        None => {
            let np = r.fallback_pieces;
            for k in 0..np {
                let a = l + (u - l) * (k as f64) / (np as f64);
                let c = if k + 1 == np { u } else { l + (u - l) * ((k + 1) as f64) / (np as f64) };
                lo = lo.min(h(Iv { lo: a.min(c), hi: c.max(a) }).lo);
            }
            lo
        }
    }
}

fn h_point(bq: f64, f: &Rational, x: Iv) -> Iv {
    iv(bq).mul(&x.cos()).neg().sub(&Iv::from_q(f).mul(&x))
}

/// Spanning tree (BFS from node 0) of the active edges: exact flow correction, and fundamental cycles.
struct Tree {
    /// for each node ≠ 0: (parent edge index in `act`, sign A_{node, edge})
    up: Vec<Option<(usize, i32)>>,
    order: Vec<usize>,
    /// fundamental cycles: list of (index in `act`, sign)
    cycles: Vec<Vec<(usize, i32)>>,
}

fn tree(g: &Grid, act: &[usize]) -> Tree {
    let n = g.n();
    let mut adj = vec![vec![]; n];
    for (k, &e) in act.iter().enumerate() {
        let (i, j) = g.pairs[e];
        adj[i].push((j, k));
        adj[j].push((i, k));
    }
    let mut up = vec![None; n];
    let mut parent = vec![usize::MAX; n];
    let mut depth = vec![0usize; n];
    let mut seen = vec![false; n];
    let mut in_tree = vec![false; act.len()];
    let mut order = vec![0];
    seen[0] = true;
    let mut q = VecDeque::from([0usize]);
    while let Some(i) = q.pop_front() {
        for &(j, k) in &adj[i] {
            if !seen[j] {
                seen[j] = true;
                parent[j] = i;
                depth[j] = depth[i] + 1;
                let sign = if g.pairs[act[k]].0 == j { 1 } else { -1 };
                up[j] = Some((k, sign));
                in_tree[k] = true;
                order.push(j);
                q.push_back(j);
            }
        }
    }
    let mut cycles = vec![];
    for (k, &e) in act.iter().enumerate() {
        if in_tree[k] {
            continue;
        }
        // cycle: edge k from i to j, then the tree path from j back to i
        let (i, j) = g.pairs[e];
        let mut cyc = vec![(k, 1)];
        let (mut a, mut c) = (j, i);
        let mut tail = vec![];
        while a != c {
            if depth[a] >= depth[c] {
                let (ke, s) = up[a].expect("tree");
                // walking from a to its parent: traversal sign +1 if the edge goes a → parent
                cyc.push((ke, s));
                a = parent[a];
            } else {
                let (ke, s) = up[c].expect("tree");
                // the path enters c from its parent (walking parent → c): traversal sign −s
                tail.push((ke, -s));
                c = parent[c];
            }
        }
        tail.reverse();
        cyc.extend(tail);
        cycles.push(cyc);
    }
    Tree { up, order, cycles }
}

/// Exact flow f with A f = P (rationals): f̃ (floating point, rounded) corrected on the spanning tree.
fn exact_flow(g: &Grid, act: &[usize], pq: &[Rational], ft: &[f64], t: &Tree) -> Vec<Rational> {
    let mut f: Vec<Rational> = ft.iter().map(|&x| Rational::from_f64(x).expect("finite")).collect();
    let mut acc: Vec<Rational> = pq.to_vec();
    for (k, &e) in act.iter().enumerate() {
        let (i, j) = g.pairs[e];
        acc[i] -= &f[k];
        acc[j] += &f[k];
    }
    for &v in t.order.iter().rev() {
        if let Some((k, s)) = t.up[v] {
            // A_{v,k} g = acc_v  ⇒  g = s · acc_v
            let gk = if s == 1 { acc[v].clone() } else { Rational::from(-&acc[v]) };
            let (i, j) = g.pairs[act[k]];
            acc[i] -= &gk;
            acc[j] += &gk;
            f[k] += gk;
        }
    }
    debug_assert!(acc.iter().all(|x| x.cmp0() == std::cmp::Ordering::Equal));
    f
}

/// Per-face lower bounds for one flow: (m_lo = lower bound of min_Π V, betas[2k] lower face, betas[2k+1] upper).
fn face_bounds(bk: &[f64], f: &[Rational], l: &[f64], u: &[f64], r: &Rules) -> (f64, Vec<f64>) {
    let ne = bk.len();
    let mins: Vec<f64> = (0..ne).map(|k| edge_min(bk[k], &f[k], l[k], u[k], r)).collect();
    let total = mins.iter().fold(Iv::zero(), |a, &x| a.add(&iv(x)));
    let mut betas = vec![0.0; 2 * ne];
    for k in 0..ne {
        let rest = total.sub(&iv(mins[k]));
        betas[2 * k] = rest.add(&h_point(bk[k], &f[k], iv(l[k]))).lo;
        betas[2 * k + 1] = rest.add(&h_point(bk[k], &f[k], iv(u[k]))).lo;
    }
    (total.lo, betas)
}

/// GR-2 proposer: LP over cycle corrections y (elastic form of the single LP builder), face (k, side).
fn face_lp(bk: &[f64], f0: &[f64], l: &[f64], u: &[f64], t: &Tree, face: usize, r: &Rules) -> Option<Vec<f64>> {
    let ne = bk.len();
    let (kf, upper) = (face / 2, face % 2 == 1);
    let mut through: Vec<Vec<(usize, i32)>> = vec![vec![]; ne];
    for (q, c) in t.cycles.iter().enumerate() {
        for &(k, s) in c {
            through[k].push((q, s));
        }
    }
    let ns = r.samples_per_edge.max(2);
    let bmax = bk.iter().fold(0.0f64, |a, &x| a.max(x));
    let (mut lm, mut psi, mut cell) = (vec![], vec![], vec![]);
    for k in 0..ne {
        let pts: Vec<f64> = if k == kf {
            vec![if upper { u[k] } else { l[k] }]
        } else {
            (0..ns).map(|j| l[k] + (u[k] - l[k]) * (j as f64) / ((ns - 1) as f64)).collect()
        };
        let hv: Vec<f64> = pts.iter().map(|&x| -bk[k] * x.cos() - f0[k] * x).collect();
        let big = if k == kf { 1e4 * (1.0 + bmax) } else { 0.0 };
        let mk = hv.iter().fold(f64::NEG_INFINITY, |a, &x| a.max(x)) + big;
        for (j, &x) in pts.iter().enumerate() {
            let row = psi.len();
            psi.push(hv[j] - mk);
            cell.push(k);
            for &(q, s) in &through[k] {
                lm.push((row, q, -(s as f64) * x));
            }
        }
    }
    if t.cycles.is_empty() {
        return None;
    }
    let p = LpProblem {
        n_rows: psi.len(),
        n_base: t.cycles.len(),
        l: lm,
        psi,
        c: 0.0,
        form: Form::Elastic { delta: 0.0, cell, n_cells: ne },
    };
    let s = lp::solve_lp(&p, Engine::Auto);
    (s.status == Status::Optimal).then_some(s.primal)
}

/// Certificate of one post-fault network.
struct Post {
    act: Vec<usize>,
    l: Vec<f64>,
    u: Vec<f64>,
    bk: Vec<f64>,
    flow: Vec<Rational>,
    theta: Vec<f64>,
    omega: Rational,
    pq: Vec<Rational>,
    m_lo: f64,
    c_classical: f64,
    c_lo: f64,
    weakest: usize,
    lps: usize,
    lp_gain_faces: usize,
}

fn post_cert(g: &Grid, data: &Data, use_dual: bool, r: &Rules) -> Result<Post, String> {
    let act = active(g, &data.b);
    if !connected(g.n(), g, &act) {
        return Err("post-fault network disconnected".into());
    }
    let (omega, pq) = frame(g, &data.p);
    let pf: Vec<f64> = pq.iter().map(|x| x.to_f64()).collect();
    let theta = equilibrium(g, &act, &data.b, &pf, r).ok_or("no post-fault equilibrium found")?;
    let a: Vec<f64> = act.iter().map(|&e| theta[g.pairs[e].0] - theta[g.pairs[e].1]).collect();
    if a.iter().any(|x| !(x.abs() < std::f64::consts::FRAC_PI_2)) {
        return Err("post-fault equilibrium outside the cohesive region".into());
    }
    let pi = std::f64::consts::PI;
    let l: Vec<f64> = a.iter().map(|x| -pi - x).collect();
    let u: Vec<f64> = a.iter().map(|x| pi - x).collect();
    let bk: Vec<f64> = act.iter().map(|&e| data.b[e]).collect();
    let t = tree(g, &act);
    let ft: Vec<f64> = (0..act.len()).map(|k| bk[k] * a[k].sin()).collect();
    let flow = exact_flow(g, &act, &pq, &ft, &t);
    let (m_lo, betas0) = face_bounds(&bk, &flow, &l, &u, r);
    let mut best = betas0.clone();
    let c_classical = betas0.iter().cloned().fold(f64::INFINITY, f64::min);
    let mut lps = 0;
    if use_dual && !t.cycles.is_empty() {
        let f0: Vec<f64> = flow.iter().map(|x| x.to_f64()).collect();
        let mut tried = vec![false; best.len()];
        for _ in 0..r.dual_rounds {
            let (face, _) =
                best.iter().enumerate().fold((0, f64::INFINITY), |a, (i, &x)| if x < a.1 { (i, x) } else { a });
            if tried[face] {
                break;
            }
            tried[face] = true;
            lps += 1;
            if let Some(y) = face_lp(&bk, &f0, &l, &u, &t, face, r) {
                let mut f = flow.clone();
                for (q, c) in t.cycles.iter().enumerate() {
                    let yq = Rational::from_f64(y[q]).expect("finite");
                    for &(k, s) in c {
                        if s == 1 {
                            f[k] += &yq;
                        } else {
                            f[k] -= &yq;
                        }
                    }
                }
                let (_, betas) = face_bounds(&bk, &f, &l, &u, r);
                for (b, x) in best.iter_mut().zip(betas) {
                    if x > *b {
                        *b = x;
                    }
                }
            }
        }
    }
    let (weakest, c_lo) =
        best.iter().enumerate().fold((0, f64::INFINITY), |a, (i, &x)| if x < a.1 { (i, x) } else { a });
    let lp_gain_faces = best.iter().zip(&betas0).filter(|(a, b)| a > b).count();
    Ok(Post { act, l, u, bk, flow, theta, omega, pq, m_lo, c_classical, c_lo, weakest, lps, lp_gain_faces })
}

/// Riemann lower sum of ∫_{k0}^{k1} dk / Ψ(k) for Ψ increasing (Ψ given as an upper-bound enclosure).
fn time_lower(k0: f64, k1: f64, psi: impl Fn(Iv) -> Iv, n: usize) -> f64 {
    if !(k1 > k0) {
        return 0.0;
    }
    let mut s = Iv::zero();
    for j in 0..n {
        let a = k0 + (k1 - k0) * (j as f64) / (n as f64);
        let b = if j + 1 == n { k1 } else { k0 + (k1 - k0) * ((j + 1) as f64) / (n as f64) };
        let ps = psi(iv(b));
        if !(ps.hi > 0.0) {
            return f64::INFINITY;
        }
        if !(ps.hi >= f64::MIN_POSITIVE) {
            return 0.0; // denormal rate: the quotient would overflow; give up (0 is always a valid lower bound)
        }
        s = s.add(&iv(b).sub(&iv(a)).div_pos(&Iv { lo: ps.hi, hi: ps.hi }));
    }
    s.lo
}

/// GR-3c (displacement form): R_i(t) = ∫|θ̇_i − ω_s| bounds the angle moves; with δP, δB the changes of the fault,
///   K(t) ≤ G(R) := K₀ + Σ|δP_i| R_i + Σ_e |δB_e| · (move of cos on x_e by at most R_i + R_j),
///   kinetic energy ≤ min(G(R), H(R)), H(R) := KE₀ + Σ|P^F_i| R_i + Σ_e B^F_e · (rise of cos by at most R_i + R_j),
/// and Ṙ_i ≤ √(2 min(G, H) / M_i) (inertial) or ν_i (first order). The comparison system is cooperative; it is
/// stepped by verified super-solutions p = R_k + h F(p). Returns the time reached while G stays below K₁.
struct Disp<'a> {
    g: &'a Grid,
    k0: f64,
    ke0: f64,
    k1: f64,
    dp: Vec<f64>,
    pf: Vec<f64>,
    nu: Vec<f64>,
    /// (i, j, δB, B^F, a_lo, a_hi) with a = |x_pre| enclosed
    edges: Vec<(usize, usize, f64, f64, f64, f64)>,
}

impl Disp<'_> {
    /// upper bounds of (G(r), H(r))
    fn gh(&self, r: &[f64]) -> (f64, f64) {
        let pi = Iv::pi().hi;
        let mut gg = iv(self.k0);
        let mut hh = iv(self.ke0);
        for i in 0..r.len() {
            if self.dp[i] != 0.0 {
                gg = gg.add(&iv(self.dp[i].abs()).mul(&iv(r[i])));
            }
            if self.pf[i] != 0.0 {
                hh = hh.add(&iv(self.pf[i].abs()).mul(&iv(r[i])));
            }
        }
        for &(i, j, db, bf, alo, ahi) in &self.edges {
            let s = iv(r[i]).add(&iv(r[j])).hi;
            // fall of cos: cos|x_pre| − cos(min(π, |x_pre| + s)) ≤ cos(a_lo) − cos(min(π, a_hi + s))
            let fall = iv(alo).cos().sub(&iv((ahi + s).min(pi)).cos());
            let fall = if ahi + s >= pi { iv(alo).cos().add(&iv(1.0)) } else { fall };
            // rise of cos: cos(max(0, |x_pre| − s)) − cos|x_pre| ≤ cos(max(0, a_lo − s)) − cos(a_hi)
            let rise = iv((alo - s).max(0.0)).cos().sub(&iv(ahi).cos());
            if db > 0.0 {
                gg = gg.add(&iv(db).mul(&fall));
            } else if db < 0.0 {
                gg = gg.add(&iv(-db).mul(&rise));
            }
            if bf > 0.0 {
                hh = hh.add(&iv(bf).mul(&rise));
            }
        }
        (gg.hi, hh.hi)
    }
    fn speed(&self, r: &[f64]) -> (Vec<f64>, f64) {
        let (gg, hh) = self.gh(r);
        let ke = gg.min(hh).max(0.0);
        let v =
            (0..r.len())
                .map(|i| {
                    if self.g.m[i] > 0.0 {
                        nonneg(iv(2.0 * ke).div_pos(&iv(self.g.m[i]))).sqrt().hi
                    } else {
                        self.nu[i]
                    }
                })
                .collect();
        (v, gg)
    }
    fn time(&self, r0: &Rules) -> f64 {
        let n = self.g.n();
        let mut sb = vec![0.0; n];
        for &(i, j, _, bf, _, _) in &self.edges {
            sb[i] += bf;
            sb[j] += bf;
        }
        let tau = (0..n)
            .filter(|&i| self.g.m[i] > 0.0 && sb[i] > 0.0)
            .map(|i| (self.g.m[i] / sb[i]).sqrt())
            .fold(f64::INFINITY, f64::min);
        let mut h = r0.displacement_step_factor * if tau.is_finite() { tau } else { 1.0 };
        let mut r = vec![0.0; n];
        let mut t = 0.0;
        if !(self.gh(&r).0 < self.k1) {
            return 0.0;
        }
        for _ in 0..r0.displacement_max_steps {
            // super-solution p with r + h F(p) ≤ p, and G(p) < K₁
            let (v0, _) = self.speed(&r);
            let mut p: Vec<f64> = (0..n).map(|i| iv(r[i]).add(&iv(2.0 * h * v0[i] + 1e-300)).hi).collect();
            let mut ok = false;
            for _ in 0..30 {
                let (v, gp) = self.speed(&p);
                if !(gp < self.k1) {
                    break;
                }
                let q: Vec<f64> = (0..n).map(|i| iv(r[i]).add(&iv(h).mul(&iv(v[i]))).hi).collect();
                if q.iter().zip(&p).all(|(a, b)| a <= b) {
                    // valid step: R ≤ p on [t, t + h], so R(t + h) ≤ q
                    r = q;
                    t = iv(t).add(&iv(h)).lo;
                    ok = true;
                    break;
                }
                p = q.iter().zip(&p).map(|(a, b)| a.max(*b) * (1.0 + 1e-9) + 1e-300).collect();
            }
            if !ok {
                h *= 0.5;
                if h < 1e-12 {
                    break;
                }
            }
        }
        t
    }
}

/// Floating-point simulation of one fault (pre equilibrium, fault for tau, then post data): true if no line of
/// the post-fault network slips by 2π around its equilibrium within the horizon and the energy falls below the
/// certified level (or the horizon ends without slip).
fn simulate(g: &Grid, pre: &(Vec<f64>, f64), during: &Data, post: &Data, pc: &Post, tau: f64, r: &Rules) -> bool {
    let n = g.n();
    let rate = |b: &[f64]| {
        let mut sb = vec![0.0; n];
        for (e, &(i, j)) in g.pairs.iter().enumerate() {
            sb[i] += b[e];
            sb[j] += b[e];
        }
        (0..n)
            .map(|i| {
                if sb[i] == 0.0 {
                    f64::INFINITY
                } else if g.m[i] > 0.0 {
                    (g.m[i] / sb[i]).sqrt()
                } else {
                    g.d[i] / sb[i]
                }
            })
            .fold(f64::INFINITY, f64::min)
    };
    let dt = r.sim_step_factor * rate(&post.b).min(rate(&during.b)).min(1.0);
    let rhs = |th: &[f64], om: &[f64], dat: &Data, dth: &mut [f64], dom: &mut [f64]| {
        let mut f = dat.p.clone();
        for (e, &(i, j)) in g.pairs.iter().enumerate() {
            if dat.b[e] > 0.0 {
                let s = dat.b[e] * (th[i] - th[j]).sin();
                f[i] -= s;
                f[j] += s;
            }
        }
        for i in 0..n {
            if g.m[i] > 0.0 {
                dth[i] = om[i];
                dom[i] = (f[i] - g.d[i] * om[i]) / g.m[i];
            } else {
                dth[i] = f[i] / g.d[i];
                dom[i] = 0.0;
            }
        }
    };
    let step = |th: &mut Vec<f64>, om: &mut Vec<f64>, dat: &Data, h: f64| {
        let (mut k1t, mut k1o) = (vec![0.0; n], vec![0.0; n]);
        let (mut k2t, mut k2o) = (vec![0.0; n], vec![0.0; n]);
        let (mut k3t, mut k3o) = (vec![0.0; n], vec![0.0; n]);
        let (mut k4t, mut k4o) = (vec![0.0; n], vec![0.0; n]);
        rhs(th, om, dat, &mut k1t, &mut k1o);
        let mv = |c: f64, kt: &[f64], ko: &[f64]| -> (Vec<f64>, Vec<f64>) {
            ((0..n).map(|i| th[i] + c * kt[i]).collect(), (0..n).map(|i| om[i] + c * ko[i]).collect())
        };
        let (t2, o2) = mv(0.5 * h, &k1t, &k1o);
        rhs(&t2, &o2, dat, &mut k2t, &mut k2o);
        let (t3, o3) = mv(0.5 * h, &k2t, &k2o);
        rhs(&t3, &o3, dat, &mut k3t, &mut k3o);
        let (t4, o4) = mv(h, &k3t, &k3o);
        rhs(&t4, &o4, dat, &mut k4t, &mut k4o);
        for i in 0..n {
            th[i] += h / 6.0 * (k1t[i] + 2.0 * k2t[i] + 2.0 * k3t[i] + k4t[i]);
            om[i] += h / 6.0 * (k1o[i] + 2.0 * k2o[i] + 2.0 * k3o[i] + k4o[i]);
        }
    };
    let (mut th, mut om) = (pre.0.clone(), vec![pre.1; n]);
    let mut t = 0.0;
    while t < tau {
        let h = dt.min(tau - t);
        step(&mut th, &mut om, during, h);
        t += h;
    }
    let ws = pc.omega.to_f64();
    let fl: Vec<f64> = pc.flow.iter().map(|x| x.to_f64()).collect();
    let a: Vec<f64> = pc.act.iter().map(|&e| pc.theta[g.pairs[e].0] - pc.theta[g.pairs[e].1]).collect();
    let mut t = 0.0;
    while t < r.sim_horizon {
        step(&mut th, &mut om, post, dt);
        t += dt;
        let mut inside = true;
        let mut v = 0.0;
        for (k, &e) in pc.act.iter().enumerate() {
            let x = th[g.pairs[e].0] - th[g.pairs[e].1];
            if (x - a[k]).abs() > 2.0 * std::f64::consts::PI {
                return false;
            }
            if !(x > pc.l[k] && x < pc.u[k]) {
                inside = false;
            }
            v += -pc.bk[k] * x.cos() - fl[k] * x;
        }
        let kin: f64 = (0..n).filter(|&i| g.m[i] > 0.0).map(|i| 0.5 * g.m[i] * (om[i] - ws).powi(2)).sum();
        if inside && kin + v < pc.c_lo {
            return true;
        }
    }
    true
}

fn parse_vec(v: &Value, n: usize, what: &str) -> Result<Vec<f64>, String> {
    let a = v.as_array().ok_or(format!("{}: array expected", what))?;
    if a.len() != n {
        return Err(format!("{}: {} values expected, {} given", what, n, a.len()));
    }
    a.iter().map(|x| x.as_f64().filter(|y| y.is_finite()).ok_or(format!("{}: finite number expected", what))).collect()
}

fn parse(d: &Value) -> Result<(Grid, Data, Vec<(String, Data, Data)>, bool, bool), String> {
    let nodes = d["nodes"].as_array().ok_or("field nodes missing")?;
    let mut m = vec![];
    let mut dd = vec![];
    let mut p = vec![];
    for (i, x) in nodes.iter().enumerate() {
        let get = |k: &str| x[k].as_f64().filter(|y| y.is_finite()).ok_or(format!("node {}: {} missing", i, k));
        m.push(get("M")?);
        dd.push(get("D")?);
        p.push(get("P")?);
    }
    if m.len() < 2 {
        return Err("at least two nodes".into());
    }
    if m.iter().any(|&x| x < 0.0) || dd.iter().any(|&x| !(x > 0.0)) {
        return Err("M ≥ 0 and D > 0 required at every node (GR-1)".into());
    }
    let mut pairs = vec![];
    let mut b = vec![];
    for (k, e) in d["edges"].as_array().ok_or("field edges missing")?.iter().enumerate() {
        let i = e["from"].as_u64().ok_or(format!("edge {}: from", k))? as usize;
        let j = e["to"].as_u64().ok_or(format!("edge {}: to", k))? as usize;
        let bb = e["B"].as_f64().filter(|y| y.is_finite() && *y >= 0.0).ok_or(format!("edge {}: B ≥ 0", k))?;
        if i >= m.len() || j >= m.len() || i == j {
            return Err(format!("edge {}: bad end points", k));
        }
        pairs.push((i, j));
        b.push(bb);
    }
    let g = Grid { m, d: dd, pairs };
    let (n, ne) = (g.n(), g.pairs.len());
    let nominal = Data { b, p };
    let mut faults = vec![];
    if let Some(fs) = d.get("faults").and_then(|x| x.as_array()) {
        for (k, f) in fs.iter().enumerate() {
            let name = f["name"].as_str().map(String::from).unwrap_or(format!("fault {}", k));
            let scen = |key: &str| -> Result<Data, String> {
                let s = &f[key];
                let mut dat = nominal.clone();
                if s.is_null() {
                    return Ok(dat);
                }
                if !s["B"].is_null() {
                    dat.b = parse_vec(&s["B"], ne, &format!("{}.{}.B", name, key))?;
                    if dat.b.iter().any(|&x| x < 0.0) {
                        return Err(format!("{}: B ≥ 0", name));
                    }
                }
                if !s["P"].is_null() {
                    dat.p = parse_vec(&s["P"], n, &format!("{}.{}.P", name, key))?;
                }
                for x in s["open"].as_array().into_iter().flatten() {
                    let e = x.as_u64().ok_or("open: edge index")? as usize;
                    if e >= ne {
                        return Err(format!("{}: open edge {} out of range", name, e));
                    }
                    dat.b[e] = 0.0;
                }
                for x in s["short"].as_array().into_iter().flatten() {
                    let v = x.as_u64().ok_or("short: node index")? as usize;
                    if v >= n {
                        return Err(format!("{}: short node {} out of range", name, v));
                    }
                    for (e, &(i, j)) in g.pairs.iter().enumerate() {
                        if i == v || j == v {
                            dat.b[e] = 0.0;
                        }
                    }
                }
                Ok(dat)
            };
            let (du, af) = (scen("during")?, scen("after")?);
            faults.push((name, du, af));
        }
    }
    let simulate = d.get("simulate").and_then(|x| x.as_bool()).unwrap_or(true);
    let dual = d.get("dual").and_then(|x| x.as_bool()).unwrap_or(true);
    Ok((g, nominal, faults, simulate, dual))
}

/// JSON door (`api::call("grid_transient", …)`).
pub fn call_json(d: &Value) -> Result<Value, String> {
    let r = Rules::standard();
    let (g, nominal, faults, sim, dual) = parse(d)?;
    let t0 = Instant::now();
    // pre-fault equilibrium (GR-4), in its own frame
    let act0 = active(&g, &nominal.b);
    if !connected(g.n(), &g, &act0) {
        return Err("INPUT REFUSED: pre-fault network disconnected".into());
    }
    let (w_pre, pq_pre) = frame(&g, &nominal.p);
    let pf_pre: Vec<f64> = pq_pre.iter().map(|x| x.to_f64()).collect();
    let th_pre = equilibrium(&g, &act0, &nominal.b, &pf_pre, &r);
    let enc = th_pre.as_ref().and_then(|th| enclose(&g, &act0, &nominal.b, &pq_pre, th, &r));
    let mut out = json!({
        "command": "grid_transient", "nodes": g.n(), "edges": g.pairs.len(),
        "inertial_nodes": g.m.iter().filter(|&&x| x > 0.0).count(),
        "rules": r.to_json(),
        "pre": {"equilibrium_found": th_pre.is_some(), "enclosure_radius": enc.as_ref().map(|e| e.0),
                "frequency_shift": w_pre.to_f64()},
    });
    let (Some(th_pre), Some((_, xbox))) = (th_pre, enc) else {
        out["verdict"] = json!("not concluded: pre-fault equilibrium not enclosed");
        return Ok(out);
    };
    let mut cache: Option<(Data, Post)> = None;
    let mut res = vec![];
    for (name, during, after) in &faults {
        let ts = Instant::now();
        let reuse = cache.as_ref().is_some_and(|(dd, _)| dd.b == after.b && dd.p == after.p);
        if !reuse {
            match post_cert(&g, after, dual, &r) {
                Ok(pc) => cache = Some((after.clone(), pc)),
                Err(e) => {
                    res.push(json!({"fault": name, "verdict": format!("not concluded: {}", e)}));
                    cache = None;
                    continue;
                }
            }
        }
        let pc = &cache.as_ref().expect("post").1;
        // pre box inside int Π, and V over X (upper bound)
        let mut inside = true;
        let mut vmax = Iv::zero();
        for (k, &e) in pc.act.iter().enumerate() {
            let (i, j) = g.pairs[e];
            let x = xbox[i].sub(&xbox[j]);
            if !(x.lo > pc.l[k] && x.hi < pc.u[k]) {
                inside = false;
            }
            vmax = vmax.add(&h_point(pc.bk[k], &pc.flow[k], x));
        }
        let dw = Iv::from_q(&Rational::from(&w_pre - &pc.omega));
        let kin =
            (0..g.n()).filter(|&i| g.m[i] > 0.0).fold(Iv::zero(), |a, i| a.add(&iv(0.5 * g.m[i]).mul(&dw.mul(&dw))));
        let k0 = iv(vmax.hi).sub(&iv(pc.m_lo)).add(&kin).hi;
        let k1 = iv(pc.c_lo).sub(&iv(pc.m_lo)).lo;
        // rates (post frame): δP = P − P^F, δB = B − B^F
        let n = g.n();
        let mut kappa = vec![Iv::zero(); n];
        let mut dp = vec![Iv::zero(); n];
        let mut dc = Iv::zero();
        for i in 0..n {
            if after.p[i] == during.p[i] {
                continue; // exact zero, no rounding residue
            }
            dp[i] = iv(after.p[i]).sub(&iv(during.p[i]));
            kappa[i] = Iv { lo: 0.0, hi: dp[i].lo.abs().max(dp[i].hi.abs()) };
        }
        let mut sbf = vec![Iv::zero(); n];
        for (e, &(i, j)) in g.pairs.iter().enumerate() {
            sbf[i] = sbf[i].add(&iv(during.b[e]));
            sbf[j] = sbf[j].add(&iv(during.b[e]));
            if after.b[e] == during.b[e] {
                continue; // line unchanged by the fault
            }
            let db = iv(after.b[e]).sub(&iv(during.b[e]));
            let a = Iv { lo: 0.0, hi: db.lo.abs().max(db.hi.abs()) };
            kappa[i] = kappa[i].add(&a);
            kappa[j] = kappa[j].add(&a);
            // ΔC term: max over I_e of −δB cos x, plus δB cos x_pre (edges absent after the fault: x free, |cos| ≤ 1)
            let xpre = xbox[i].sub(&xbox[j]);
            let ie = match pc.act.iter().position(|&k| k == e) {
                Some(k) => Iv { lo: pc.l[k], hi: pc.u[k] }.cos(),
                None => Iv { lo: -1.0, hi: 1.0 },
            };
            dc = dc.add(&iv(0.0).sub(&db.mul(&ie))).add(&db.mul(&xpre.cos()));
        }
        let (mut s2, mut ri, mut rl, mut sp2, mut rp) = (Iv::zero(), Iv::zero(), Iv::zero(), Iv::zero(), Iv::zero());
        let wpost = Iv::from_q(&pc.omega);
        for i in 0..n {
            if kappa[i].hi == 0.0 {
                continue; // node untouched by the fault (exact zero: no rounding residue)
            }
            let k2 = kappa[i].mul(&kappa[i]);
            let q4 = k2.div_pos(&iv(4.0 * g.d[i]).add(&Iv::zero()));
            let dpa = Iv { lo: 0.0, hi: dp[i].lo.abs().max(dp[i].hi.abs()) };
            if g.m[i] > 0.0 {
                s2 = s2.add(&k2.div_pos(&iv(g.m[i])));
                ri = ri.add(&q4);
                sp2 = sp2.add(&dpa.mul(&dpa).div_pos(&iv(g.m[i])));
            } else {
                rl = rl.add(&q4);
                if dpa.hi > 0.0 {
                    let pfs = iv(during.p[i]).sub(&iv(g.d[i]).mul(&wpost));
                    let nu = Iv { lo: 0.0, hi: pfs.lo.abs().max(pfs.hi.abs()) }.add(&sbf[i]).div_pos(&iv(g.d[i]));
                    rp = rp.add(&dpa.mul(&nu));
                }
            }
        }
        let tr = if !inside || !(k1 > k0) {
            0.0
        } else if s2.hi == 0.0 && ri.hi == 0.0 && rl.hi == 0.0 {
            f64::INFINITY
        } else {
            let psi = |k: Iv| {
                let a = nonneg(iv(2.0).mul(&s2).mul(&Iv { lo: k.lo.max(0.0), hi: k.hi.max(0.0) })).sqrt();
                let m = if a.hi < ri.hi { a } else { Iv { lo: ri.lo.min(a.lo), hi: ri.hi } };
                m.add(&rl)
            };
            time_lower(k0, k1, psi, r.riemann_pieces)
        };
        let k0b = iv(k0).add(&dc).hi;
        let tb = if !inside || !(k1 > k0b) {
            0.0
        } else if sp2.hi == 0.0 && rp.hi == 0.0 {
            f64::INFINITY
        } else {
            let psi =
                |k: Iv| nonneg(iv(2.0).mul(&sp2).mul(&Iv { lo: k.lo.max(0.0), hi: k.hi.max(0.0) })).sqrt().add(&rp);
            time_lower(k0b, k1, psi, r.riemann_pieces)
        };
        // GR-3c: displacement form
        let td = if !inside || !(k1 > k0) {
            0.0
        } else {
            let mut edges = vec![];
            for (e, &(i, j)) in g.pairs.iter().enumerate() {
                let db = after.b[e] - during.b[e];
                if db == 0.0 && during.b[e] == 0.0 {
                    continue;
                }
                let x = xbox[i].sub(&xbox[j]);
                let (alo, ahi) = if x.lo > 0.0 {
                    (x.lo, x.hi)
                } else if x.hi < 0.0 {
                    (-x.hi, -x.lo)
                } else {
                    (0.0, x.hi.max(-x.lo))
                };
                edges.push((i, j, db, during.b[e], alo, ahi));
            }
            let wpost = Iv::from_q(&pc.omega);
            let pf: Vec<f64> = (0..n)
                .map(|i| {
                    let x = iv(during.p[i]).sub(&iv(g.d[i]).mul(&wpost));
                    x.lo.abs().max(x.hi.abs())
                })
                .collect();
            let nu: Vec<f64> = (0..n)
                .map(|i| if g.m[i] > 0.0 { 0.0 } else { iv(pf[i]).add(&sbf[i]).div_pos(&iv(g.d[i])).hi })
                .collect();
            let dpv: Vec<f64> = (0..n).map(|i| dp[i].lo.abs().max(dp[i].hi.abs())).collect();
            let disp = Disp { g: &g, k0, ke0: kin.hi, k1, dp: dpv, pf, nu, edges };
            disp.time(&r)
        };
        let tcert = tr.max(tb).max(td);
        let mut item = json!({
            "fault": name,
            "verdict": if tcert > 0.0 { "proved" } else { "not concluded" },
            "cct_lower_bound": if tcert.is_finite() { json!(tcert) } else { json!("infinite") },
            "cct_lower_rate_GR3": if tr.is_finite() { json!(tr) } else { json!("infinite") },
            "cct_lower_fault_energy_GR3b": if tb.is_finite() { json!(tb) } else { json!("infinite") },
            "cct_lower_displacement_GR3c": td,
            "pre_box_inside": inside, "K0": k0, "K0_fault_energy": k0b, "K1": k1,
            "level_c_minus_m": k1, "level_classical_minus_m": iv(pc.c_classical).sub(&iv(pc.m_lo)).lo,
            "weakest_face": {"edge": g.pairs[pc.act[pc.weakest / 2]], "side": if pc.weakest % 2 == 1 {"upper"} else {"lower"}},
            "face_lps": pc.lps, "faces_improved_by_dual": pc.lp_gain_faces,
        });
        if sim {
            let pre = (th_pre.clone(), w_pre.to_f64());
            let stable = |tau: f64| simulate(&g, &pre, during, after, pc, tau, &r);
            let cct = if stable(r.cct_max) {
                json!(format!("> {}", r.cct_max))
            } else {
                let (mut a, mut b) = (0.0, r.cct_max);
                for _ in 0..r.cct_bisection_steps {
                    let c = 0.5 * (a + b);
                    if stable(c) {
                        a = c;
                    } else {
                        b = c;
                    }
                }
                json!(a)
            };
            item["cct_simulated"] = cct;
        }
        item["seconds"] = json!(ts.elapsed().as_secs_f64());
        res.push(item);
    }
    out["faults"] = json!(res);
    if let Some((_, pc)) = &cache {
        out["post_last"] = json!({"m_lo": pc.m_lo, "c_lo": pc.c_lo, "c_classical": pc.c_classical,
                                  "pq_sum_zero": pc.pq.iter().fold(Rational::new(), |a, x| a + x) == 0});
    }
    out["seconds"] = json!(t0.elapsed().as_secs_f64());
    Ok(out)
}
