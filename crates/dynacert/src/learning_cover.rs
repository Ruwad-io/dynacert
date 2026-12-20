//! Certified topological chaos of learning dynamics in finite games (THEORIE-CHAOS-JEUX, theorems J and P).
//!
//! The map. A finite game with N players, player i having k_i strategies, a step ε_i and payoffs A_i (or costs).
//! Multiplicative weights (Hedge), x_i ∝ x_i · exp(ε_i u_i(·, x_{−i})), is written in gauge-fixed cumulative
//! payoffs w (one coordinate per non-reference strategy, w_{i,0} = 0):
//!     w'_{i,s} = w_{i,s} + ε_i (u_i(s, x_{−i}) − u_i(0, x_{−i})),   x_i = softmax(0, w_i).
//! This is an exact change of coordinates (softmax is a diffeomorphism from R^{k_i − 1} onto the open simplex),
//! so topological entropy is the same in w and in mixed strategies. The increment is a multilinear polynomial in
//! the probabilities; with interval payoffs and steps, every game of a box is handled at once.
//!
//! The certificate (judge, never wrong): parallelepipeds N_v = c_v + M_v [−1, 1]^n with u_v unstable coordinates,
//! and edges v → w. For each edge, with f = M_w^{-1} (F(c_v + M_v ζ) − c_w):
//!   (M) for each i < u, on the face ζ_i = +1, s_i f_i > 1, and on ζ_i = −1, s_i f_i < −1 (one sign s_i = ±1);
//!   (S) for each i ≥ u, |f_i| < 1 on the whole cube.
//! (M) and (S) give a covering relation of Zgliczyński–Gidea (homotopy (1−t) f + t (λ S ζ_u, 0)). With the boxes
//! pairwise disjoint (D), the set of points whose forward orbit follows the graph is a compact forward-invariant
//! set that factors onto the one-sided vertex shift: h_top(F) ≥ log ρ(A). All tests are outward-rounded
//! interval enclosures (naive form ∩ mean-value form) with bisection; exp is MPFR, correctly rounded.
//!
//! The search (floating point, proves nothing): interior fixed point, its eigenvectors, a snap-back orbit
//! (Marotto) z_0 → … → z_m → z* with z_0 near the repelling z*, then charts built backward along the orbit.
use crate::analysis::collatz_wielandt;
use crate::arith::{Iv, Num};
use nalgebra::DMatrix;
use rayon::prelude::*;
use rug::Rational;
use serde_json::{json, Value};

/// Fixed internal settings (REGLES-CODE §2); the report returns them.
#[derive(Clone, Debug)]
pub struct Rules {
    /// maximal bisection depth of one face or cube test
    pub depth: usize,
    /// half-widths of the box around the fixed point, tried in this order (logit units)
    pub radii: Vec<f64>,
    /// chart margin factors θ > 1 (each box of the chain is θ times the exact linear preimage)
    pub thetas: Vec<f64>,
    /// half-width of the seed box for the preimages of the fixed point, and seeds per axis
    pub seed_box: f64,
    pub seed_grid: usize,
    /// maximal number of steps from the start z_0 to a preimage of z*
    pub chain_max: usize,
    /// distances of the start points z_0 from z*, and number of directions per distance
    pub start_radii: Vec<f64>,
    pub directions: usize,
    /// candidate chains tried by the judge
    pub candidates: usize,
    /// shooting: sample points in the ball around z*, and Newton seeds kept per preimage (closest landings)
    pub samples: usize,
    pub best_seeds: usize,
    /// maximal bisection depth of the parameter box (payoffs and steps)
    pub param_depth: usize,
    /// half-widths of the trap boxes around the pure profiles, tried in this order (mixed coordinates)
    pub trap_deltas: Vec<f64>,
    /// periods p tried by the search (snap-back repellers of F^p), smallest first
    pub max_period: usize,
}

impl Rules {
    pub fn standard() -> Self {
        Rules {
            // 2^12 leaves per test at most: enough for boxes of width ~1 in logit units (prototype, 20 Dec. 2026)
            depth: 12,
            radii: vec![0.4, 0.3, 0.2, 0.1, 0.05],
            thetas: vec![1.2, 1.1],
            // payoff differences times steps of order 10–40 move w by tens of units per step
            seed_box: 20.0,
            seed_grid: 24,
            chain_max: 6,
            start_radii: vec![0.05, 0.1, 0.2, 0.3, 0.5],
            directions: 48,
            candidates: 12,
            // enough landings near a preimage in dimension 4 (a ball sampled at ~10^5 points)
            samples: 100_000,
            best_seeds: 32,
            // 2^18 sub-boxes at most per box of games; deeper splits did not pay off on the prototypes
            param_depth: 18,
            trap_deltas: vec![0.25, 0.125, 0.0625, 0.03125, 0.015625],
            // periodic repellers up to period 3: 2 agents on 3 links have no snap-back at the fixed point but have
            // repelling orbits of period 2 and 3 (prototype, 20 Dec. 2026)
            max_period: 3,
        }
    }
    fn to_json(&self) -> Value {
        json!({"depth": self.depth, "radii": self.radii, "thetas": self.thetas, "seed_box": self.seed_box,
               "seed_grid": self.seed_grid, "chain_max": self.chain_max, "start_radii": self.start_radii,
               "directions": self.directions, "candidates": self.candidates, "samples": self.samples, "best_seeds": self.best_seeds, "param_depth": self.param_depth, "trap_deltas": self.trap_deltas, "max_period": self.max_period})
    }
}

type QI = (Rational, Rational);

/// A finite game with interval payoffs and steps (a box of games; a point game has zero widths).
#[derive(Clone, Debug)]
pub struct Game {
    pub k: Vec<usize>,
    pub steps: Vec<QI>,
    /// payoffs[i][profile], profile index row-major over (s_1, …, s_N), s_1 slowest
    pub payoffs: Vec<Vec<QI>>,
    /// +1 for payoffs, −1 for costs
    pub sign: i32,
    /// one population playing against itself (non-atomic game): strategies [k], payoffs[0][s·k + f] = payoff of
    /// strategy s per unit share of the population on f (the payoff of s is Σ_f payoffs[0][s·k + f] x_f)
    pub population: bool,
}

/// The learning map built from a game: n = Σ (k_i − 1) coordinates, np = Σ k_i probabilities.
#[derive(Clone, Debug)]
pub struct Map {
    pub k: Vec<usize>,
    pub off: Vec<usize>,
    pub poff: Vec<usize>,
    pub n: usize,
    pub np: usize,
    /// increment of each coordinate: monomials (probability indices, coefficient enclosure, floating midpoint)
    pub inc: Vec<Vec<(Vec<usize>, Iv, f64)>>,
}

fn qi(v: &Value) -> Result<QI, String> {
    match v {
        Value::Array(a) if a.len() == 2 => {
            let (lo, hi) = (crate::input::q(&a[0])?, crate::input::q(&a[1])?);
            if lo > hi {
                return Err(format!("learning_cover: empty interval {v}"));
            }
            Ok((lo, hi))
        }
        _ => {
            let x = crate::input::q(v)?;
            Ok((x.clone(), x))
        }
    }
}

fn qmul(a: &QI, b: &QI) -> QI {
    let c = [
        Rational::from(&a.0 * &b.0),
        Rational::from(&a.0 * &b.1),
        Rational::from(&a.1 * &b.0),
        Rational::from(&a.1 * &b.1),
    ];
    (c.iter().min().unwrap().clone(), c.iter().max().unwrap().clone())
}

fn iv_of(a: &QI) -> Iv {
    Iv { lo: Iv::from_q(&a.0).lo, hi: Iv::from_q(&a.1).hi }
}

impl Game {
    pub fn from_json(g: &Value) -> Result<Game, String> {
        let k: Vec<usize> = g["strategies"]
            .as_array()
            .ok_or("learning_cover: game.strategies missing")?
            .iter()
            .map(|x| x.as_u64().map(|v| v as usize).filter(|&v| v >= 2).ok_or("learning_cover: strategies ≥ 2"))
            .collect::<Result<_, _>>()?;
        if k.is_empty() {
            return Err("learning_cover: at least one player required".into());
        }
        let np =
            k.iter().try_fold(1usize, |n, &ki| n.checked_mul(ki)).ok_or("learning_cover: profile count overflow")?;
        let steps: Vec<QI> = g["steps"]
            .as_array()
            .ok_or("learning_cover: game.steps missing")?
            .iter()
            .map(qi)
            .collect::<Result<_, _>>()?;
        let payoffs: Vec<Vec<QI>> = g["payoffs"]
            .as_array()
            .ok_or("learning_cover: game.payoffs missing")?
            .iter()
            .map(|p| p.as_array().ok_or("learning_cover: payoffs[i] is a list".to_string())?.iter().map(qi).collect())
            .collect::<Result<_, String>>()?;
        let population = g["population"].as_bool().unwrap_or(false);
        let np = if population { k[0] * k[0] } else { np };
        if population && k.len() != 1 {
            return Err("learning_cover: a population game has one strategy count".into());
        }
        if steps.len() != k.len() || payoffs.len() != k.len() || payoffs.iter().any(|p| p.len() != np) {
            return Err(format!("learning_cover: one step and {np} payoffs per player expected"));
        }
        if steps.iter().any(|s| s.0 <= 0) {
            return Err("learning_cover: steps must be > 0".into());
        }
        let sign = match g["kind"].as_str().unwrap_or("payoff") {
            "payoff" => 1,
            "cost" => -1,
            o => return Err(format!("learning_cover: kind \"{o}\" (payoff | cost)")),
        };
        Ok(Game { k, steps, payoffs, sign, population })
    }

    pub fn to_json(&self) -> Value {
        let s = |a: &QI| if a.0 == a.1 { json!(a.0.to_string()) } else { json!([a.0.to_string(), a.1.to_string()]) };
        json!({"strategies": self.k, "steps": self.steps.iter().map(s).collect::<Vec<_>>(),
               "payoffs": self.payoffs.iter().map(|p| p.iter().map(s).collect::<Vec<_>>()).collect::<Vec<_>>(),
               "kind": if self.sign > 0 { "payoff" } else { "cost" }, "population": self.population})
    }

    /// Midpoint game (for the floating-point search).
    pub fn midpoint(&self) -> Game {
        let m = |a: &QI| {
            let c: Rational = Rational::from(&a.0 + &a.1) / 2u32;
            (c.clone(), c)
        };
        Game {
            k: self.k.clone(),
            steps: self.steps.iter().map(m).collect(),
            payoffs: self.payoffs.iter().map(|p| p.iter().map(m).collect()).collect(),
            sign: self.sign,
            population: self.population,
        }
    }

    /// Split the widest interval entry in two (None if the box is a point).
    pub fn split(&self) -> Option<(Game, Game)> {
        let mut best: Option<(Rational, usize, usize)> = None; // (width, player + 1 or 0 for steps, index)
        for (i, s) in self.steps.iter().enumerate() {
            let w = Rational::from(&s.1 - &s.0);
            if w > 0 && best.as_ref().is_none_or(|b| w > b.0) {
                best = Some((w, 0, i));
            }
        }
        for (i, p) in self.payoffs.iter().enumerate() {
            for (j, a) in p.iter().enumerate() {
                let w = Rational::from(&a.1 - &a.0);
                if w > 0 && best.as_ref().is_none_or(|b| w > b.0) {
                    best = Some((w, i + 1, j));
                }
            }
        }
        let (_, which, j) = best?;
        let (mut g1, mut g2) = (self.clone(), self.clone());
        let cut = |a: &QI| -> Rational { Rational::from(&a.0 + &a.1) / 2u32 };
        if which == 0 {
            let c = cut(&self.steps[j]);
            g1.steps[j].1 = c.clone();
            g2.steps[j].0 = c;
        } else {
            let c = cut(&self.payoffs[which - 1][j]);
            g1.payoffs[which - 1][j].1 = c.clone();
            g2.payoffs[which - 1][j].0 = c;
        }
        Some((g1, g2))
    }

    pub fn map(&self) -> Map {
        let nplay = self.k.len();
        let mut off = vec![0; nplay];
        let mut poff = vec![0; nplay];
        for i in 1..nplay {
            off[i] = off[i - 1] + self.k[i - 1] - 1;
            poff[i] = poff[i - 1] + self.k[i - 1];
        }
        let n = off[nplay - 1] + self.k[nplay - 1] - 1;
        let np = poff[nplay - 1] + self.k[nplay - 1];
        // stride of player j in the row-major profile index
        let mut stride = vec![1usize; nplay];
        for j in (0..nplay.saturating_sub(1)).rev() {
            stride[j] = stride[j + 1] * self.k[j + 1];
        }
        let others = |i: usize| -> Vec<Vec<usize>> {
            // all profiles of the other players, as a full profile with s_i = 0
            let mut out = vec![vec![0usize; nplay]];
            for j in 0..nplay {
                if j == i {
                    continue;
                }
                out = out
                    .into_iter()
                    .flat_map(|p| {
                        (0..self.k[j]).map(move |t| {
                            let mut q = p.clone();
                            q[j] = t;
                            q
                        })
                    })
                    .collect();
            }
            out
        };
        let sgn = (Rational::from(self.sign), Rational::from(self.sign));
        let mut inc = vec![vec![]; n];
        if self.population {
            // increment of s: step · (payoff(s) − payoff(0)), linear in the population's own shares x_f
            let k = self.k[0];
            let step = qmul(&self.steps[0], &sgn);
            for s in 1..k {
                for f in 0..k {
                    let (a, a0) = (&self.payoffs[0][s * k + f], &self.payoffs[0][f]);
                    let d = (Rational::from(&a.0 - &a0.1), Rational::from(&a.1 - &a0.0));
                    let c = qmul(&step, &d);
                    if c.0 == 0 && c.1 == 0 {
                        continue;
                    }
                    let mid: f64 = (Rational::from(&c.0 + &c.1) / 2u32).to_f64();
                    inc[s - 1].push((vec![f], iv_of(&c), mid));
                }
            }
            return Map { k: self.k.clone(), off, poff, n, np, inc };
        }
        for i in 0..nplay {
            let step = qmul(&self.steps[i], &sgn);
            for prof in others(i) {
                let base: usize = (0..nplay).map(|j| prof[j] * stride[j]).sum();
                let vars: Vec<usize> = (0..nplay).filter(|&j| j != i).map(|j| poff[j] + prof[j]).collect();
                let a0 = &self.payoffs[i][base];
                for s in 1..self.k[i] {
                    let a = &self.payoffs[i][base + s * stride[i]];
                    let d = (Rational::from(&a.0 - &a0.1), Rational::from(&a.1 - &a0.0));
                    let c = qmul(&step, &d);
                    if c.0 == 0 && c.1 == 0 {
                        continue;
                    }
                    let mid: f64 = (Rational::from(&c.0 + &c.1) / 2u32).to_f64();
                    inc[off[i] + s - 1].push((vars.clone(), iv_of(&c), mid));
                }
            }
        }
        Map { k: self.k.clone(), off, poff, n, np, inc }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Floating-point evaluation (search layer)

impl Map {
    pub fn probs_f(&self, w: &[f64]) -> Vec<f64> {
        let mut p = vec![0.0; self.np];
        for (i, &ki) in self.k.iter().enumerate() {
            let ws = &w[self.off[i]..self.off[i] + ki - 1];
            let mx = ws.iter().cloned().fold(0.0f64, f64::max);
            let e0 = (-mx).exp();
            let es: Vec<f64> = ws.iter().map(|v| (v - mx).exp()).collect();
            let z = e0 + es.iter().sum::<f64>();
            p[self.poff[i]] = e0 / z;
            for s in 1..ki {
                p[self.poff[i] + s] = es[s - 1] / z;
            }
        }
        p
    }
    pub fn step_f(&self, w: &[f64]) -> Vec<f64> {
        let p = self.probs_f(w);
        (0..self.n)
            .map(|c| {
                w[c] + self.inc[c].iter().map(|(v, _, m)| m * v.iter().map(|&j| p[j]).product::<f64>()).sum::<f64>()
            })
            .collect()
    }
    /// dp/dw (np × n)
    fn dprobs_f(&self, p: &[f64]) -> Vec<Vec<f64>> {
        let mut d = vec![vec![0.0; self.n]; self.np];
        for (i, &ki) in self.k.iter().enumerate() {
            for t in 1..ki {
                let col = self.off[i] + t - 1;
                let xt = p[self.poff[i] + t];
                for s in 0..ki {
                    let xs = p[self.poff[i] + s];
                    d[self.poff[i] + s][col] = xs * ((s == t) as i32 as f64 - xt);
                }
            }
        }
        d
    }
    pub fn jac_f(&self, w: &[f64]) -> Vec<Vec<f64>> {
        let p = self.probs_f(w);
        let dp = self.dprobs_f(&p);
        let mut j = vec![vec![0.0; self.n]; self.n];
        for c in 0..self.n {
            j[c][c] = 1.0;
            for (vars, _, m) in &self.inc[c] {
                for (a, &va) in vars.iter().enumerate() {
                    let rest: f64 = vars.iter().enumerate().filter(|(b, _)| *b != a).map(|(_, &vb)| p[vb]).product();
                    for col in 0..self.n {
                        j[c][col] += m * rest * dp[va][col];
                    }
                }
            }
        }
        j
    }

    // -----------------------------------------------------------------------------------------------------------
    // Interval evaluation (judge layer)

    /// Enclosure of the probabilities over a box of w (softmax is monotone in each argument).
    pub fn probs_iv(&self, w: &[Iv]) -> Vec<Iv> {
        let one = Iv::point(1.0);
        let mut p = vec![Iv::zero(); self.np];
        for (i, &ki) in self.k.iter().enumerate() {
            let ws = &w[self.off[i]..self.off[i] + ki - 1];
            let el: Vec<Iv> = ws.iter().map(|v| Iv::point(v.lo).exp()).collect();
            let eh: Vec<Iv> = ws.iter().map(|v| Iv::point(v.hi).exp()).collect();
            let sum = |e: &[Iv], skip: Option<usize>| {
                e.iter().enumerate().filter(|(t, _)| Some(*t) != skip).fold(Iv::zero(), |a, (_, b)| a.add(b))
            };
            let lo0 = one.div_pos(&one.add(&sum(&eh, None))).lo;
            let hi0 = one.div_pos(&one.add(&sum(&el, None))).hi;
            p[self.poff[i]] = Iv { lo: lo0, hi: hi0.min(1.0) };
            for s in 1..ki {
                let lo = el[s - 1].div_pos(&one.add(&el[s - 1]).add(&sum(&eh, Some(s - 1)))).lo;
                let hi = eh[s - 1].div_pos(&one.add(&eh[s - 1]).add(&sum(&el, Some(s - 1)))).hi;
                p[self.poff[i] + s] = Iv { lo: lo.max(0.0), hi: hi.min(1.0) };
            }
        }
        p
    }
    fn inc_iv(&self, p: &[Iv]) -> Vec<Iv> {
        (0..self.n)
            .map(|c| {
                self.inc[c].iter().fold(Iv::zero(), |a, (v, co, _)| a.add(&v.iter().fold(*co, |m, &j| m.mul(&p[j]))))
            })
            .collect()
    }
    /// Enclosure of DF over a box of w.
    fn jac_iv(&self, p: &[Iv]) -> Vec<Vec<Iv>> {
        let mut dp = vec![vec![Iv::zero(); self.n]; self.np];
        for (i, &ki) in self.k.iter().enumerate() {
            for t in 1..ki {
                let col = self.off[i] + t - 1;
                let xt = p[self.poff[i] + t];
                for s in 0..ki {
                    let xs = p[self.poff[i] + s];
                    dp[self.poff[i] + s][col] =
                        if s == t { xs.mul(&Iv::point(1.0).sub(&xt)) } else { xs.mul(&xt).neg() };
                }
            }
        }
        let mut j = vec![vec![Iv::zero(); self.n]; self.n];
        for c in 0..self.n {
            j[c][c] = Iv::point(1.0);
            for (vars, co, _) in &self.inc[c] {
                for (a, &va) in vars.iter().enumerate() {
                    let rest = vars.iter().enumerate().filter(|(b, _)| *b != a).fold(*co, |m, (_, &vb)| m.mul(&p[vb]));
                    for col in 0..self.n {
                        j[c][col] = j[c][col].add(&rest.mul(&dp[va][col]));
                    }
                }
            }
        }
        j
    }
}

/// Any map judged by the covering tests: interval enclosures of F and of DF on a box (judge layer), and plain
/// floating-point values (search layer). `Map` (multiplicative weights of a finite game) is one implementation;
/// other maps (gradient descent, …) implement the same trait and reuse the judge, the search and the report.
pub trait CoverMap: Sync {
    fn dim(&self) -> usize;
    /// enclosure of F(x) for every x in the box
    fn eval_iv(&self, x: &[Iv]) -> Vec<Iv>;
    /// enclosure of DF(x) for every x in the box
    fn jac_box_iv(&self, x: &[Iv]) -> Vec<Vec<Iv>>;
    fn step_f(&self, x: &[f64]) -> Vec<f64>;
    fn jac_f(&self, x: &[f64]) -> Vec<Vec<f64>>;
}

impl CoverMap for Map {
    fn dim(&self) -> usize {
        self.n
    }
    fn eval_iv(&self, x: &[Iv]) -> Vec<Iv> {
        let inc = self.inc_iv(&self.probs_iv(x));
        (0..self.n).map(|i| x[i].add(&inc[i])).collect()
    }
    fn jac_box_iv(&self, x: &[Iv]) -> Vec<Vec<Iv>> {
        self.jac_iv(&self.probs_iv(x))
    }
    fn step_f(&self, x: &[f64]) -> Vec<f64> {
        Map::step_f(self, x)
    }
    fn jac_f(&self, x: &[f64]) -> Vec<Vec<f64>> {
        Map::jac_f(self, x)
    }
}

/// The p-th iterate F^p of a map, judged like any map: enclosures composed step by step, DF^p enclosed by the
/// product of the enclosures of DF on the successive image boxes (chain rule). h_top(F) ≥ h_top(F^p) / p.
pub struct Power<'a, M: CoverMap> {
    pub map: &'a M,
    pub p: usize,
}

impl<M: CoverMap> CoverMap for Power<'_, M> {
    fn dim(&self) -> usize {
        self.map.dim()
    }
    fn eval_iv(&self, x: &[Iv]) -> Vec<Iv> {
        (0..self.p).fold(x.to_vec(), |b, _| self.map.eval_iv(&b))
    }
    fn jac_box_iv(&self, x: &[Iv]) -> Vec<Vec<Iv>> {
        let n = self.map.dim();
        let mut b = x.to_vec();
        let mut j: Vec<Vec<Iv>> =
            (0..n).map(|a| (0..n).map(|c| Iv::point(if a == c { 1.0 } else { 0.0 })).collect()).collect();
        for _ in 0..self.p {
            let d = self.map.jac_box_iv(&b);
            j = (0..n)
                .map(|a| (0..n).map(|c| (0..n).fold(Iv::zero(), |s, k| s.add(&d[a][k].mul(&j[k][c])))).collect())
                .collect();
            b = self.map.eval_iv(&b);
        }
        j
    }
    fn step_f(&self, x: &[f64]) -> Vec<f64> {
        (0..self.p).fold(x.to_vec(), |z, _| self.map.step_f(&z))
    }
    fn jac_f(&self, x: &[f64]) -> Vec<Vec<f64>> {
        let n = self.map.dim();
        let mut z = x.to_vec();
        let mut j = DMatrix::<f64>::identity(n, n);
        for _ in 0..self.p {
            let d = self.map.jac_f(&z);
            j = DMatrix::from_fn(n, n, |a, b| d[a][b]) * j;
            z = self.map.step_f(&z);
        }
        (0..n).map(|a| (0..n).map(|b| j[(a, b)]).collect()).collect()
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Charts and the judge

/// N = c + M [−1, 1]^n; `l` encloses M^{-1} (exact rational inverse, then outward rounding); u unstable coordinates
/// (the first u); `fibre` parameter coordinates (the last `fibre`), carried by a lifted map (x, λ) ↦ (F(x; λ), λ):
/// they are neither expanded nor contracted, so the covering test leaves them free and checks (S) only on the
/// state coordinates u … n − fibre (THEORIE-GD, proposition H′: one covering relation for every λ of the box).
#[derive(Clone, Debug)]
pub struct Chart {
    pub c: Vec<f64>,
    pub m: Vec<Vec<f64>>,
    pub l: Vec<Vec<Iv>>,
    pub u: usize,
    pub fibre: usize,
}

fn exact_inverse(m: &[Vec<f64>]) -> Option<Vec<Vec<Rational>>> {
    let n = m.len();
    let mut a: Vec<Vec<Rational>> = (0..n)
        .map(|i| {
            let mut r: Vec<Rational> = m[i].iter().map(|&x| Rational::from_f64(x).unwrap()).collect();
            r.extend((0..n).map(|j| Rational::from((i == j) as i64)));
            r
        })
        .collect();
    for col in 0..n {
        let piv = (col..n).find(|&r| a[r][col] != 0)?;
        a.swap(col, piv);
        let pv = a[col][col].clone();
        for x in a[col].iter_mut() {
            *x /= &pv;
        }
        for r in 0..n {
            if r != col && a[r][col] != 0 {
                let f = a[r][col].clone();
                for j in 0..2 * n {
                    let t = Rational::from(&f * &a[col][j]);
                    a[r][j] -= t;
                }
            }
        }
    }
    Some(a.into_iter().map(|r| r[n..].to_vec()).collect())
}

impl Chart {
    pub fn new(c: Vec<f64>, m: Vec<Vec<f64>>, u: usize) -> Option<Chart> {
        let n = c.len();
        if n == 0
            || u > n
            || m.len() != n
            || m.iter().any(|r| r.len() != n)
            || c.iter().chain(m.iter().flatten()).any(|x| !x.is_finite())
        {
            return None;
        }
        let inv = exact_inverse(&m)?;
        if inv.iter().flatten().any(|q| !q.to_f64().abs().next_up().is_finite()) {
            return None;
        }
        let l = inv.iter().map(|r| r.iter().map(Iv::from_q).collect()).collect();
        Some(Chart { c, m, l, u, fibre: 0 })
    }
    /// The same chart with its last `fibre` coordinates declared as parameter coordinates.
    pub fn with_fibre(mut self, fibre: usize) -> Option<Chart> {
        (fibre < self.c.len() && self.u <= self.c.len() - fibre).then(|| {
            self.fibre = fibre;
            self
        })
    }
    fn point(&self, z: &[Iv]) -> Vec<Iv> {
        let n = self.c.len();
        (0..n).map(|i| (0..n).fold(Iv::point(self.c[i]), |a, j| a.add(&Iv::point(self.m[i][j]).mul(&z[j])))).collect()
    }
    pub fn to_json(&self) -> Value {
        let s = |x: f64| Rational::from_f64(x).unwrap().to_string();
        json!({"c": self.c.iter().map(|&x| s(x)).collect::<Vec<_>>(),
               "m": self.m.iter().map(|r| r.iter().map(|&x| s(x)).collect::<Vec<_>>()).collect::<Vec<_>>(),
               "c_f64": self.c, "u": self.u, "fibre": self.fibre})
    }
    pub fn from_json(v: &Value) -> Result<Chart, String> {
        let f = |x: &Value| -> Result<f64, String> {
            let q = crate::input::q(x)?;
            let f = q.to_f64();
            if Rational::from_f64(f).as_ref() != Some(&q) {
                return Err(format!("learning_cover: chart entry {q} is not a double"));
            }
            Ok(f)
        };
        let c =
            v["c"].as_array().ok_or("learning_cover: chart.c missing")?.iter().map(f).collect::<Result<Vec<_>, _>>()?;
        let m = v["m"]
            .as_array()
            .ok_or("learning_cover: chart.m missing")?
            .iter()
            .map(|r| r.as_array().ok_or("learning_cover: chart.m rows".to_string())?.iter().map(f).collect())
            .collect::<Result<Vec<Vec<f64>>, String>>()?;
        let u = v["u"].as_u64().and_then(|u| usize::try_from(u).ok()).ok_or("learning_cover: chart.u missing")?;
        if m.len() != c.len() || m.iter().any(|r| r.len() != c.len()) || u > c.len() {
            return Err("learning_cover: chart dimensions".into());
        }
        let fibre = match v.get("fibre") {
            None => 0,
            Some(p) => p.as_u64().and_then(|p| usize::try_from(p).ok()).ok_or("learning_cover: invalid chart.fibre")?,
        };
        Chart::new(c, m, u)
            .ok_or_else(|| "learning_cover: singular chart".to_string())?
            .with_fibre(fibre)
            .ok_or_else(|| "learning_cover: chart.fibre too large".to_string())
    }
}

/// f = L_w (F(c_v + M_v Z) − c_w) on a box Z: naive enclosure ∩ mean-value enclosure.
pub(crate) fn image<M: CoverMap>(map: &M, cv: &Chart, cw: &Chart, z: &[Iv]) -> Vec<Iv> {
    let n = map.dim();
    let raw = |zz: &[Iv]| -> (Vec<Iv>, Vec<Iv>) {
        let x = cv.point(zz);
        let fx = map.eval_iv(&x);
        let y: Vec<Iv> = (0..n).map(|i| fx[i].sub(&Iv::point(cw.c[i]))).collect();
        let f = (0..n).map(|i| (0..n).fold(Iv::zero(), |a, j| a.add(&cw.l[i][j].mul(&y[j])))).collect();
        (f, x)
    };
    let (naive, xbox) = raw(z);
    let z0: Vec<Iv> = z.iter().map(|v| Iv::point(v.mid())).collect();
    let (f0, _) = raw(&z0);
    let jf = map.jac_box_iv(&xbox);
    // J = L_w · DF · M_v
    let dfm: Vec<Vec<Iv>> = (0..n)
        .map(|i| (0..n).map(|j| (0..n).fold(Iv::zero(), |a, k| a.add(&jf[i][k].mul(&Iv::point(cv.m[k][j]))))).collect())
        .collect();
    (0..n)
        .map(|i| {
            let mv = (0..n).fold(f0[i], |a, j| {
                let jij = (0..n).fold(Iv::zero(), |s, k| s.add(&cw.l[i][k].mul(&dfm[k][j])));
                a.add(&jij.mul(&z[j].sub(&z0[j])))
            });
            Iv { lo: naive[i].lo.max(mv.lo), hi: naive[i].hi.min(mv.hi) }
        })
        .collect()
}

/// Proves pred (returns a margin > 0 when proved) on the box, bisecting the free coordinates. Some(min margin).
pub(crate) fn prove(
    z: Vec<Iv>,
    free: &[usize],
    depth: usize,
    pred: &(dyn Fn(&[Iv]) -> Option<f64> + Sync),
) -> Option<f64> {
    if let Some(m) = pred(&z) {
        return Some(m);
    }
    if depth == 0 || free.is_empty() {
        return None;
    }
    // hopeless box: the test already fails at the centre (point enclosure) — no subdivision can prove it
    let centre: Vec<Iv> = z.iter().map(|v| Iv::point(v.mid())).collect();
    pred(&centre)?;
    let k = *free.iter().max_by(|&&a, &&b| (z[a].hi - z[a].lo).partial_cmp(&(z[b].hi - z[b].lo)).unwrap()).unwrap();
    let mid = z[k].mid();
    let (mut a, mut b) = (z.clone(), z);
    a[k].hi = mid;
    b[k].lo = mid;
    // depth-first with early exit: the first failure stops the whole test
    let ra = prove(a, free, depth - 1, pred)?;
    let rb = prove(b, free, depth - 1, pred)?;
    Some(ra.min(rb))
}

/// Floating value of f at a point of the cube (for the choice of the signs s_i; not part of the proof).
pub(crate) fn image_f<M: CoverMap>(map: &M, cv: &Chart, cw: &Chart, z: &[f64]) -> Vec<f64> {
    let n = map.dim();
    let x: Vec<f64> = (0..n).map(|i| cv.c[i] + (0..n).map(|j| cv.m[i][j] * z[j]).sum::<f64>()).collect();
    let y = map.step_f(&x);
    (0..n).map(|i| (0..n).map(|j| cw.l[i][j].mid() * (y[j] - cw.c[j])).sum()).collect()
}

/// Covering test of one edge: Some(min margin) if (M) and (S) are proved.
pub fn edge_margin<M: CoverMap>(map: &M, cv: &Chart, cw: &Chart, rules: &Rules) -> Option<f64> {
    edge_margin_for_fibre(map, cv, cw, rules, 0)
}

fn edge_margin_for_fibre<M: CoverMap>(map: &M, cv: &Chart, cw: &Chart, rules: &Rules, fibre: usize) -> Option<f64> {
    let n = map.dim();
    // At least one state coordinate must be tested. The chart cannot authorize its own exemptions.
    if fibre >= n
        || cv.c.len() != n
        || cw.c.len() != n
        || cv.u != cw.u
        || cv.u > n - fibre
        || cv.fibre != fibre
        || cw.fibre != fibre
    {
        return None;
    }
    let u = cv.u;
    let stable = n - u - cv.fibre;
    let cube = vec![Iv { lo: -1.0, hi: 1.0 }; n];
    let mut tests: Vec<(Vec<Iv>, Vec<usize>, usize, f64)> = vec![]; // (box, free coordinates, i, required sign)
    for i in 0..u {
        let mut ep = vec![0.0; n];
        ep[i] = 1.0;
        let mut em = vec![0.0; n];
        em[i] = -1.0;
        let s = if image_f(map, cv, cw, &ep)[i] >= image_f(map, cv, cw, &em)[i] { 1.0 } else { -1.0 };
        for side in [1.0, -1.0] {
            let mut z = cube.clone();
            z[i] = Iv::point(side);
            tests.push((z, (0..n).filter(|&j| j != i).collect(), i, s * side));
        }
    }
    let margins: Vec<Option<f64>> = (0..tests.len() + stable)
        .into_par_iter()
        .map(|t| {
            if t < tests.len() {
                let (z, free, i, s) = &tests[t];
                let (i, s) = (*i, *s);
                prove(z.clone(), free, rules.depth, &|zz: &[Iv]| {
                    let f = image(map, cv, cw, zz)[i];
                    let m = if s > 0.0 { f.lo - 1.0 } else { -1.0 - f.hi };
                    (m > 0.0).then_some(m)
                })
            } else {
                let i = u + t - tests.len();
                let free: Vec<usize> = (0..n).collect();
                prove(cube.clone(), &free, rules.depth, &|zz: &[Iv]| {
                    let f = image(map, cv, cw, zz)[i];
                    let m = (1.0 - f.hi).min(f.lo + 1.0);
                    (m > 0.0).then_some(m)
                })
            }
        })
        .collect();
    let direct = margins.into_iter().try_fold(f64::INFINITY, |a, m| Some(a.min(m?))).filter(|m| m.is_finite());
    if direct.is_some() || u != n {
        return direct;
    }
    linear_homotopy_margin(map, cv, cw, rules)
}

/// Covering for u = n by a linear homotopy (THEORIE-CHAOS-JEUX §2, theorem J′): with L = M_w⁻¹ DF(c_v) M_v (any
/// fixed matrix works; this one is the natural choice), if ‖L x‖_∞ − ‖f(x) − L x‖_∞ > 1 on the boundary of the cube,
/// then h_t = (1 − t) f + t L never meets the cube on its boundary and ends at a linear map sending the boundary
/// outside: a covering relation in the sense of ZG04 (def. 6, u = n). Handles rotations (complex eigenvalues), where
/// the face-by-face test (M) fails. Returns the smallest margin ‖L x‖ − ‖f − L x‖ − 1.
fn linear_homotopy_margin<M: CoverMap>(map: &M, cv: &Chart, cw: &Chart, rules: &Rules) -> Option<f64> {
    let n = map.dim();
    let mv = DMatrix::from_fn(n, n, |a, b| cv.m[a][b]);
    let lw = inv_f(&cw.m)?;
    let d = map.jac_f(&cv.c);
    let lm = lw * DMatrix::from_fn(n, n, |a, b| d[a][b]) * mv;
    let l: Vec<Vec<f64>> = (0..n).map(|a| (0..n).map(|b| lm[(a, b)]).collect()).collect();
    let cube = vec![Iv { lo: -1.0, hi: 1.0 }; n];
    let faces: Vec<(Vec<Iv>, Vec<usize>)> = (0..n)
        .flat_map(|i| {
            let cube = cube.clone();
            [1.0, -1.0].into_iter().map(move |side| {
                let mut z = cube.clone();
                z[i] = Iv::point(side);
                (z, (0..n).filter(|&j| j != i).collect::<Vec<usize>>())
            })
        })
        .collect();
    let margins: Vec<Option<f64>> = faces
        .par_iter()
        .map(|(z, free)| {
            prove(z.clone(), free, rules.depth, &|zz: &[Iv]| {
                let f = image(map, cv, cw, zz);
                let lx: Vec<Iv> =
                    (0..n).map(|a| (0..n).fold(Iv::zero(), |s, b| s.add(&Iv::point(l[a][b]).mul(&zz[b])))).collect();
                // lower bound of ‖L x‖_∞ and upper bound of ‖f(x) − L x‖_∞ on the piece
                let low = lx
                    .iter()
                    .map(|v| {
                        if v.lo > 0.0 {
                            v.lo
                        } else if v.hi < 0.0 {
                            -v.hi
                        } else {
                            0.0
                        }
                    })
                    .fold(0.0, f64::max);
                let up = (0..n)
                    .map(|a| {
                        let g = f[a].sub(&lx[a]);
                        g.lo.abs().max(g.hi.abs())
                    })
                    .fold(0.0, f64::max);
                // strict test with an outward-rounded threshold: low > up + 1 exactly
                let thr = (up + 1.0).next_up();
                (low > thr).then_some(low - thr)
            })
        })
        .collect();
    margins.into_iter().try_fold(f64::INFINITY, |a, m| Some(a.min(m?)))
}

/// Disjointness of two parallelepipeds by a separating face normal of one of them (sufficient test).
pub fn disjoint(a: &Chart, b: &Chart) -> bool {
    let n = a.c.len();
    let cube = vec![Iv { lo: -1.0, hi: 1.0 }; n];
    for (p, q) in [(a, b), (b, a)] {
        let x = q.point(&cube);
        for i in 0..n {
            let e = (0..n).fold(Iv::zero(), |s, j| s.add(&p.l[i][j].mul(&x[j].sub(&Iv::point(p.c[j])))));
            if e.lo > 1.0 || e.hi < -1.0 {
                return true;
            }
        }
    }
    false
}

/// Judge of a whole certificate for one box of games: per-edge margins, disjointness, entropy bound.
pub fn judge<M: CoverMap>(map: &M, charts: &[Chart], edges: &[(usize, usize)], rules: &Rules) -> Value {
    judge_with_fibre(map, charts, edges, rules, 0)
}

/// Only poly_cover may supply a nonzero fibre after validating its lifted map and every parameter row.
pub(crate) fn judge_with_fibre<M: CoverMap>(
    map: &M,
    charts: &[Chart],
    edges: &[(usize, usize)],
    rules: &Rules,
    fibre: usize,
) -> Value {
    if charts.is_empty()
        || edges.is_empty()
        || fibre >= map.dim()
        || charts.iter().any(|c| c.fibre != fibre || c.c.len() != map.dim() || c.u > map.dim() - fibre)
        || edges.iter().any(|&(v, w)| v >= charts.len() || w >= charts.len())
    {
        return json!({"proved": false, "edge_margins": [], "disjoint": false, "rho_min":"0", "entropy_lower_bound":0.0});
    }
    let margins: Vec<Option<f64>> =
        edges.iter().map(|&(v, w)| edge_margin_for_fibre(map, &charts[v], &charts[w], rules, fibre)).collect();
    let nv = charts.len();
    let mut dis = true;
    for i in 0..nv {
        for j in i + 1..nv {
            dis &= disjoint(&charts[i], &charts[j]);
        }
    }
    let mut adj = vec![vec![0usize; nv]; nv];
    for &(v, w) in edges {
        adj[v][w] = 1;
    }
    let (rho_min, _) = collatz_wielandt(&adj);
    let proved = dis && margins.iter().all(|m| m.is_some()) && rho_min > 1;
    let h = if proved { crate::analysis::graph_entropy_lower(&rho_min) } else { 0.0 };
    json!({"proved": proved, "edge_margins": margins, "disjoint": dis, "rho_min": rho_min.to_string(),
           "entropy_lower_bound": h})
}

// ---------------------------------------------------------------------------------------------------------------
// Search (floating point)

fn newton<M: CoverMap>(map: &M, w0: &[f64], target: &[f64], m: usize, max_step: f64) -> Option<Vec<f64>> {
    let n = map.dim();
    let mut w = w0.to_vec();
    for _ in 0..60 {
        let mut z = w.clone();
        let mut j = DMatrix::<f64>::identity(n, n);
        for _ in 0..m {
            let jz = map.jac_f(&z);
            j = DMatrix::from_fn(n, n, |a, b| jz[a][b]) * j;
            z = map.step_f(&z);
        }
        let e = nalgebra::DVector::from_fn(n, |a, _| z[a] - target[a]);
        if !e.iter().all(|x| x.is_finite()) {
            return None;
        }
        if e.norm() < 1e-12 {
            return Some(w);
        }
        let mut d = j.lu().solve(&e)?;
        let dn = d.norm();
        if dn > max_step {
            d *= max_step / dn;
        }
        for a in 0..n {
            w[a] -= d[a];
        }
    }
    None
}

fn dist(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt()
}

/// Deterministic directions on the sphere (Halton points of [−1, 1]^n, normalised).
fn directions(n: usize, count: usize) -> Vec<Vec<f64>> {
    const PRIMES: [u64; 8] = [2, 3, 5, 7, 11, 13, 17, 19];
    let halton = |mut i: u64, b: u64| {
        let (mut f, mut r) = (1.0, 0.0);
        while i > 0 {
            f /= b as f64;
            r += f * (i % b) as f64;
            i /= b;
        }
        r
    };
    let mut out = vec![];
    for k in 0..n {
        for s in [1.0, -1.0] {
            let mut e = vec![0.0; n];
            e[k] = s;
            out.push(e);
        }
    }
    let mut i = 1u64;
    while out.len() < count.max(2 * n) {
        let v: Vec<f64> = (0..n).map(|k| 2.0 * halton(i, PRIMES[k % 8]) - 1.0).collect();
        let nn = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if nn > 1e-3 {
            out.push(v.iter().map(|x| x / nn).collect());
        }
        i += 1;
    }
    out
}

/// i-th Halton point of the unit ball (rejection-free: radius from the first coordinate, direction from the rest).
fn halton_ball(i: u64, n: usize) -> Vec<f64> {
    const PRIMES: [u64; 9] = [2, 3, 5, 7, 11, 13, 17, 19, 23];
    let h = |mut k: u64, b: u64| {
        let (mut f, mut r) = (1.0, 0.0);
        while k > 0 {
            f /= b as f64;
            r += f * (k % b) as f64;
            k /= b;
        }
        r
    };
    let v: Vec<f64> = (0..n).map(|k| 2.0 * h(i, PRIMES[k % 9]) - 1.0).collect();
    let nn = v.iter().map(|x| x * x).sum::<f64>().sqrt().max(1e-12);
    let rad = h(i, PRIMES[n % 9]).powf(1.0 / n as f64);
    v.iter().map(|x| rad * x / nn).collect()
}

fn grid(center: &[f64], half: f64, per_axis: usize) -> Vec<Vec<f64>> {
    let mut out = vec![vec![]];
    for c in center {
        out = out
            .into_iter()
            .flat_map(|p: Vec<f64>| {
                (0..per_axis).map(move |t| {
                    let mut q = p.clone();
                    q.push(c - half + 2.0 * half * (t as f64 + 0.5) / per_axis as f64);
                    q
                })
            })
            .collect();
    }
    out
}

fn dedupe(mut v: Vec<Vec<f64>>, tol: f64) -> Vec<Vec<f64>> {
    let mut out: Vec<Vec<f64>> = vec![];
    v.retain(|w| w.iter().all(|x| x.is_finite()));
    for w in v {
        if out.iter().all(|o| dist(o, &w) > tol) {
            out.push(w);
        }
    }
    out
}

/// Interior fixed points (F(w) = w) found by Newton from the seed grid around 0.
pub fn fixed_points<M: CoverMap>(map: &M, rules: &Rules) -> Vec<Vec<f64>> {
    let zero = vec![0.0; map.dim()];
    let seeds = grid(&zero, rules.seed_box, rules.seed_grid.min(8));
    let id = |w: &[f64]| -> Vec<f64> { w.to_vec() };
    let sols: Vec<Vec<f64>> = seeds
        .par_iter()
        .filter_map(|s| {
            // F(w) − w = 0: Newton on the increment, through a one-step solve with a moving target
            let mut w = s.clone();
            for _ in 0..80 {
                let fw = map.step_f(&w);
                let e: Vec<f64> = (0..map.dim()).map(|a| fw[a] - id(&w)[a]).collect();
                if !e.iter().all(|x| x.is_finite()) {
                    return None;
                }
                if e.iter().map(|x| x * x).sum::<f64>().sqrt() < 1e-13 {
                    return Some(w);
                }
                let j = map.jac_f(&w);
                let a = DMatrix::from_fn(map.dim(), map.dim(), |r, c| j[r][c] - (r == c) as i32 as f64);
                let d = a.lu().solve(&nalgebra::DVector::from_vec(e))?;
                let dn = d.norm();
                let sc = if dn > 1.0 { 1.0 / dn } else { 1.0 };
                for r in 0..map.dim() {
                    w[r] -= sc * d[r];
                }
            }
            None
        })
        .collect();
    dedupe(sols, 1e-8)
}

/// Real eigen-decomposition (columns = unit eigenvectors, unstable first). None if an eigenvalue is complex,
/// repeated, or of modulus 1.
pub fn eigen(j: &[Vec<f64>]) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
    // Real Jordan basis: a real eigenvalue gives its eigenvector; a complex pair a ± ib gives Re v and Im v (the
    // chart then rotates and scales inside the pair, handled by the linear-homotopy covering test). Returned
    // "eigenvalues": the real eigenvalue, or the modulus (twice) for a pair; columns sorted by decreasing modulus.
    let n = j.len();
    let a = DMatrix::from_fn(n, n, |r, c| j[r][c]);
    let ca = a.map(|x| nalgebra::Complex::new(x, 0.0));
    let ev = a.clone().complex_eigenvalues();
    let mut items: Vec<(f64, f64, Vec<f64>)> = vec![]; // (modulus, value or modulus, column)
    let mut used = vec![false; ev.len()];
    for (idx, z) in ev.iter().enumerate() {
        if used[idx] {
            continue;
        }
        used[idx] = true;
        if (z.norm() - 1.0).abs() < 1e-6 {
            return None;
        }
        let b = &ca - DMatrix::<nalgebra::Complex<f64>>::identity(n, n) * *z;
        let svd = b.svd(false, true);
        let vt = svd.v_t?;
        let (k, _) = svd.singular_values.iter().enumerate().min_by(|x, y| x.1.partial_cmp(y.1).unwrap())?;
        let v: Vec<nalgebra::Complex<f64>> = (0..n).map(|r| vt[(k, r)].conj()).collect();
        if z.im.abs() <= 1e-9 * (1.0 + z.re.abs()) {
            // real eigenvalue: rotate the complex null vector to a real one
            let (piv, _) = v.iter().enumerate().max_by(|x, y| x.1.norm().partial_cmp(&y.1.norm()).unwrap())?;
            let ph = v[piv] / v[piv].norm();
            items.push((z.re.abs(), z.re, v.iter().map(|c| (c / ph).re).collect()));
        } else {
            // mark the conjugate as used
            let conj = (0..ev.len()).find(|&t| !used[t] && (ev[t] - z.conj()).norm() < 1e-9 * (1.0 + z.norm()))?;
            used[conj] = true;
            items.push((z.norm(), z.norm(), v.iter().map(|c| c.re).collect()));
            items.push((z.norm(), z.norm(), v.iter().map(|c| c.im).collect()));
        }
    }
    items.sort_by(|x, y| y.0.partial_cmp(&x.0).unwrap());
    let reals: Vec<f64> = items.iter().map(|t| t.1).collect();
    // repeated real eigenvalues (not pairs) are refused
    if ev.iter().enumerate().any(|(i, x)| {
        x.im.abs() <= 1e-9 && ev.iter().skip(i + 1).any(|y| y.im.abs() <= 1e-9 && (x.re - y.re).abs() < 1e-9)
    }) {
        return None;
    }
    // the chosen basis must be invertible
    let m = DMatrix::from_fn(n, n, |r, c| items[c].2[r]);
    m.clone().try_inverse()?;
    Some((reals, items.into_iter().map(|t| t.2).collect()))
}

fn inv_f(m: &[Vec<f64>]) -> Option<DMatrix<f64>> {
    let n = m.len();
    DMatrix::from_fn(n, n, |r, c| m[r][c]).try_inverse()
}

/// Snap-back chains z_0 → … → z_m → z*, z_0 near z*: candidates sorted by length then distance.
/// Preimages of z* other than z* (Newton from the seed grid).
pub fn preimages<M: CoverMap>(map: &M, zs: &[f64], rules: &Rules) -> Vec<Vec<f64>> {
    let seeds = grid(zs, rules.seed_box, rules.seed_grid);
    let pre: Vec<Vec<f64>> = seeds.par_iter().filter_map(|s| newton(map, s, zs, 1, 1.0)).collect();
    dedupe(pre, 1e-7).into_iter().filter(|p| dist(p, zs) > 1e-6).collect()
}

pub fn snap_back_chains<M: CoverMap>(map: &M, zs: &[f64], rules: &Rules) -> Vec<Vec<Vec<f64>>> {
    let n = map.dim();
    let pre = preimages(map, zs, rules);
    let dirs = directions(n, rules.directions);
    let mut cands: Vec<(usize, f64, Vec<Vec<f64>>)> = vec![];
    for m in 1..=rules.chain_max {
        let mut starts: Vec<(Vec<f64>, Vec<f64>)> = vec![];
        for p in &pre {
            for &r in &rules.start_radii {
                for d in &dirs {
                    starts.push((p.clone(), zs.iter().zip(d).map(|(a, b)| a + r * b).collect()));
                }
            }
        }
        // shooting: the sample points of the ball whose m-th image lands closest to each preimage
        let rmax = *rules.start_radii.last().unwrap();
        let land: Vec<(Vec<f64>, Vec<f64>)> = (1..=rules.samples as u64)
            .into_par_iter()
            .filter_map(|i| {
                let v = halton_ball(i, n);
                let w: Vec<f64> = zs.iter().zip(&v).map(|(a, b)| a + rmax * b).collect();
                let mut z = w.clone();
                for _ in 0..m {
                    z = map.step_f(&z);
                }
                z.iter().all(|x| x.is_finite()).then_some((w, z))
            })
            .collect();
        for p in &pre {
            let mut ds: Vec<(f64, &Vec<f64>)> = land.iter().map(|(w, z)| (dist(z, p), w)).collect();
            ds.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            for (_, w) in ds.iter().take(rules.best_seeds) {
                starts.push((p.clone(), (*w).clone()));
            }
        }
        let found: Vec<Vec<Vec<f64>>> = starts
            .par_iter()
            .filter_map(|(p, w0)| {
                let w = newton(map, w0, p, m, 0.1)?;
                let d0 = dist(&w, zs);
                if !(1e-4..=*rules.start_radii.last().unwrap() * 2.0).contains(&d0) {
                    return None;
                }
                let mut orb = vec![w];
                for _ in 0..m {
                    let z = map.step_f(orb.last().unwrap());
                    orb.push(z);
                }
                // the chain must leave the neighbourhood of z*: every later point farther than the start
                if orb[1..].iter().any(|z| dist(z, zs) <= d0) {
                    return None;
                }
                Some(orb)
            })
            .collect();
        for orb in found {
            if cands.iter().all(|(_, _, o)| o.len() != orb.len() || dist(&o[0], &orb[0]) > 1e-7) {
                cands.push((m, dist(&orb[0], zs), orb));
            }
        }
        if !cands.is_empty() {
            break;
        }
    }
    cands.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.partial_cmp(&b.1).unwrap()));
    cands.into_iter().map(|c| c.2).collect()
}

/// Charts for the snap-back graph: vertex 0 = box around z*, vertices 1..=m+1 = boxes around z_0..z_m.
pub fn snap_back_charts<M: CoverMap>(
    map: &M,
    zs: &[f64],
    vecs: &[Vec<f64>],
    u: usize,
    orb: &[Vec<f64>],
    r: f64,
    th: f64,
) -> Option<Vec<Chart>> {
    let n = map.dim();
    let mb: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| vecs[j][i] * r).collect()).collect();
    let mut charts = vec![Chart::new(zs.to_vec(), mb.clone(), u)?];
    // unstable columns of a source box are θ times the linear preimage of the target, stable columns 1/θ times
    let scale = DMatrix::from_fn(n, n, |a, b| {
        if a != b {
            0.0
        } else if a < u {
            th
        } else {
            1.0 / th
        }
    });
    let mut next = DMatrix::from_fn(n, n, |a, b| mb[a][b]);
    let mut back: Vec<Chart> = vec![];
    for z in orb.iter().rev() {
        let jinv = inv_f(&map.jac_f(z))?;
        let m = jinv * &next * &scale;
        next = m.clone();
        back.push(Chart::new(z.clone(), (0..n).map(|a| (0..n).map(|b| m[(a, b)]).collect()).collect(), u)?);
    }
    back.reverse();
    charts.extend(back);
    Some(charts)
}

pub fn snap_back_edges(m: usize) -> Vec<(usize, usize)> {
    let mut e = vec![(0, 0), (0, 1)];
    for j in 1..=m {
        e.push((j, j + 1));
    }
    e.push((m + 1, 0));
    e
}

/// h(F) >= h(F^period) / period. Divide by the exact integer, rounding down.
fn per_step(rep: &mut Value, period: usize) {
    use rug::{float::Round, ops::DivAssignRound};
    let mut h = rug::Float::with_val(53, rep["entropy_lower_bound"].as_f64().unwrap_or(0.0));
    h.div_assign_round(period, Round::Down);
    rep["entropy_lower_bound"] = json!(h.to_f64_round(Round::Down));
    rep["period"] = json!(period);
}

/// Judge over a box of games, splitting the box when needed. Returns (all proved, leaves, worst report).
fn judge_box(
    game: &Game,
    period: usize,
    charts: &[Chart],
    edges: &[(usize, usize)],
    rules: &Rules,
    depth: usize,
) -> (bool, usize, Value) {
    let mut rep = judge(&Power { map: &game.map(), p: period }, charts, edges, rules);
    per_step(&mut rep, period);
    if rep["proved"].as_bool() == Some(true) {
        return (true, 1, rep);
    }
    if depth == 0 {
        return (false, 1, rep);
    }
    match game.split() {
        None => (false, 1, rep),
        Some((g1, g2)) => {
            let a = judge_box(&g1, period, charts, edges, rules, depth - 1);
            if !a.0 {
                return a;
            }
            let b = judge_box(&g2, period, charts, edges, rules, depth - 1);
            let h = a.2["entropy_lower_bound"]
                .as_f64()
                .unwrap_or(0.0)
                .min(b.2["entropy_lower_bound"].as_f64().unwrap_or(0.0));
            let mut worst = if b.0 { a.2 } else { b.2 };
            worst["entropy_lower_bound"] = json!(h);
            (a.0 && b.0, a.1 + b.1, worst)
        }
    }
}

/// Search on the midpoint game, keep the charts with the largest midpoint margin, judge them on the whole box.
fn search_one(game: &Game, rules: &Rules) -> Value {
    let mid0 = game.midpoint().map();
    let map0 = game.map();
    let mut tried = vec![];
    for p in 1..=rules.max_period {
        let mid = Power { map: &mid0, p };
        let map = Power { map: &map0, p };
        let mut seen: Vec<Vec<f64>> = vec![];
        for zs in &fixed_points(&mid, rules) {
            // a point of smaller period, or of an orbit already tried, is skipped
            let near = |a: &[f64], b: &[f64]| a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-6);
            let mut orbit = vec![zs.clone()];
            for _ in 1..p {
                let z = mid0.step_f(orbit.last().unwrap());
                orbit.push(z);
            }
            if orbit[1..].iter().any(|z| near(z, zs)) || seen.iter().any(|s| orbit.iter().any(|z| near(z, s))) {
                continue;
            }
            seen.push(zs.clone());
            let Some((lams, vecs)) = eigen(&mid.jac_f(zs)) else {
                tried.push(json!({"period": p, "fixed_point": zs, "skipped": "complex, repeated or unit eigenvalue"}));
                continue;
            };
            let u = lams.iter().filter(|l| l.abs() > 1.0).count();
            if u == 0 {
                tried.push(json!({"period": p, "fixed_point": zs, "eigenvalues": lams, "skipped": "attracting"}));
                continue;
            }
            let chains = snap_back_chains(&mid, zs, rules);
            let mut best: Option<(f64, Vec<Chart>, Vec<(usize, usize)>, Value)> = None;
            for orb in chains.iter().take(rules.candidates) {
                for &r in &rules.radii {
                    for &th in &rules.thetas {
                        let Some(charts) = snap_back_charts(&mid, zs, &vecs, u, orb, r, th) else { continue };
                        let edges = snap_back_edges(orb.len() - 1);
                        let rep = judge(&mid, &charts, &edges, rules);
                        if rep["proved"].as_bool() != Some(true) {
                            continue;
                        }
                        let m = rep["edge_margins"]
                            .as_array()
                            .unwrap()
                            .iter()
                            .map(|x| x.as_f64().unwrap())
                            .fold(f64::INFINITY, f64::min);
                        if best.as_ref().is_none_or(|b| m > b.0) {
                            best = Some((
                                m,
                                charts,
                                edges,
                                json!({"period": p, "fixed_point": zs, "eigenvalues": lams, "orbit": orb, "radius": r,
                                       "theta": th, "midpoint_margin": m}),
                            ));
                        }
                    }
                }
            }
            if let Some((_, charts, edges, extra)) = best {
                let mut rep = judge(&map, &charts, &edges, rules);
                let ok = rep["proved"] == true;
                per_step(&mut rep, p);
                return json!({"proved": ok, "report": rep, "search": extra, "game": game.to_json(), "period": p,
                              "charts": charts.iter().map(|c| c.to_json()).collect::<Vec<_>>(),
                              "edges": edges.iter().map(|(a, b)| json!([a, b])).collect::<Vec<_>>()});
            }
            tried.push(json!({"period": p, "fixed_point": zs, "eigenvalues": lams, "chains": chains.len(),
                              "preimages": preimages(&mid, zs, rules).len()}));
        }
    }
    json!({"proved": false, "tried": tried, "game": game.to_json()})
}

/// Search on a box of games; a box that is not proved is split (widest entry) and each half searched again.
fn search_box(game: &Game, rules: &Rules, depth: usize, leaves: &mut Vec<Value>) -> bool {
    let r = search_one(game, rules);
    if r["proved"] == true {
        leaves.push(r);
        return true;
    }
    match (depth, game.split()) {
        (d, Some((g1, g2))) if d > 0 => {
            let a = search_box(&g1, rules, d - 1, leaves);
            let b = search_box(&g2, rules, d - 1, leaves);
            a && b
        }
        _ => {
            leaves.push(r);
            false
        }
    }
}

fn parse_edges(v: &Value) -> Result<Vec<(usize, usize)>, String> {
    v.as_array()
        .ok_or("learning_cover: edges missing")?
        .iter()
        .map(|e| match (e[0].as_u64(), e[1].as_u64()) {
            (Some(a), Some(b)) => Ok((a as usize, b as usize)),
            _ => Err("learning_cover: edge [v, w]".to_string()),
        })
        .collect()
}

/// Strict responses for simultaneous exponential MWU. In centered logits the two
/// increments are decreasing in the other logit (after relabeling for coordination).
/// Only a monotone graph can avoid both strict pure equilibria indefinitely.
/// This certifies convergence for absolutely continuous initial laws, not entropy.
pub fn basins_json(d: &Value) -> Result<Value, String> {
    let raw = &d["game"];
    if raw["strategies"] != json!([2, 2])
        || raw.get("population").is_some_and(|p| p != false)
        || raw.get("kind").is_some_and(|k| !k.is_string())
    {
        return Err("mwu_basins: expected a two-player, two-action game".into());
    }
    let game = Game::from_json(raw)?;
    // Pairs are (opposite, matching) against opponent actions 0 and 1, for each player.
    // A positive gap means the opposite action is strictly preferable.
    let mut gaps = vec![];
    for (i, pairs) in [[(2, 0), (1, 3)], [(1, 0), (2, 3)]].into_iter().enumerate() {
        for (u, v) in pairs {
            let (mut a, mut b) = (&game.payoffs[i][u], &game.payoffs[i][v]);
            if game.sign < 0 {
                std::mem::swap(&mut a, &mut b);
            }
            gaps.push((Rational::from(&a.0 - &b.1), Rational::from(&a.1 - &b.0)));
        }
    }
    let mut report = json!({"proved": false, "outcome": "not_concluded",
        "scope":"simultaneous_exponential_mwu", "opposite_action_gaps":gaps.iter()
        .map(|(lo,hi)| [lo.to_string(),hi.to_string()]).collect::<Vec<_>>()});
    let (graph, corners) = if gaps.iter().all(|(lo, _)| lo > &0) {
        ("increasing", [[1, 0], [0, 1]])
    } else if gaps.iter().all(|(_, hi)| hi < &0) {
        ("decreasing", [[0, 0], [1, 1]])
    } else {
        return Ok(report);
    };
    report["proved"] = json!(true);
    report["outcome"] = json!("almost_sure_convergence");
    report["initial_laws"] = json!("absolutely_continuous_wrt_area");
    report["possible_limits"] = json!(corners);
    report["exceptional_graph"] = json!(graph);
    report["exceptional_hausdorff_dimension"] = json!(1);
    Ok(report)
}

/// JSON command `learning_cover`.
/// - task "search": {"game": …} → snap-back certificate (search on the midpoint game, judge on the whole box);
/// - task "verify": {"game": …, "charts": […], "edges": […]} → judge only.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard();
    let game = Game::from_json(&d["game"])?;
    let task = d["task"].as_str().ok_or("learning_cover: task missing (search | verify)")?;
    let report = |period: usize, charts: &[Chart], edges: &[(usize, usize)], extra: Value| -> Value {
        let (ok, leaves, worst) = judge_box(&game, period, charts, edges, &rules, rules.param_depth);
        json!({"proved": ok, "parameter_leaves": leaves, "report": worst, "period": period,
               "charts": charts.iter().map(|c| c.to_json()).collect::<Vec<_>>(),
               "edges": edges.iter().map(|(a, b)| json!([a, b])).collect::<Vec<_>>(),
               "game": game.to_json(), "search": extra, "rules": rules.to_json()})
    };
    match task {
        "verify" => {
            let charts: Vec<Chart> = d["charts"]
                .as_array()
                .ok_or("learning_cover: charts missing")?
                .iter()
                .map(Chart::from_json)
                .collect::<Result<_, _>>()?;
            let edges = parse_edges(&d["edges"])?;
            if charts.iter().any(|c| c.fibre != 0) {
                return Err("learning_cover: chart.fibre must be zero for games".into());
            }
            if charts.is_empty() || edges.is_empty() {
                return Err("learning_cover: empty covering test".into());
            }
            if edges.iter().any(|&(a, b)| a >= charts.len() || b >= charts.len())
                || charts.iter().any(|c| c.c.len() != game.map().n)
            {
                return Err("learning_cover: edges or chart dimensions do not match".into());
            }
            // the certificate is a graph for F^p (p = 1 when absent)
            // Older flat search results stored the iterate only in the report.
            let period = match d.get("period").or_else(|| d["report"].get("period")) {
                None => 1,
                Some(p) => p.as_u64().and_then(|n| usize::try_from(n).ok()).ok_or("learning_cover: invalid period")?,
            };
            if period == 0 {
                return Err("learning_cover: period must be at least 1".into());
            }
            Ok(report(period, &charts, &edges, Value::Null))
        }
        "search" => {
            let mut leaves = vec![];
            let ok = search_box(&game, &rules, rules.param_depth, &mut leaves);
            let hmin = leaves
                .iter()
                .map(|l| l["report"]["entropy_lower_bound"].as_f64().unwrap_or(0.0))
                .fold(f64::INFINITY, f64::min);
            let nproved = leaves.iter().filter(|l| l["proved"] == true).count();
            let mut out = json!({"proved": ok, "leaves": leaves.len(), "leaves_proved": nproved,
                                 "entropy_lower_bound": if ok { hmin } else { 0.0 },
                                 "game": game.to_json(), "rules": rules.to_json()});
            if leaves.len() == 1 {
                // a single certificate: flat form (charts, edges, report)
                for k in ["charts", "edges", "report", "search", "tried", "period"] {
                    out[k] = leaves[0][k].clone();
                }
            } else {
                out["certificates"] = json!(leaves);
            }
            Ok(out)
        }
        "escape_measure" => {
            let levels = d["levels"].as_u64().ok_or("learning_cover: levels missing (escape_measure)")? as usize;
            escape_measure(&game, levels, &rules)
        }
        o => Err(format!("learning_cover: task \"{o}\" (search | verify | escape_measure)")),
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Measure side (THEORIE-CHAOS-JEUX §9): certified upper bound on the Lebesgue measure of the starts that never enter
// the traps of the strict pure equilibria. Mixed-strategy coordinates x ∈ [0, 1]^N, every player with two strategies.

/// Enclosure of the MWU map in mixed coordinates on a box of [0, 1]^N: x'_i = x_i e^{t_i} / (x_i e^{t_i} + 1 − x_i),
/// t_i = increment of player i; increasing in x_i and in t_i, so the two corners give the exact range (rounded out).
fn mixed_image(map: &Map, x: &[Iv]) -> Vec<Iv> {
    let mut p = vec![Iv::zero(); map.np];
    for (i, xi) in x.iter().enumerate() {
        p[map.poff[i]] = Iv::point(1.0).sub(xi);
        p[map.poff[i] + 1] = *xi;
    }
    let t = map.inc_iv(&p);
    let g = |xv: f64, tv: f64| -> Iv {
        let e = Iv::point(tv).exp();
        let num = Iv::point(xv).mul(&e);
        let den = num.add(&Iv::point(1.0 - xv));
        num.div_pos(&den)
    };
    x.iter()
        .enumerate()
        .map(|(i, xi)| {
            // 1 − x is exact for x a dyadic grid point (grid widths 2^-L)
            let lo = g(xi.lo, t[i].lo).lo.max(0.0);
            let hi = g(xi.hi, t[i].hi).hi.min(1.0);
            Iv { lo, hi }
        })
        .collect()
}

/// Trap of a pure profile s ∈ {0, 1}^N: the box where every x_i is within δ of s_i. Proved when each increment t_i has
/// the sign that pushes x_i toward s_i on the whole box (strict pure equilibrium, quantitatively). Then the box is
/// forward invariant and the cumulative payoffs move monotonically by at least the margin: the orbit converges to s.
fn trap(map: &Map, s: &[usize], delta: f64) -> Option<(Vec<Iv>, f64)> {
    let bx: Vec<Iv> =
        s.iter().map(|&si| if si == 1 { Iv { lo: 1.0 - delta, hi: 1.0 } } else { Iv { lo: 0.0, hi: delta } }).collect();
    let mut p = vec![Iv::zero(); map.np];
    for (i, xi) in bx.iter().enumerate() {
        p[map.poff[i]] = Iv::point(1.0).sub(xi);
        p[map.poff[i] + 1] = *xi;
    }
    let t = map.inc_iv(&p);
    let mut margin = f64::INFINITY;
    for (i, &si) in s.iter().enumerate() {
        let m = if si == 1 { t[i].lo } else { -t[i].hi };
        if m <= 0.0 {
            return None;
        }
        margin = margin.min(m);
    }
    Some((bx, margin))
}

/// Measure bound: cells of the uniform grid of [0, 1]^N, minus the cells inside a trap; edge i → j when the enclosure
/// of the image of cell i meets cell j; cells without an infinite forward path are removed (iterated). Every start
/// that never enters a trap lies in a surviving cell (its orbit is an infinite path), so its measure is at most
/// (number of survivors) · h^N. Each level subdivides the survivors of the previous one.
pub fn escape_measure(game: &Game, levels: usize, rules: &Rules) -> Result<Value, String> {
    if game.k.iter().any(|&k| k != 2) {
        return Err("learning_cover: escape_measure needs two strategies per player".into());
    }
    let map = game.map();
    let n = map.n;
    // traps: every pure profile, δ from a fixed ladder
    let mut traps: Vec<(Vec<usize>, Vec<Iv>, f64, f64)> = vec![];
    for code in 0..(1usize << n) {
        let s: Vec<usize> = (0..n).map(|i| (code >> i) & 1).collect();
        for &delta in &rules.trap_deltas {
            if let Some((bx, m)) = trap(&map, &s, delta) {
                traps.push((s.clone(), bx, delta, m));
                break;
            }
        }
    }
    if traps.is_empty() {
        return Err("learning_cover: no strict pure equilibrium (no trap)".into());
    }
    let in_trap =
        |lo: &[f64], hi: &[f64]| traps.iter().any(|(_, b, _, _)| (0..n).all(|i| b[i].lo <= lo[i] && hi[i] <= b[i].hi));
    let mut cells: Vec<Vec<i64>> = vec![vec![0; n]];
    let mut level_h = 1.0f64;
    let mut out = vec![];
    for level in 0..=levels {
        if level > 0 {
            cells = cells
                .iter()
                .flat_map(|c| {
                    (0..(1usize << n))
                        .map(move |o| (0..n).map(|i| 2 * c[i] + ((o >> i) & 1) as i64).collect::<Vec<i64>>())
                })
                .collect();
            level_h /= 2.0;
        }
        let h = level_h;
        cells.retain(|c| {
            let lo: Vec<f64> = c.iter().map(|&k| k as f64 * h).collect();
            let hi: Vec<f64> = c.iter().map(|&k| (k + 1) as f64 * h).collect();
            !in_trap(&lo, &hi)
        });
        let index: std::collections::HashMap<Vec<i64>, usize> =
            cells.iter().cloned().enumerate().map(|(i, c)| (c, i)).collect();
        let succ: Vec<Vec<usize>> = cells
            .par_iter()
            .map(|c| {
                let bx: Vec<Iv> = c.iter().map(|&k| Iv { lo: k as f64 * h, hi: (k + 1) as f64 * h }).collect();
                let im = mixed_image(&map, &bx);
                // grid range met by the enclosure (closed cells: a boundary contact counts)
                let rng: Vec<(i64, i64)> = im
                    .iter()
                    .map(|v| {
                        let a = ((v.lo / h).floor() as i64 - 1).max(0);
                        let b = ((v.hi / h).floor() as i64 + 1).min((1.0 / h) as i64 - 1);
                        (a, b)
                    })
                    .collect();
                let mut out = vec![];
                let mut cur: Vec<i64> = rng.iter().map(|r| r.0).collect();
                loop {
                    let meets = (0..n).all(|i| {
                        let (clo, chi) = (cur[i] as f64 * h, (cur[i] + 1) as f64 * h);
                        im[i].lo <= chi && clo <= im[i].hi
                    });
                    if meets {
                        if let Some(&j) = index.get(&cur) {
                            out.push(j);
                        }
                    }
                    let mut k = 0;
                    loop {
                        if k == n {
                            return out;
                        }
                        if cur[k] < rng[k].1 {
                            cur[k] += 1;
                            break;
                        }
                        cur[k] = rng[k].0;
                        k += 1;
                    }
                }
            })
            .collect();
        // prune cells without successors among the survivors, until stable
        let mut alive = vec![true; cells.len()];
        loop {
            let next: Vec<bool> = (0..cells.len()).map(|i| alive[i] && succ[i].iter().any(|&j| alive[j])).collect();
            if next == alive {
                break;
            }
            alive = next;
        }
        cells = cells.into_iter().zip(alive).filter(|(_, a)| *a).map(|(c, _)| c).collect();
        // exact bound: count · 2^{-level·n}
        let bound = Rational::from(cells.len()) / Rational::from(rug::Integer::from(1) << (level * n) as u32);
        out.push(json!({"level": level, "h": h, "cells": cells.len(), "measure_bound": bound.to_string(),
                        "measure_bound_f64": bound.to_f64()}));
        if cells.is_empty() {
            break;
        }
    }
    Ok(
        json!({"traps": traps.iter().map(|(s, _, d, m)| json!({"profile": s, "delta": d, "margin": m})).collect::<Vec<_>>(),
              "levels": out, "game": game.to_json(), "rules": rules.to_json()}),
    )
}
