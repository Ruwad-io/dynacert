//! Exact certificates for persistent binary linear observation under four budgets.
use super::{
    binary::{fields, label, tuple},
    local_repair::approx,
};
use crate::{
    api::q,
    lp::{self, Engine, Form, LpProblem, Status},
};
use rug::Rational as Q;
use serde_json::{json, Value};
use std::collections::BTreeMap;

// Each input packs at most 32 state bits then at most 32 innovation bits.
// Three output blocks of at most 32 bits fit in a u128. These are size
// limits on the exact graph, never a truncation of the reachable set.
const MAX_EDGES: usize = 16384;
const MAX_DIGITS: usize = 128;
const N: usize = 5;

type Space = Vec<u32>;
type Node = [Space; 4];
struct Mode {
    fresh: u32,
    next: Vec<u64>,
    public: Vec<u64>,
    private: Vec<u64>,
    output: Vec<u64>,
    cost: Q,
    probes: Q,
}

fn number(v: &Value) -> Result<Q, String> {
    if v.as_str().is_some_and(|s| s.len() > MAX_DIGITS) {
        return Err("coefficient too long".into());
    }
    q(v)
}
fn nonnegative(v: &Value) -> Result<Q, String> {
    let x = number(v)?;
    if x < 0 {
        return Err("negative cost or rate".into());
    }
    Ok(x)
}
fn bits(v: &Value) -> Result<u32, String> {
    let n = label(v)?;
    if n > 32 {
        return Err("at most 32 bits per block".into());
    }
    Ok(n as u32)
}
fn rows(v: &Value, n: u32) -> Result<Vec<u64>, String> {
    let r = v.as_array().filter(|a| a.len() <= 32).ok_or("invalid linear map")?;
    r.iter()
        .map(|x| {
            let z = label(x)?;
            if n < 64 && z >> n != 0 {
                Err("mask outside state and innovation bits".into())
            } else {
                Ok(z)
            }
        })
        .collect()
}
fn apply(rows: &[u64], x: u64) -> u32 {
    rows.iter().enumerate().fold(0, |v, (i, r)| v | (((r & x).count_ones() & 1) << i))
}

// Binary reduced basis, ordered by most significant pivot.
fn insert(space: &mut [u32; 32], mut x: u32) {
    for &p in space.iter().rev() {
        x = x.min(x ^ p)
    }
    if x == 0 {
        return;
    }
    for v in space.iter_mut() {
        *v = (*v).min(*v ^ x)
    }
    space[x.ilog2() as usize] = x;
}

impl Mode {
    fn read(v: &Value, d: u32) -> Result<Self, String> {
        fields(v, &["fresh", "next", "public", "private", "output", "cost", "probes"])?;
        let fresh = bits(&v["fresh"])?;
        let n = d + fresh;
        let next = rows(&v["next"], n)?;
        if next.len() != d as usize {
            return Err("one next row per state bit required".into());
        }
        Ok(Self {
            fresh,
            next,
            public: rows(&v["public"], n)?,
            private: rows(&v["private"], n)?,
            output: rows(&v["output"], n)?,
            cost: nonnegative(&v["cost"])?,
            probes: nonnegative(&v["probes"])?,
        })
    }

    // Column operations on (record, next state). A zero record column
    // contributes its state part to the image of the record kernel.
    fn advance(&self, u: &Space, kind: usize) -> (Space, i64) {
        let mut pivots = [(0u128, 0u32); 96];
        let mut image = [0u32; 32];
        let mut rank = 0;
        for x in u.iter().map(|&v| u64::from(v)).chain((0..self.fresh).map(|i| 1u64 << (self.next.len() + i as usize)))
        {
            let mut r = u128::from(apply(&self.public, x));
            if kind >= 2 {
                r |= u128::from(apply(&self.private, x)) << 32
            }
            if kind % 2 == 1 {
                r |= u128::from(apply(&self.output, x)) << 64
            }
            let mut y = apply(&self.next, x);
            while r != 0 {
                let p = &mut pivots[r.ilog2() as usize];
                if p.0 == 0 {
                    *p = (r, y);
                    rank += 1;
                    break;
                }
                r ^= p.0;
                y ^= p.1;
            }
            if r == 0 {
                insert(&mut image, y)
            }
        }
        (image.into_iter().filter(|x| *x != 0).collect(), rank)
    }
    fn step(&self, u: &Node) -> (Node, [Q; N]) {
        let mut rank = [0; 4];
        let next = std::array::from_fn(|i| {
            let (v, r) = self.advance(&u[i], i);
            rank[i] = r;
            v
        });
        let stored = |v: &Node| v[2].len() as i64 - v[3].len() as i64;
        let loss = rank[3] - rank[2] + stored(u) - stored(&next);
        debug_assert!(loss >= 0);
        (next, [Q::from(rank[0]), Q::from(rank[1]), Q::from(loss), self.cost.clone(), self.probes.clone()])
    }
}

struct Edge {
    from: usize,
    to: usize,
    excess: [Q; N],
}
struct Graph {
    edges: Vec<Edge>,
    size: usize,
    modes: usize,
}
struct Proof {
    flow: Vec<Q>,
    prices: Vec<Q>,
    potential: Vec<Q>,
}
fn vector(v: &Value, n: usize) -> Result<Vec<Q>, String> {
    tuple(v, n)?.iter().map(number).collect()
}
fn strings(v: &[Q]) -> Vec<String> {
    v.iter().map(ToString::to_string).collect()
}

impl Graph {
    fn read(v: &Value) -> Result<Self, String> {
        let d = bits(&v["state"])?;
        let modes = v["modes"]
            .as_array()
            .filter(|a| !a.is_empty() && a.len() <= 128)
            .ok_or("invalid mode menu")?
            .iter()
            .map(|a| Mode::read(a, d))
            .collect::<Result<Vec<_>, _>>()?;
        let r = nonnegative(&v["rate"])?;
        let s = nonnegative(&v["checks"])?;
        let b = [r.clone(), r + &s, s, nonnegative(&v["budget"])?, nonnegative(&v["sensing"])?];
        let root: Node = std::array::from_fn(|_| (0..d).map(|i| 1 << i).collect());
        let mut ids = BTreeMap::from([(root.clone(), 0)]);
        let mut nodes = vec![root];
        let mut edges = Vec::new();
        let mut from = 0;
        while from < nodes.len() {
            for mode in &modes {
                let (next, mut excess) = mode.step(&nodes[from]);
                let to = *ids.entry(next.clone()).or_insert_with(|| {
                    nodes.push(next);
                    nodes.len() - 1
                });
                if nodes.len() * modes.len() > MAX_EDGES {
                    return Err("reachable graph too large".into());
                }
                for (x, y) in excess.iter_mut().zip(&b) {
                    *x -= y
                }
                edges.push(Edge { from, to, excess })
            }
            from += 1;
        }
        Ok(Self { edges, size: nodes.len(), modes: modes.len() })
    }
    fn proof(&self, c: &Value) -> Result<Proof, String> {
        fields(c, &["flow", "prices", "potential"])?;
        Ok(Proof {
            flow: vector(&c["flow"], self.edges.len())?,
            prices: vector(&c["prices"], N)?,
            potential: vector(&c["potential"], self.size)?,
        })
    }

    fn judge(&self, w: &Proof) -> Result<(Q, Q), String> {
        if w.flow.iter().any(|a| *a < 0)
            || w.flow.iter().cloned().sum::<Q>() != 1
            || w.prices.iter().any(|a| !(0..=1).contains(a))
        {
            return Err("invalid mass or prices".into());
        }
        let mut net = vec![Q::new(); self.size];
        let mut mean = vec![Q::new(); N];
        let mut lower = None;
        for (e, f) in self.edges.iter().zip(&w.flow) {
            net[e.from] += f;
            net[e.to] -= f;
            let mut z = w.potential[e.from].clone() - &w.potential[e.to];
            for ((x, v), t) in mean.iter_mut().zip(&e.excess).zip(&w.prices) {
                *x += v.clone() * f;
                z += v.clone() * t;
            }
            lower = Some(lower.map_or(z.clone(), |a: Q| a.min(z)));
        }
        if net.iter().any(|a| *a != 0) {
            return Err("flow not balanced".into());
        }
        let upper = mean.into_iter().filter(|x| *x > 0).sum::<Q>();
        let lo = lower.unwrap().max(Q::new());
        if lo > upper {
            return Err("inconsistent bounds".into());
        }
        Ok((lo, upper))
    }

    // A unit circulation even if the numerical proposal cannot be recovered.
    fn fallback(&self) -> Proof {
        let mut seen = vec![false; self.size];
        let mut v = 0;
        while !seen[v] {
            seen[v] = true;
            v = self.edges[v * self.modes].to
        }
        let mut flow = vec![Q::new(); self.edges.len()];
        let start = v;
        loop {
            flow[v * self.modes] = Q::from(1);
            v = self.edges[v * self.modes].to;
            if v == start {
                break;
            }
        }
        let total = flow.iter().cloned().sum::<Q>();
        for x in &mut flow {
            *x /= &total
        }
        Proof { flow, prices: vec![Q::new(); N], potential: vec![Q::new(); self.size] }
    }
    fn search(&self) -> Proof {
        let mut best = self.fallback();
        let mut gap = self.judge(&best).expect("first cycle").1;
        if gap == 0 {
            return best;
        }
        let scale = self.edges.iter().map(|e| e.excess.iter().cloned().map(Q::abs).sum::<Q>()).max().unwrap();
        // Scores have absolute value <= 1 after normalization. Shortest
        // simple paths for centered scores need at most 2*(size-1).
        let radius = 2 * self.size;
        let mut p = LpProblem {
            n_rows: self.edges.len(),
            n_base: N + self.size,
            l: vec![],
            psi: vec![0.; self.edges.len()],
            c: 0.,
            form: Form::Margin,
        };
        for (i, e) in self.edges.iter().enumerate() {
            for (j, a) in e.excess.iter().enumerate() {
                let x = (a.clone() / &scale).to_f64() / 2.;
                p.psi[i] += x;
                if x != 0. {
                    p.l.push((i, j, x))
                }
            }
            if e.from != e.to {
                p.l.push((i, N + e.from, radius as f64));
                p.l.push((i, N + e.to, -(radius as f64)));
            }
        }
        let rules = lp::Rules { max_doublings: 0, ..lp::Rules::standard() };
        let sol = lp::solve_with(&p, Engine::Auto, &rules);
        if sol.status != Status::Optimal || sol.primal.len() != p.n_base || sol.dual.len() != p.n_rows {
            return best;
        }
        for eps in [1e-8, 1e-11, 0.] {
            let Some(prices) =
                sol.primal[..N].iter().map(|x| approx(((x + 1.) / 2.).clamp(0., 1.), eps)).collect::<Option<Vec<_>>>()
            else {
                continue;
            };
            let Some(potential) = sol.primal[N..]
                .iter()
                .map(|x| approx(x * radius as f64, eps).map(|v| v * &scale))
                .collect::<Option<Vec<_>>>()
            else {
                continue;
            };
            let Some(flow) = sol.dual.iter().map(|x| approx(x.clamp(0., 1.), eps)).collect::<Option<Vec<_>>>() else {
                continue;
            };
            let mut w = Proof { prices, potential, flow };
            if self.judge(&w).is_err() {
                w.flow = best.flow.clone()
            }
            if w.flow.iter().chain(&w.prices).chain(&w.potential).any(|x| x.to_string().len() > MAX_DIGITS) {
                continue;
            }
            if let Ok((lo, hi)) = self.judge(&w) {
                let diff = hi - lo;
                if diff < gap {
                    best = w;
                    gap = diff
                }
                if gap == 0 {
                    break;
                }
            }
        }
        best
    }
}
pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys = ["task", "state", "modes", "rate", "checks", "budget", "sensing", "certificate"];
    let g = Graph::read(d)?;
    let w = match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys[..7])?;
            g.search()
        }
        Some("verify") => {
            fields(d, &keys)?;
            g.proof(&d["certificate"])?
        }
        _ => return Err("expected search or verify".into()),
    };
    let (lo, hi) = g.judge(&w)?;
    Ok(json!({"verdict":if hi==0{"attainable"}else if lo>0{"impossible"}else{"inconclusive"},
        "lower":lo.to_string(),"upper":hi.to_string(),"vertices":g.size,"edges":g.edges.len(),
        "certificate":{"flow":strings(&w.flow),"prices":strings(&w.prices),"potential":strings(&w.potential)}}))
}
