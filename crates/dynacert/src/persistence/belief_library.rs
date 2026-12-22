//! Bound the optimal gain of a library of terminal claims over every hidden-state prior at fixed action budgets.
//! See BELIEF_LIBRARY.md. Claims are terminal scores, never unverified assertions about an infinite objective.
use super::{
    binary::{fields, index, tuple},
    matrix_game::Mix,
    probability::{dot, row, Matrix, Row},
};
use crate::api::q;
use plans::{Effort, Front};
use rug::{Integer, Rational as Q};
use serde_json::{json, Value};

mod plans;
mod safety;
mod supports;

struct Rules;
impl Rules {
    // Limit the transition tensor and the bit growth of exact policy vectors.
    const STATES: usize = 64;
    const LAYERS: usize = 8_192;
    const ACTIONS: usize = 16;
    const SIGNALS: usize = 8;
    const BUDGET: usize = 24;
    const SCALE_BITS: u32 = 256;
    // Incremental cross sums may be exponential, even in a short horizon.
    const WIDTH: usize = 128;
    const CANDIDATES: usize = 100_000;
    const COMPARISONS: usize = 4_000_000;
    // Input fractions for reconstructed distributions can be longer than the data.
    const WEIGHT_BYTES: usize = 1024;
    fn standard() -> Value {
        json!({"states":Self::STATES,"actions":Self::ACTIONS,"signals":Self::SIGNALS,
               "budget":Self::BUDGET,"support_layers":Self::LAYERS,"scale_bits":Self::SCALE_BITS,
               "width":Self::WIDTH,"candidates":Self::CANDIDATES,"comparison_bound":Self::COMPARISONS,
               "weight_bytes":Self::WEIGHT_BYTES})
    }
}

struct Action {
    cost: usize,
    signals: Vec<Matrix>,
}

struct Model {
    n: usize,
    actions: Vec<Action>,
}

fn list(v: &Value, max: usize) -> Result<&[Value], String> {
    v.as_array().filter(|x| x.len() <= max).map(Vec::as_slice).ok_or("list length out of range".into())
}

fn support(v: &Value, n: usize) -> Result<Row, String> {
    let mut r = vec![Q::new(); n];
    for state in list(v, n)? {
        let i = index(state, n)?;
        if r[i] != 0 {
            return Err("duplicate state".into());
        }
        r[i] = Q::from(1);
    }
    Ok(r)
}

impl Model {
    fn read(d: &Value) -> Result<Self, String> {
        let n = index(&d["states"], Rules::STATES + 1)?;
        if n == 0 {
            return Err("no states".into());
        }
        let mut actions = Vec::new();
        let mut scale = Integer::from(1);
        for a in list(&d["actions"], Rules::ACTIONS)? {
            fields(a, &["cost", "signals"])?;
            let cost = index(&a["cost"], Rules::BUDGET + 1)?;
            if cost == 0 {
                return Err("action costs must be positive".into());
            }
            let mut signals = Vec::new();
            let mut sums = vec![Q::new(); n];
            for v in list(&a["signals"], Rules::SIGNALS)? {
                let mut m = Vec::new();
                for (i, r) in tuple(v, n)?.iter().enumerate() {
                    let line = row(r, n)?;
                    for x in &line {
                        scale.lcm_mut(x.denom());
                        if scale.significant_bits() > Rules::SCALE_BITS {
                            return Err("transition scale too large".into());
                        }
                        sums[i] += x;
                    }
                    m.push(line);
                }
                signals.push(m);
            }
            if sums.iter().any(|x| x != &1) {
                return Err("each joint transition row must sum to one".into());
            }
            actions.push(Action { cost, signals })
        }
        Ok(Self { n, actions })
    }
}

struct Arm {
    terminal: Matrix,
    budget: usize,
}

impl Arm {
    fn read(v: &Value, n: usize) -> Result<Self, String> {
        fields(v, &["budget", "supports"])?;
        let budget = index(&v["budget"], Rules::BUDGET + 1)?;
        let terminal = list(&v["supports"], Rules::WIDTH)?.iter().map(|s| support(s, n)).collect::<Result<_, _>>()?;
        Ok(Self { terminal, budget })
    }
}

fn strings(v: &Row) -> Vec<String> {
    v.iter().map(ToString::to_string).collect()
}

fn probability(v: &Value) -> Result<Q, String> {
    if v.as_str().is_some_and(|s| s.len() > Rules::WEIGHT_BYTES) {
        return Err("weight too long".into());
    }
    let p = q(v)?;
    if !(0..=1).contains(&p) {
        return Err("invalid probability".into());
    }
    Ok(p)
}

fn unit(w: &Row) -> Result<(), String> {
    if w.iter().sum::<Q>() != 1 {
        return Err("probabilities must sum to one".into());
    }
    Ok(())
}

struct Witness {
    prior: Row,
    cover: Matrix,
}

impl Witness {
    fn read(v: &Value, n: usize, m: usize, k: usize) -> Result<Self, String> {
        fields(v, &["prior", "cover"])?;
        let prior = tuple(&v["prior"], n)?.iter().map(probability).collect::<Result<Row, _>>()?;
        unit(&prior)?;
        let mut cover = Vec::new();
        for row in tuple(&v["cover"], k)? {
            let mut dist = vec![Q::new(); m];
            for pair in list(row, m)? {
                let pair = tuple(pair, 2)?;
                let j = index(&pair[0], m)?;
                let p = probability(&pair[1])?;
                if dist[j] != 0 || p == 0 {
                    return Err("duplicate or zero cover weight".into());
                }
                dist[j] = p;
            }
            unit(&dist)?;
            cover.push(dist);
        }
        Ok(Self { prior, cover })
    }
    fn json(&self) -> Value {
        let cover = self
            .cover
            .iter()
            .map(|w| {
                w.iter()
                    .enumerate()
                    .filter(|(_, p)| **p > 0)
                    .map(|(i, p)| json!([i, p.to_string()]))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        json!({"prior":strings(&self.prior),"cover":cover})
    }
    fn search(n: usize, before: &Front, after: &Front) -> Self {
        let mut prior = Mix::pure(n, 0);
        let mut best = Q::new();
        let mut cover = Vec::new();
        for v in after.top() {
            let cols = before
                .top()
                .iter()
                .map(|u| v.score.iter().zip(&u.score).map(|(x, y)| x.clone() - y).collect::<Row>())
                .collect::<Matrix>();
            if let Some(i) = cols.iter().position(|c| c.iter().all(|x| x <= &0)) {
                cover.push(Mix::pure(cols.len(), i));
                continue;
            }
            let mix = Mix::propose(&cols);
            let low = cols.iter().map(|c| dot(&mix.row, c)).min().unwrap();
            if low > best {
                best = low;
                prior = mix.row;
            }
            cover.push(mix.column);
        }
        Self { prior, cover }
    }

    fn upper(&self, before: &Front, after: &Front) -> Q {
        let mut bound = Q::new();
        for (v, w) in after.top().iter().zip(&self.cover) {
            let mut diff = v.score.clone();
            for (p, u) in w.iter().zip(before.top()).filter(|(p, _)| **p > 0) {
                for (d, x) in diff.iter_mut().zip(&u.score) {
                    *d -= p.clone() * x;
                }
            }
            bound = bound.max(diff.into_iter().max().unwrap());
        }
        bound
    }
}

fn compare(d: &Value) -> Result<Value, String> {
    fields(d, &["task", "states", "actions", "before", "after", "certificate"])?;
    let model = Model::read(d)?;
    let n = model.n;
    let a = Arm::read(&d["before"], n)?;
    let b = Arm::read(&d["after"], n)?;
    let mut effort = Effort::default();
    let (before, after) = match Front::build(&model, &a, &mut effort)
        .and_then(|f| Front::build(&model, &b, &mut effort).map(|g| (f, g)))
    {
        Ok(pair) => pair,
        Err(reason) => {
            return Ok(json!({"verdict":"not_concluded","reason":reason,
                      "work":effort.json(),"limits":Rules::standard()}))
        }
    };
    report(&model, &before, &after, &effort, d.get("certificate"))
}

fn report(
    model: &Model,
    before: &Front,
    after: &Front,
    effort: &Effort,
    supplied: Option<&Value>,
) -> Result<Value, String> {
    let n = model.n;
    let m = before.top().len();
    let k = after.top().len();
    let certificate = match supplied {
        Some(v) => v.clone(),
        None => Witness::search(n, before, after).json(),
    };
    // Read back our own proposed witness just as strictly as an external one.
    let cert = match Witness::read(&certificate, n, m, k) {
        Ok(w) => w,
        Err(reason) if supplied.is_none() => {
            return Ok(json!({"verdict":"not_concluded",
            "reason":reason,"limits":Rules::standard()}))
        }
        Err(reason) => return Err(reason),
    };
    let (i, x) = before.best(&cert.prior);
    let (j, y) = after.best(&cert.prior);
    let lower = (y.clone() - &x).max(Q::new());
    let upper = cert.upper(before, after);
    if lower > upper {
        return Err("inconsistent game bounds".into());
    }
    let verdict = if lower == upper { "exact" } else { "bounded" };
    Ok(json!({"verdict":verdict,"lower":lower.to_string(),"upper":upper.to_string(),
        "before":{"score":x.to_string(),"plan":before.policy(model,i),"width":m},
        "after":{"score":y.to_string(),"plan":after.policy(model,j),"width":k},
        "work":effort.json(),"certificate":certificate,"limits":Rules::standard()}))
}

/// Supply a finite hidden-state model, two libraries and their remaining
/// worst-case budgets. An optional certificate disables all LP search.
pub fn call_json(d: &Value) -> Result<Value, String> {
    match d.get("task").unwrap_or(&json!("compare")).as_str() {
        Some("compare") => compare(d),
        Some("discover" | "verify" | "safety" | "eventual") => safety::call(d),
        _ => Err("unknown belief_library task".into()),
    }
}
