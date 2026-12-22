//! Learn an exact four-class stochastic invariant, verify signed membership and transport its bound to new controls.
//! The proof system and the meaning of each verdict are specified in POWER_INVARIANT.md.
use super::{
    binary::{fields, index, tuple},
    probability::Matrix,
    quotient::{Limits, Projection, System},
};
use crate::api::q;
use rug::{ops::Pow, Integer, Rational as Q};
use serde_json::{json, Value};
use ticket::{Mass, Ticket};
use words::Recipe;

mod lean;
mod ticket;
mod words;

const LIMITS: Limits = Limits { states: 48, actions: 24, bytes: 1024, scale_bits: 8192 };
const MAX_EXP: u32 = 1024;
const PARAM_BYTES: usize = 512;
const POINT_BYTES: usize = 4096;

fn scalar(v: &Value, max: usize) -> Result<Q, String> {
    if v.as_str().is_some_and(|s| s.len() > max) {
        return Err("coefficient too long".into());
    }
    q(v)
}

struct Rule {
    threshold: Q,
    exponent: u32,
    u: Q,
    w: Q,
    v: Q,
    k: Q,
    theta: Q,
}

impl Rule {
    fn new(t: Q, n: u32) -> Result<Self, String> {
        if t <= 0 || t > Q::from((1, 2)) || t.to_string().len() > PARAM_BYTES || n == 0 || n > MAX_EXP {
            return Err("threshold or exponent out of range".into());
        }
        let u = Q::from((1, Integer::from(1) << n));
        let base = (t.clone() / 256u32).pow(2u32) / 64u32;
        let tiny = (t.clone().pow(2u32) / 64u32).pow(2u32) / 64u32;
        if u > base || u > tiny {
            return Err("the two rate bounds are required".into());
        }
        Ok(Self::at_rate(t, n, u))
    }
    fn at_rate(t: Q, n: u32, u: Q) -> Self {
        let w = u.clone() * Q::from((3, 2));
        let v = u.clone() * &w;
        let k = t.clone() / 16;
        let theta = t.clone() / 2;
        Self { threshold: t, exponent: n, u, w, v, k, theta }
    }
    fn parse(v: &Value) -> Result<Self, String> {
        fields(v, &["threshold", "exponent"])?;
        let n = v["exponent"].as_u64().and_then(|i| u32::try_from(i).ok()).ok_or("integer exponent required")?;
        Self::new(scalar(&v["threshold"], PARAM_BYTES)?, n)
    }
    fn infer(x: &Matrix) -> Option<Self> {
        let u = &x[0][2];
        if u.numer() != &1 || !u.denom().is_power_of_two() {
            return None;
        }
        Self::new(x[2][0].clone() * 16, u.denom().significant_bits() - 1).ok()
    }
    fn encode(&self) -> Value {
        json!({"threshold":self.threshold.to_string(),"exponent":self.exponent})
    }
}

/// The same four generators including their limit at rate zero.
/// The limit is used only for evaluation, never as an invariant certificate.
pub(super) fn probe_table(exponent: Option<u32>) -> Result<[Matrix; 4], String> {
    let t = Q::from((1, 4));
    let p = match exponent {
        Some(n) => Rule::new(t, n)?,
        None => Rule::at_rate(t, 0, Q::new()),
    };
    Ok(words::generators(&p))
}

fn prior(p: &Projection) -> Mass {
    std::array::from_fn(|i| p.prior[i].clone())
}

fn labels(v: &Value, n: usize) -> Result<Vec<usize>, String> {
    tuple(v, n)?.iter().map(|j| index(j, 4)).collect()
}

fn candidates(system: &System) -> Vec<Vec<usize>> {
    let n = system.prior.len();
    let Some((mut labels, mut k)) = system.partition(4) else { return vec![] };
    if k < 4 && n == 4 && system.marked.iter().filter(|&&b| b).count() == 1 {
        labels = (0..4).collect();
        k = 4;
    }
    if k != 4 {
        return vec![];
    }
    let Some(i) = system.marked.iter().position(|&a| a) else { return vec![] };
    let mark = labels[i];
    let mut groups = Vec::new();
    for a in 1..4 {
        for b in 1..4 {
            if a == b {
                continue;
            }
            let mut other = [a, b, 6 - a - b].into_iter();
            let order: [usize; 4] = std::array::from_fn(|j| if j == mark { 0 } else { other.next().unwrap() });
            groups.push(labels.iter().map(|&j| order[j]).collect());
        }
    }
    groups
}

fn presence(p: &Projection, m: &[Matrix; 4]) -> [bool; 4] {
    std::array::from_fn(|i| p.letters.contains(&m[i]))
}

fn propose(rule: &Rule, labels: &[usize], p: &Projection, learn: bool) -> Option<Value> {
    let base = words::generators(rule);
    if learn && !presence(p, &base).iter().all(|&b| b) {
        return None;
    }
    let x = prior(p);
    let indices = ticket::find(rule, &x);
    if !ticket::check(rule, &x, indices).ok()? {
        return None;
    }
    let words = words::Words::new(&base);
    let actions = p.letters.iter().map(|m| words.explain(m).map(|r| r.encode())).collect::<Option<Vec<_>>>()?;
    Some(json!({"lemma":rule.encode(),"labels":labels,"ticket":indices,"actions":actions}))
}

fn discover(system: &System, library: Option<&Rule>) -> Option<Value> {
    for labels in candidates(system) {
        let Ok(p) = system.project(&labels, 4) else { continue };
        if let Some(rule) = library {
            if let Some(c) = propose(rule, &labels, &p, false) {
                return Some(c);
            }
        } else {
            for x in &p.letters {
                if let Some(rule) = Rule::infer(x) {
                    if let Some(c) = propose(&rule, &labels, &p, true) {
                        return Some(c);
                    }
                }
            }
        }
    }
    None
}

fn verify(system: &System, c: &Value, export: bool) -> Result<Value, String> {
    fields(c, &["lemma", "labels", "ticket", "actions"])?;
    let rule = Rule::parse(&c["lemma"])?;
    let classes = labels(&c["labels"], system.prior.len())?;
    let projection = system.project(&classes, 4)?;
    let x = prior(&projection);
    let ticket = ticket::parse(&c["ticket"])?;
    if !ticket::check(&rule, &x, ticket)? {
        return Err("the projected prior is outside this invariant".into());
    }
    let base = words::generators(&rule);
    let actions =
        tuple(&c["actions"], system.letters.len())?.iter().map(Recipe::parse).collect::<Result<Vec<_>, _>>()?;
    for (r, observed) in actions.iter().zip(&projection.letters) {
        r.verify(&base, observed)?;
    }
    let [a, b, x_mode, y] = presence(&projection, &base);
    let exact = x[3] == 1 && a && b && y;
    let mut result = json!({
        "verdict":if exact {"exact"}else{"bounded"},
        "upper":rule.threshold.to_string(),
        "forces_integers_at_3_4":exact && x_mode,
        "projected_prior": x.iter().map(ToString::to_string).collect::<Vec<_>>(),
        "certificate":c
    });
    if export {
        let indices = std::array::from_fn(|i| projection.letters.iter().position(|m| m == &base[i]));
        result["lean"] = json!(lean::transfer(system, &rule, &classes, ticket, &actions, exact, indices));
    }
    Ok(result)
}

fn member(v: &Value, export: bool) -> Result<Value, String> {
    fields(v, &["task", "lemma", "point", "ticket", "lean"])?;
    let rule = Rule::parse(&v["lemma"])?;
    let x = ticket::point(&v["point"], POINT_BYTES)?;
    let t: Ticket = if let Some(c) = v.get("ticket") { ticket::parse(c)? } else { ticket::find(&rule, &x) };
    let inside = ticket::check(&rule, &x, t)?;
    let mut result = json!({"verdict":if inside {"inside"}else{"outside"},"ticket":t});
    if export {
        result["lean"] = json!(lean::member(&rule, &x, t, inside));
    }
    Ok(result)
}

/// Membership is a decision about a specific inductive set. A failed
/// reduction is inconclusive, and never a counterexample to safety.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let task = d["task"].as_str().ok_or("expected task")?;
    let export = match d.get("lean") {
        None => false,
        Some(v) => v.as_bool().ok_or("expected a Boolean export flag")?,
    };
    let common = &["task", "letters", "prior", "accepting", "lean"];
    match task {
        "member" => return member(d, export),
        "discover" => fields(d, common)?,
        "reuse" => fields(d, &["task", "letters", "prior", "accepting", "lemma", "lean"])?,
        "check" => fields(d, &["task", "letters", "prior", "accepting", "certificate", "lean"])?,
        _ => return Err("unknown power invariant task".into()),
    }
    let system = System::parse(d, &LIMITS)?;
    if task == "check" {
        return verify(&system, &d["certificate"], export);
    }
    let library = d.get("lemma").map(Rule::parse).transpose()?;
    match discover(&system, library.as_ref()) {
        Some(c) => verify(&system, &c, export),
        None => Ok(json!({"verdict":"unknown"})),
    }
}
