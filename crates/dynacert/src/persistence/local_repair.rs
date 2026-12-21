//! Exact inequalities for compatible local laws on binary variables.
//!
//! The question is whether total expected loss is at most factor times
//! total expected defect, for all laws on the listed bags with equal
//! marginals on every intersection. No joint law of all bits is assumed.
//!
//! A mask denotes the event that the selected bits are all 1. Its
//! expectations determine all marginals by inclusion-exclusion. Each
//! repeated mask links to its previous occurrence, including mask zero
//! for equal total mass. A transfer changes the two local costs by
//! opposite multiples of that event. A proof consists of transfers with
//! a nonnegative sum of local minima. A refutation gives the local laws.
//! Neither judge invokes an LP or accepts any floating point tolerance.
use super::binary::{fields, label, tuple};
use crate::api::q;
use crate::lp::{self, Engine, Form, LpProblem, Status};
use rug::{Integer, Rational as Q};
use serde_json::{json, Value};
use std::collections::BTreeMap;

struct Bag {
    start: usize,
    slack: Vec<Q>,
}

#[derive(Clone, Copy)]
struct Cell {
    bag: usize,
    mask: usize,
}

struct Program {
    bags: Vec<Bag>,
    links: Vec<(Cell, Cell)>,
    rows: usize,
}

enum Certificate {
    Transfers(Vec<Q>),
    Laws(Vec<Vec<Q>>),
}

fn vector(v: &Value, size: usize) -> Result<Vec<Q>, String> {
    tuple(v, size)?.iter().map(q).collect()
}

fn nonnegative(v: &Value) -> Result<Q, String> {
    let a = q(v)?;
    if a < 0 {
        return Err("nonnegative costs and factor required".into());
    }
    Ok(a)
}

fn strings(values: &[Q]) -> Vec<String> {
    values.iter().map(ToString::to_string).collect()
}

impl Certificate {
    fn json(&self) -> Value {
        match self {
            Self::Transfers(v) => json!({"transfers":strings(v)}),
            Self::Laws(p) => json!({"laws":p.iter().map(|row|strings(row)).collect::<Vec<_>>()}),
        }
    }
}

// Subset zeta transform (values of a polynomial in the selected bits)
// or its transpose (all-one moments of a local probability table).
fn zeta(a: &mut [Q], transpose: bool) {
    let mut bit = 1;
    while bit < a.len() {
        for pair in a.chunks_exact_mut(2 * bit) {
            let (low, high) = pair.split_at_mut(bit);
            for (x, y) in low.iter_mut().zip(high) {
                if transpose {
                    *x += &*y;
                } else {
                    *y += &*x;
                }
            }
        }
        bit *= 2;
    }
}

impl Program {
    fn read(d: &Value) -> Result<Self, String> {
        fields(d, &["factor", "bags", "certificate"])?;
        let factor = if d["factor"].is_object() {
            Q::from(super::priority_capacity::capacity(&d["factor"])?)
        } else {
            nonnegative(&d["factor"])?
        };
        let bags = d["bags"].as_array().filter(|v| !v.is_empty()).ok_or("expected nonempty bags array")?;
        let mut last = BTreeMap::new();
        let mut out = Self { bags: vec![], links: vec![], rows: 0 };
        for (bag, v) in bags.iter().enumerate() {
            fields(v, &["variables", "defect", "loss"])?;
            let vars = v["variables"].as_array().ok_or("expected variables")?;
            if vars.len() >= usize::BITS as usize {
                return Err("local table size overflows".into());
            }
            let n = 1usize << vars.len();
            // Require at least one explicit table, even on a bag with no charge.
            let table = |k: &str| v.get(k).map(|a| tuple(a, n)).transpose();
            let (defect, loss) = (table("defect")?, table("loss")?);
            if defect.is_none() && loss.is_none() {
                return Err("expected defect or loss table".into());
            }
            let mut ids =
                vars.iter().enumerate().map(|(i, x)| Ok((label(x)?, i))).collect::<Result<Vec<_>, String>>()?;
            ids.sort_unstable();
            if ids.windows(2).any(|w| w[0].0 == w[1].0) {
                return Err("repeated variable in a bag".into());
            }
            let mut slack = Vec::with_capacity(n);
            for mask in 0..n {
                let key: Vec<_> = ids.iter().filter(|(_, i)| mask & (1 << i) != 0).map(|&(x, _)| x).collect();
                let cell = Cell { bag, mask };
                if let Some(previous) = last.insert(key, cell) {
                    out.links.push((previous, cell));
                }
                let cost = |t: Option<&[Value]>| t.map(|a| nonnegative(&a[mask])).unwrap_or_else(|| Ok(Q::new()));
                slack.push(cost(defect)? * &factor - cost(loss)?);
            }
            out.bags.push(Bag { start: out.rows, slack });
            out.rows = out.rows.checked_add(n).ok_or("too many rows")?;
        }
        Ok(out)
    }

    fn certificate(&self, v: &Value) -> Result<Certificate, String> {
        fields(v, &["transfers", "laws"])?;
        match (v.get("transfers"), v.get("laws")) {
            (Some(a), None) => Ok(Certificate::Transfers(vector(a, self.links.len())?)),
            (None, Some(a)) => {
                let p = tuple(a, self.bags.len())?
                    .iter()
                    .zip(&self.bags)
                    .map(|(row, b)| vector(row, b.slack.len()))
                    .collect::<Result<_, _>>()?;
                Ok(Certificate::Laws(p))
            }
            _ => Err("expected exactly one of transfers and laws".into()),
        }
    }

    fn check(&self, cert: &Certificate) -> Option<Q> {
        match cert {
            Certificate::Transfers(a) => {
                if a.len() != self.links.len() {
                    return None;
                }
                let mut changes: Vec<_> = self.bags.iter().map(|b| vec![Q::new(); b.slack.len()]).collect();
                for (&(s, t), weight) in self.links.iter().zip(a) {
                    changes[s.bag][s.mask] += weight;
                    changes[t.bag][t.mask] -= weight;
                }
                let mut lower = Q::new();
                for (b, mut row) in self.bags.iter().zip(changes) {
                    zeta(&mut row, false);
                    lower += row.into_iter().zip(&b.slack).map(|(v, c)| v + c).min()?;
                }
                (lower >= 0).then_some(lower)
            }
            Certificate::Laws(p) => {
                if p.len() != self.bags.len() {
                    return None;
                }
                let mut value = Q::new();
                let mut moments = p.clone();
                for (bag, row) in self.bags.iter().zip(&mut moments) {
                    if row.len() != bag.slack.len() || row.iter().any(|x| *x < 0) {
                        return None;
                    }
                    for (cost, mass) in bag.slack.iter().zip(row.iter()) {
                        value += Q::from(cost * mass);
                    }
                    zeta(row, true);
                    if row[0] != 1 {
                        return None;
                    }
                }
                if value >= 0 || self.links.iter().any(|&(s, t)| moments[s.bag][s.mask] != moments[t.bag][t.mask]) {
                    return None;
                }
                Some(value)
            }
        }
    }

    fn lp(&self, scale: &Q) -> Option<LpProblem> {
        // Both numerical engines have a 32-bit index mode. Replay never
        // materializes this matrix and is independent of that restriction.
        let mut count = 0usize;
        for &(s, t) in &self.links {
            for c in [s, t] {
                count = count.checked_add(self.bags[c.bag].slack.len() >> c.mask.count_ones())?;
            }
        }
        let max = count.checked_add(self.rows)?.checked_add(self.links.len().checked_mul(2)?)?;
        i32::try_from(max).ok()?;
        let mut l = Vec::new();
        l.try_reserve_exact(count).ok()?;
        for (col, &(s, t)) in self.links.iter().enumerate() {
            for (c, sign) in [(s, 1.), (t, -1.)] {
                let b = &self.bags[c.bag];
                let mut x = c.mask;
                while x < b.slack.len() {
                    l.push((b.start + x, col, sign));
                    x = (x + 1) | c.mask;
                }
            }
        }
        debug_assert_eq!(l.len(), count);
        let psi = self.bags.iter().flat_map(|b| b.slack.iter().map(|x| Q::from(x / scale).to_f64())).collect();
        Some(LpProblem { n_rows: self.rows, n_base: self.links.len(), l, psi, c: 0., form: Form::Margin })
    }

    fn discover(&self) -> Result<(Certificate, Q), String> {
        let zero = Certificate::Transfers(vec![Q::new(); self.links.len()]);
        if let Some(value) = self.check(&zero) {
            return Ok((zero, value));
        }
        if self.bags.len() == 1 {
            let b = &self.bags[0];
            let mut row = vec![Q::new(); self.rows];
            let i = b.slack.iter().position(|x| *x < 0).ok_or("no negative assignment")?;
            row[i] = Q::from(1);
            let atom = Certificate::Laws(vec![row]);
            let value = self.check(&atom).ok_or("invalid negative assignment")?;
            return Ok((atom, value));
        }
        // Positive global scaling keeps very large and very small costs
        // out of the LP. Exact checking always uses the unscaled input.
        let scale = self
            .bags
            .iter()
            .flat_map(|b| b.slack.iter())
            .map(|x| x.clone().abs())
            .max()
            .filter(|s| *s > 0)
            .ok_or("zero costs")?;
        let matrix = self.lp(&scale).ok_or("LP matrix too large")?;
        let sol = lp::solve_lp(&matrix, Engine::Auto);
        if sol.status != Status::Optimal {
            return Err(format!("{}: {:?}", sol.engine, sol.status));
        }
        for eps in [1.0e-8, 1.0e-11, 0.] {
            if let Some(weights) = sol.primal.iter().map(|&x| approx(x, eps).map(|w| w * &scale)).collect::<Option<_>>()
            {
                let proof = Certificate::Transfers(weights);
                if let Some(value) = self.check(&proof) {
                    return Ok((proof, value));
                }
            }
            if sol.dual.len() == self.rows {
                let laws = self
                    .bags
                    .iter()
                    .map(|b| {
                        sol.dual[b.start..b.start + b.slack.len()]
                            .iter()
                            .map(|&x| approx(x * (self.bags.len() as f64), eps))
                            .collect::<Option<Vec<_>>>()
                    })
                    .collect::<Option<_>>();
                if let Some(laws) = laws {
                    let example = Certificate::Laws(laws);
                    if let Some(value) = self.check(&example) {
                        return Ok((example, value));
                    }
                }
            }
        }
        Err(format!("{}: no verified rational reconstruction", sol.engine))
    }
}

// Propose a simple continued-fraction convergent of a finite binary value.
// No decision relies on the choice of approximation or of its tolerance.
pub(super) fn approx(x: f64, eps: f64) -> Option<Q> {
    let binary = Q::from_f64(x)?;
    if eps == 0. {
        return Some(binary);
    }
    let mut a = binary.numer().clone().abs();
    let mut b = binary.denom().clone();
    let (mut h, mut k) = (Integer::from(1), Integer::new());
    let (mut prev_h, mut prev_k) = (Integer::new(), Integer::from(1));
    while b != 0 {
        let (q, r) = a.div_rem(b.clone());
        (a, b) = (b, r);
        prev_h += Integer::from(&q * &h);
        prev_k += Integer::from(&q * &k);
        (prev_h, h) = (h, prev_h);
        (prev_k, k) = (k, prev_k);
        let w = Q::from((h.clone(), k.clone()));
        if (w.to_f64() - x.abs()).abs() <= eps {
            return Some(if x < 0. { -w } else { w });
        }
    }
    Some(binary)
}

/// Input: nonnegative factor (or a priority_capacity instance), nonempty bags with distinct unsigned variable
/// names per bag and explicit nonnegative defect and/or loss tables (omitted
/// means zero). Bit i of a table index corresponds to variables[i]. Costs
/// add over all bags. Optional certificate: transfers in bag order, then
/// increasing mask order, skipping first occurrences, or one probability
/// table per bag. Positive transfer adds at the preceding occurrence.
/// Slack is a proved lower bound or the violating family's actual value.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let p = Program::read(d)?;
    let (cert, slack) = if let Some(v) = d.get("certificate") {
        let c = p.certificate(v)?;
        let value = p.check(&c).ok_or("invalid local repair certificate")?;
        (c, value)
    } else {
        match p.discover() {
            Ok(found) => found,
            Err(reason) => return Ok(json!({"verdict":"not_concluded","reason":reason})),
        }
    };
    let verdict = match &cert {
        Certificate::Transfers(_) => "proved",
        Certificate::Laws(_) => "false",
    };
    Ok(json!({"verdict":verdict,"slack":slack.to_string(),"certificate":cert.json(),
        "assignments":p.rows,"links":p.links.len()}))
}
