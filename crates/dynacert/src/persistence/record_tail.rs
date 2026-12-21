//! Uniform truncation of controlled two-state or qubit records with exact delay witnesses.
//! See RECORD_TAIL.md. An outcome is a single matrix, never an unobserved Kraus list.
use super::binary::{fields, label, tuple};
use crate::api::q;
use crate::focal::{Field, QI};
use rug::{ops::Pow, Rational as Q};
use serde_json::{json, Value};

// Bound the number of matrices, input growth and the numerator/denominator
// size of exact powers. No rounding is used at the obstruction threshold.
const MAX_BRANCHES: usize = 1024;
const MAX_INPUT: usize = 32768;
const MAX_POWER_BITS: u64 = 65536;

fn scalar(v: &Value, remaining: &mut usize) -> Result<Q, String> {
    *remaining = remaining
        .checked_sub(v.as_str().map_or_else(|| v.as_i64().map_or(0, |x| x.to_string().len()), str::len))
        .ok_or("input size limit")?;
    q(v)
}
fn complex(v: &Value, remaining: &mut usize) -> Result<QI, String> {
    if v.is_array() {
        let t = tuple(v, 2)?;
        Ok(QI { re: scalar(&t[0], remaining)?, im: scalar(&t[1], remaining)? })
    } else {
        Ok(QI { re: scalar(v, remaining)?, im: Q::new() })
    }
}
fn norm(x: &QI) -> Q {
    x.re.clone().square() + x.im.clone().square()
}

#[derive(Default)]
struct Action {
    first: Q,
    second: Q,
    cross_re: Q,
    cross_im: Q,
    rate: Q,
    spread: Q,
    outcome: usize,
}
impl Action {
    fn branch(&mut self, row: &Value, quantum: bool, remaining: &mut usize, i: usize) -> Result<(), String> {
        let rows = tuple(row, 2)?;
        let top = tuple(&rows[0], 2)?;
        let bot = tuple(&rows[1], 2)?;
        let data = [&top[0], &top[1], &bot[0], &bot[1]];
        let (p, r, v, spread) = if quantum {
            let [a, b, c, d] = data.map(|x| complex(x, remaining));
            let (a, b, c, d) = (a?, b?, c?, d?);
            let p = norm(&a) + norm(&c);
            let r = norm(&b) + norm(&d);
            let cross = a.conj() * b.clone() + c.conj() * d.clone();
            let spread = (p.clone() - &r).square() + norm(&cross) * 4u32;
            self.cross_re += cross.re;
            self.cross_im += cross.im;
            (p, r, norm(&(a * d - b * c)), spread)
        } else {
            let [a, b, c, d] = data.map(|x| scalar(x, remaining));
            let (a, b, c, d) = (a?, b?, c?, d?);
            if a < 0 || b < 0 || c < 0 || d < 0 {
                return Err("negative classical entry".into());
            }
            let p = a.clone() + &c;
            let r = b.clone() + &d;
            let spread = (p.clone() - &r).square();
            (p, r, (a * d).max(b * c), spread)
        };
        let u = (p.clone() + &r) / 2u32;
        self.first += p;
        self.second += r;
        if u > 0 {
            self.rate += v / u;
        }
        if spread > self.spread {
            self.spread = spread;
            self.outcome = i;
        }
        Ok(())
    }
    fn check(&self) -> Result<(), String> {
        if self.first != 1 || self.second != 1 || self.cross_re != 0 || self.cross_im != 0 {
            return Err("action does not preserve total mass".into());
        }
        Ok(())
    }
}

fn model(d: &Value) -> Result<Vec<Action>, String> {
    let quantum = match d["model"].as_str() {
        Some("qubit") => true,
        Some("classical") => false,
        _ => return Err("expected classical or qubit".into()),
    };
    let actions = d["actions"].as_array().filter(|a| !a.is_empty()).ok_or("nonempty action list required")?;
    let mut remaining = MAX_INPUT;
    let mut count = MAX_BRANCHES;
    let mut out = Vec::new();
    for a in actions {
        let rows = a.as_array().ok_or("each action must list outcome matrices")?;
        count = count.checked_sub(rows.len()).ok_or("too many matrices")?;
        let mut action = Action::default();
        for (i, row) in rows.iter().enumerate() {
            action.branch(row, quantum, &mut remaining, i)?;
        }
        action.check()?;
        out.push(action);
    }
    Ok(out)
}

fn propose(actions: &[Action]) -> Value {
    let rates: Vec<_> = actions.iter().map(|a| a.rate.to_string()).collect();
    let silent = actions.iter().position(|a| a.rate == 1);
    let probe = actions
        .iter()
        .enumerate()
        .max_by_key(|(_, a)| &a.spread)
        .filter(|(_, a)| a.spread > 0)
        .map(|(i, a)| [i, a.outcome]);
    json!({"rates":rates,"reversible":silent,"probe":probe})
}

fn verify(actions: &[Action], n: u64, c: &Value) -> Result<Value, String> {
    fields(c, &["rates", "reversible", "probe"])?;
    let rates = tuple(&c["rates"], actions.len())?;
    for (a, v) in actions.iter().zip(rates) {
        if v.as_str() != Some(a.rate.to_string().as_str()) {
            return Err("incorrect squared rate".into());
        }
    }
    let r = actions.iter().map(|a| &a.rate).max().ok_or("missing action")?;
    let reversible = actions.iter().position(|a| a.rate == 1);
    if c.get("reversible") != Some(&json!(reversible)) {
        return Err("wrong reversible action".into());
    }
    let mut best = Q::new();
    let mut witness = None;
    for (i, a) in actions.iter().enumerate() {
        if a.spread > 0 && a.spread >= best {
            best = a.spread.clone();
            witness = Some([i, a.outcome]);
        }
    }
    if c.get("probe") != Some(&json!(witness)) {
        return Err("incorrect distinguishing outcome".into());
    }
    let (verdict, lo, hi) = if best == 0 {
        ("independent", Q::new(), Q::new())
    } else if reversible.is_some() {
        ("delay", best / 16u32, Q::from(1))
    } else {
        let power = if n == 0 {
            Q::from(1)
        } else if r == &0 {
            Q::new()
        } else {
            if n > MAX_POWER_BITS / u64::from(r.denom().significant_bits()) {
                return Err("exact power size limit".into());
            }
            r.clone().pow(n as u32)
        };
        ("decay", Q::new(), power / 4u32)
    };
    Ok(json!({"verdict":verdict,"rate_squared":r.to_string(),"certificate":c,
        "tv_squared_lower":lo.to_string(),"tv_squared_upper":hi.to_string()}))
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys = ["task", "model", "actions", "steps", "certificate"];
    let search = match d["task"].as_str() {
        Some("search") => true,
        Some("verify") => false,
        _ => return Err("expected search or verify".into()),
    };
    fields(d, if search { &keys[..4] } else { &keys })?;
    let n = label(&d["steps"])?;
    let actions = model(d)?;
    if search {
        verify(&actions, n, &propose(&actions))
    } else {
        verify(&actions, n, &d["certificate"])
    }
}
