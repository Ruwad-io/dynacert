//! Backward reachability on one observed stack. An unobserved move
//! changes control without testing or changing the observed word. This
//! overapproximates every run, even on an empty observed stack.
use super::{index, list, object, Move, Rules};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

type Triple = [usize; 3];
type States = BTreeSet<usize>;

// (p, a, r) means that the abstract machine, augmented with drains in
// the bad state, can erase a from state p to r without using its suffix.
#[derive(Default)]
struct Table(BTreeMap<(usize, usize), States>);

impl Table {
    fn base(model: &Rules) -> Self {
        let mut table = Self::default();
        for a in 0..=model.alphabet {
            table.insert([model.bad, a, model.bad]);
        }
        table
    }

    fn insert(&mut self, [p, a, r]: Triple) -> bool {
        self.0.entry((p, a)).or_default().insert(r)
    }

    fn targets(&self, p: usize, a: usize) -> impl Iterator<Item = usize> + '_ {
        self.0.get(&(p, a)).into_iter().flatten().copied()
    }

    fn read(&self, p: usize, word: &[usize]) -> States {
        let mut now = States::from([p]);
        for &a in word {
            now = now.into_iter().flat_map(|q| self.targets(q, a)).collect();
            if now.is_empty() {
                break;
            }
        }
        now
    }

    fn accepts(&self, model: &Rules, watch: usize) -> bool {
        // A fresh bottom symbol is consumed only by the drain. In
        // particular a hidden move may fire when the real stack is empty.
        self.read(model.initial, &model.stacks[watch])
            .into_iter()
            .any(|p| self.targets(p, model.alphabet).any(|q| q == model.bad))
    }

    fn consequences(&self, model: &Rules, watch: usize, m: &Move) -> Vec<Triple> {
        if m.stack == watch {
            self.read(m.to, &m.push).into_iter().map(|r| [m.from, m.pop, r]).collect()
        } else {
            (0..=model.alphabet).flat_map(|a| self.targets(m.to, a).map(move |r| [m.from, a, r])).collect()
        }
    }
}

fn search(model: &Rules, watch: usize) -> Value {
    let mut table = Table::base(model);
    let mut history: Vec<[usize; 4]> = Vec::new();
    loop {
        if table.accepts(model, watch) {
            return json!({"derived":history});
        }
        let before = history.len();
        for (i, m) in model.moves.iter().enumerate() {
            for edge @ [p, a, r] in table.consequences(model, watch, m) {
                if table.insert(edge) {
                    history.push([p, a, r, i]);
                }
            }
        }
        if before == history.len() {
            let closed: Vec<_> = history.into_iter().map(|[p, a, r, _]| [p, a, r]).collect();
            return json!({"closed":closed});
        }
    }
}

fn replay(model: &Rules, watch: usize, cert: &Value) -> Result<bool, String> {
    object(cert, &["closed", "derived"])?;
    let mut table = Table::base(model);
    let (alarm, rows) = match (cert.get("closed"), cert.get("derived")) {
        (Some(rows), None) => (false, list(rows)?),
        (None, Some(rows)) => (true, list(rows)?),
        _ => return Err("supply exactly one of closed or derived".into()),
    };
    for row in rows {
        let values = list(row)?;
        if values.len() != 3 + usize::from(alarm) {
            return Err("invalid length for a stack summary".into());
        }
        let p = index(&values[0], model.states)?;
        let a = index(&values[1], model.alphabet + 1)?;
        let r = index(&values[2], model.states)?;
        if alarm {
            let m = &model.moves[index(&values[3], model.moves.len())?];
            let matches = if m.stack == watch {
                m.pop == a && table.read(m.to, &m.push).contains(&r)
            } else {
                table.targets(m.to, a).any(|q| q == r)
            };
            if p != m.from || !matches {
                return Err("stack summary has no derivation from earlier rows".into());
            }
        }
        if !table.insert([p, a, r]) {
            return Err("duplicate stack summary or implicit drain".into());
        }
    }
    if !alarm {
        for m in &model.moves {
            for [p, a, r] in table.consequences(model, watch, m) {
                if !table.targets(p, a).any(|q| q == r) {
                    return Err("stack summary table is not closed".into());
                }
            }
        }
    }
    if table.accepts(model, watch) != alarm {
        return Err("stack summary table does not certify the requested outcome".into());
    }
    Ok(alarm)
}

/// Search for a certificate, or check a supplied one. The bottom letter
/// has index alphabet.len(). All drains [bad, a, bad] are implicit.
/// A projected alarm can be spurious if some move uses a hidden stack.
pub fn call_json(d: &Value) -> Result<Value, String> {
    object(d, &["states", "alphabet", "initial", "bad", "stacks", "moves", "watch", "certificate"])?;
    let model = Rules::standard(d)?;
    let watch = d.get("watch").map_or(Ok(0), |i| index(i, model.stacks.len()))?;
    let exact = model.moves.iter().all(|m| m.stack == watch);
    let found;
    let cert = if let Some(cert) = d.get("certificate") {
        cert
    } else {
        found = search(&model, watch);
        &found
    };
    let alarm = replay(&model, watch, cert)?;
    let verdict = if !alarm {
        "proved"
    } else if exact || model.initial == model.bad {
        "false"
    } else {
        "not concluded"
    };
    Ok(json!({"verdict":verdict,"watch":watch,"exact_projection":exact,"projected_alarm":alarm,"certificate":cert}))
}
