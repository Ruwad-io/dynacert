//! Certificates for finite control with a list of stacks, top first.
//! Each move replaces the top of one nonempty stack by a finite word.
//! A trace is a straight-line grammar of move indices. Invalid certificates
//! are refused. A trace certifies a finite horizon. A saturated one-stack
//! projection can prove safety at every horizon.
pub mod safety;
mod search;
mod words;
use rug::Integer;
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use words::{Word, Words};

struct Move {
    from: usize,
    to: usize,
    stack: usize,
    pop: usize,
    push: Vec<usize>,
}

struct Rules {
    states: usize,
    alphabet: usize,
    initial: usize,
    bad: usize,
    stacks: Vec<Vec<usize>>,
    moves: Vec<Move>,
}

fn object(v: &Value, only: &[&str]) -> Result<(), String> {
    let m = v.as_object().ok_or("expected an object for the stack machine")?;
    if m.keys().any(|k| !only.contains(&k.as_str())) {
        return Err("unexpected field for the stack machine".into());
    }
    Ok(())
}

fn index(v: &Value, n: usize) -> Result<usize, String> {
    v.as_u64()
        .and_then(|v| usize::try_from(v).ok())
        .filter(|&v| v < n)
        .ok_or_else(|| "invalid stack machine index".into())
}

fn list(v: &Value) -> Result<&[Value], String> {
    v.as_array().map(Vec::as_slice).ok_or_else(|| "array required for the stack machine".into())
}

fn names(v: &Value) -> Result<usize, String> {
    let mut set = BTreeSet::new();
    for label in list(v)? {
        let name = label.as_str().filter(|s| !s.is_empty()).ok_or("expected a nonempty name")?;
        if !set.insert(name) {
            return Err("duplicate name in the stack machine".into());
        }
    }
    if set.is_empty() {
        return Err("empty set of names".into());
    }
    Ok(set.len())
}

fn horizon(v: &Value) -> Result<Integer, String> {
    if let Some(t) = v.as_u64() {
        return Ok(Integer::from(t));
    }
    if let Some(s) = v.as_str() {
        if !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit()) {
            return s.parse().map_err(|_| "invalid stack horizon".into());
        }
    }
    Err("expected a nonnegative integer horizon or a decimal string".into())
}

impl Rules {
    fn standard(d: &Value) -> Result<Self, String> {
        let states = names(&d["states"])?;
        let alphabet = names(&d["alphabet"])?;
        let initial = index(&d["initial"], states)?;
        let bad = index(&d["bad"], states)?;
        let symbols = |v: &Value| list(v)?.iter().map(|s| index(s, alphabet)).collect::<Result<Vec<_>, String>>();
        let stacks = list(&d["stacks"])?.iter().map(symbols).collect::<Result<Vec<_>, _>>()?;
        if stacks.is_empty() {
            return Err("at least one stack is required".into());
        }
        let mut moves = Vec::new();
        for r in list(&d["moves"])? {
            object(r, &["from", "to", "stack", "pop", "push"])?;
            let from = index(&r["from"], states)?;
            if from == bad {
                return Err("bad state must be terminal".into());
            }
            moves.push(Move {
                from,
                to: index(&r["to"], states)?,
                stack: index(&r["stack"], stacks.len())?,
                pop: index(&r["pop"], alphabet)?,
                push: symbols(&r["push"])?,
            });
        }
        Ok(Self { states, alphabet, initial, bad, stacks, moves })
    }

    fn deterministic(&self) -> Result<(), String> {
        let mut observed = BTreeMap::new();
        let mut choices = BTreeSet::new();
        for m in &self.moves {
            if observed.insert(m.from, m.stack).is_some_and(|s| s != m.stack) || !choices.insert((m.from, m.pop)) {
                return Err("the trace requires a deterministic machine".into());
            }
        }
        Ok(())
    }
}

struct Action {
    from: usize,
    to: usize,
    steps: Integer,
    stacks: BTreeMap<usize, (Word, Word)>,
}

impl Action {
    fn one(w: &mut Words, m: &Move) -> Self {
        let replacement = (w.literal(&[m.pop]), w.literal(&m.push));
        Self { from: m.from, to: m.to, steps: Integer::from(1), stacks: BTreeMap::from([(m.stack, replacement)]) }
    }

    fn then(&self, w: &mut Words, next: &Self) -> Result<Self, String> {
        if self.to != next.from {
            return Err("incompatible control states at a trace join".into());
        }
        let mut stacks = self.stacks.clone();
        for (&s, &after) in &next.stacks {
            stacks.entry(s).and_modify(|before| *before = w.compose(*before, after)).or_insert(after);
        }
        Ok(Self { from: self.from, to: next.to, steps: Integer::from(&self.steps + &next.steps), stacks })
    }
}

/// Check a trace or look for one using prefix tests. Without a supplied
/// certificate, the default search allows one phrase per horizon bit
/// plus the initial phrase. In both cases the verdict is from replay.
pub fn trace(d: &Value) -> Result<Value, String> {
    object(d, &["states", "alphabet", "initial", "bad", "stacks", "moves", "horizon", "certificate", "max_phrases"])?;
    let model = Rules::standard(d)?;
    model.deterministic()?;
    let t = horizon(&d["horizon"])?;
    if let Some(cert) = d.get("certificate") {
        if d.get("max_phrases").is_some() {
            return Err("select either search or trace replay".into());
        }
        return replay(&model, &t, list(cert)?);
    }
    let limit = match d.get("max_phrases") {
        Some(v) => v.as_u64().and_then(|i| usize::try_from(i).ok()).ok_or("invalid phrase budget")?,
        None => (t.significant_bits() as usize).saturating_add(1),
    };
    let (rows, used) = search::find(model.moves.len(), &t, limit, |trial| replay(&model, &t, trial).is_ok())?;
    let mut result = replay(&model, &t, &rows)?;
    result["search"] = json!({"phrases":used,"max_phrases":limit});
    Ok(result)
}

/// The last row is the start rule. A leaf is a move index, a join is a
/// pair of earlier row indices. A short safe prefix certifies only itself.
fn replay(model: &Rules, t: &Integer, rows: &[Value]) -> Result<Value, String> {
    let mut needed = vec![false; rows.len()];
    if let Some(last) = needed.last_mut() {
        *last = true;
    }
    for (i, row) in rows.iter().enumerate().rev() {
        if !needed[i] {
            return Err("trace contains an unused definition".into());
        }
        if let Some(join) = row.as_array() {
            let [a, b] = join.as_slice() else { return Err("trace join requires exactly two earlier rows".into()) };
            needed[index(a, i)?] = true;
            needed[index(b, i)?] = true;
        }
    }
    let mut words = Words::new(model.alphabet);
    let mut actions: Vec<Action> = Vec::with_capacity(rows.len());
    for (i, row) in rows.iter().enumerate() {
        let action = if let Some(join) = row.as_array() {
            let a = index(&join[0], i)?;
            let b = index(&join[1], i)?;
            actions[a].then(&mut words, &actions[b])?
        } else {
            Action::one(&mut words, &model.moves[index(row, model.moves.len())?])
        };
        if action.steps > *t {
            return Err("trace exceeds the horizon".into());
        }
        actions.push(action);
    }
    let run = actions.pop().unwrap_or_else(|| Action {
        from: model.initial,
        to: model.initial,
        steps: Integer::new(),
        stacks: BTreeMap::new(),
    });
    if run.from != model.initial {
        return Err("trace does not start in the initial state".into());
    }
    let mut heights = Vec::new();
    for (i, s) in model.stacks.iter().enumerate() {
        let init = words.literal(s);
        let (extra, ending) = match run.stacks.get(&i) {
            Some(action) => words.compose((0, init), *action),
            None => (0, init),
        };
        if words.size(extra) != &0 {
            return Err("trace underflows a stack".into());
        }
        heights.push(words.size(ending).to_string());
    }
    words.check()?;
    let verdict = if run.to == model.bad {
        "false"
    } else if run.steps == *t {
        "proved"
    } else {
        "not concluded"
    };
    Ok(json!({"verdict":verdict,"steps":run.steps.to_string(),"state":run.to,
        "heights":heights,"certificate":rows}))
}
