//! Dated implications between atoms labelled by binary vectors.
//! An atom is absent when its vector belongs to the current subspace.
//! At each date take the least extension closed under that date's rules.
//! A negative witness needs at most one more rule than the rank limit.

use super::{digits, fields, index, label, mask, Basis, Change, Form};
use serde_json::{json, Value};
use std::collections::{BTreeMap, VecDeque};

struct Rule {
    date: u64,
    head: usize,
    premises: Vec<usize>,
}

struct Task {
    rows: Vec<Form>,
    rules: Vec<Rule>,
    target: usize,
    limit: usize,
}

enum Witness {
    Basis(Vec<(u64, usize)>),
    Fired(Vec<usize>),
}

fn list(v: &Value) -> Result<&[Value], String> {
    v.as_array().map(Vec::as_slice).ok_or("expected an array".into())
}

fn inside(w: &Basis, row: &Form) -> bool {
    w.reduce(row).bits == 0
}

impl Task {
    fn read(data: &Value) -> Result<Self, String> {
        fields(data, &["vectors", "rules", "target", "rank_limit", "certificate"])?;
        let vs = list(&data["vectors"])?;
        let width = digits(vs.first().ok_or("expected a nonempty vector list")?)?.len();
        let limit = match data.get("rank_limit") {
            Some(v) => usize::try_from(label(v)?).ok().filter(|&n| n <= width).ok_or("rank limit exceeds dimension")?,
            None => width,
        };
        let mut rows = Vec::with_capacity(vs.len());
        for v in vs {
            let bits = digits(v)?;
            if bits.len() != width {
                return Err("unequal vector lengths".into());
            }
            rows.push(Form { bits: mask(bits)?, c: false });
        }
        let mut rules = Vec::new();
        for r in list(&data["rules"])? {
            let [date, head, premise @ ..] = list(r)? else {
                return Err("a rule needs a date and a head".into());
            };
            rules.push(Rule {
                date: label(date)?,
                head: index(head, rows.len())?,
                premises: premise.iter().map(|x| index(x, rows.len())).collect::<Result<_, _>>()?,
            });
        }
        let target = index(&data["target"], rows.len())?;
        Ok(Self { rows, rules, target, limit })
    }

    fn witness(&self, v: &Value) -> Result<Witness, String> {
        if let Some(b) = v.get("basis") {
            fields(v, &["basis"])?;
            let pairs = list(b)?;
            if pairs.len() > self.limit {
                return Err("basis exceeds rank limit".into());
            }
            let mut out = Vec::with_capacity(pairs.len());
            for p in pairs {
                let [date, atom] = list(p)? else {
                    return Err("expected a date and an atom".into());
                };
                out.push((label(date)?, index(atom, self.rows.len())?));
            }
            Ok(Witness::Basis(out))
        } else {
            fields(v, &["fired"])?;
            let steps = list(&v["fired"])?;
            if steps.len() > self.limit.saturating_add(1) {
                return Err("proof exceeds rank limit plus one".into());
            }
            Ok(Witness::Fired(steps.iter().map(|v| index(v, self.rules.len())).collect::<Result<_, _>>()?))
        }
    }

    fn order(&self) -> Vec<usize> {
        let mut ids = (0..self.rules.len()).collect::<Vec<_>>();
        ids.sort_unstable_by_key(|&i| (self.rules[i].date, i));
        ids
    }

    // Until its leading bit has a pivot, a nonzero residual cannot vanish.
    // Watching that bit suffices, even if other pivots arrive out of order.
    fn search(&self) -> Result<Witness, String> {
        if self.rows[self.target].bits == 0 {
            return Ok(Witness::Fired(Vec::new()));
        }
        let mut residual = self.rows.clone();
        let mut waiting: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for (i, row) in residual.iter().enumerate() {
            if let Some(p) = row.bits.significant_bits().checked_sub(1) {
                waiting.entry(p).or_default().push(i);
            }
        }
        let mut incoming = vec![Vec::new(); self.rows.len()];
        let mut missing = vec![0usize; self.rules.len()];
        for (i, rule) in self.rules.iter().enumerate() {
            for &x in &rule.premises {
                if residual[x].bits != 0 {
                    incoming[x].push(i);
                    missing[i] += 1;
                }
            }
        }

        let mut w = Basis::default();
        let mut fired = Vec::new();
        let mut queue = VecDeque::new();
        let order = self.order();
        for group in order.chunk_by(|&a, &b| self.rules[a].date == self.rules[b].date) {
            let date = self.rules[group[0]].date;
            queue.extend(group.iter().copied().filter(|&i| missing[i] == 0));
            while let Some(i) = queue.pop_front() {
                let head = self.rules[i].head;
                let Some(p) = residual[head].bits.significant_bits().checked_sub(1) else {
                    continue;
                };
                if !matches!(w.constrain(&residual[head], false), Change::Free) {
                    return Err("unexpected dependent pivot".into());
                }
                fired.push(i);
                if fired.len() > self.limit {
                    return Ok(Witness::Fired(fired));
                }
                for x in waiting.remove(&p).ok_or("missing pivot bucket")? {
                    residual[x] = w.reduce(&residual[x]);
                    if let Some(q) = residual[x].bits.significant_bits().checked_sub(1) {
                        waiting.entry(q).or_default().push(x);
                    } else {
                        if x == self.target {
                            return Ok(Witness::Fired(fired));
                        }
                        for &j in &incoming[x] {
                            missing[j] -= 1;
                            if missing[j] == 0 && self.rules[j].date == date {
                                queue.push_back(j);
                            }
                        }
                    }
                }
            }
        }
        Ok(Witness::Basis(fired.into_iter().map(|i| (self.rules[i].date, self.rules[i].head)).collect()))
    }

    // Independent replay, with no agenda or residual cache. A positive
    // certificate need not list the least possible subspace family.
    fn check(&self, witness: &Witness) -> Result<Value, String> {
        let mut w = Basis::default();
        match witness {
            Witness::Basis(b) => {
                let order = self.order();
                let end = order.last().map(|&i| self.rules[i].date).unwrap_or(0);
                if b.len() > self.limit || b.windows(2).any(|p| p[0].0 > p[1].0) || b.last().is_some_and(|p| p.0 > end)
                {
                    return Err("wrong basis size, order, or last date".into());
                }
                let mut it = b.iter().peekable();
                for i in order.into_iter().map(Some).chain([None]) {
                    let date = i.map(|j| self.rules[j].date).unwrap_or(end);
                    while let Some(&&(time, x)) = it.peek() {
                        if time > date {
                            break;
                        }
                        it.next();
                        if !matches!(w.constrain(self.rows.get(x).ok_or("invalid atom")?, false), Change::Free) {
                            return Err("dependent generator".into());
                        }
                    }
                    if let Some(i) = i {
                        let r = &self.rules[i];
                        if !inside(&w, &self.rows[r.head]) && r.premises.iter().all(|&x| inside(&w, &self.rows[x])) {
                            return Err("unmet implication at its date".into());
                        }
                    }
                }
                if inside(&w, &self.rows[self.target]) {
                    return Err("basis removes the target".into());
                }
                Ok(json!({"verdict":"proved","rank":b.len(),"certificate":{"basis":b}}))
            }
            Witness::Fired(l) => {
                if l.len() > self.limit.saturating_add(1) {
                    return Err("proof too long".into());
                }
                let mut prev = 0;
                for &i in l {
                    let r = self.rules.get(i).ok_or("invalid rule")?;
                    if r.date < prev || r.premises.iter().any(|&x| !inside(&w, &self.rows[x])) {
                        return Err("out of order or missing premise".into());
                    }
                    prev = r.date;
                    if !matches!(w.constrain(&self.rows[r.head], false), Change::Free) {
                        return Err("redundant firing".into());
                    }
                }
                let dead = inside(&w, &self.rows[self.target]);
                let overflow = l.len() > self.limit;
                if !dead && !overflow {
                    return Err("target still present and rank within limit".into());
                }
                Ok(json!({"verdict":"false","rank":l.len(),"target_removed":dead,"overflow":overflow,
                          "certificate":{"fired":l}}))
            }
        }
    }
}

pub fn call_json(data: &Value) -> Result<Value, String> {
    let task = Task::read(data)?;
    let cert = match data.get("certificate") {
        Some(v) => task.witness(v)?,
        None => task.search()?,
    };
    task.check(&cert)
}
