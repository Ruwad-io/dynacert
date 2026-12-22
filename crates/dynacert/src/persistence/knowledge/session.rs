//! Sequential library policies. Immutable observations cross a request boundary
//! only as explicit certificates. All candidates use the same local checker.
use super::{chart::dot, fields, row, solve, verify, Row, Rules, System, Trace, Q};
use serde_json::{json, Value};
use std::collections::BTreeMap;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Policy {
    Fresh,
    Exact,
    Equations,
    First,
    Ablated,
    Rolling,
}

/// Stateful counterpart of one JSON stream. No search runs in the constructor.
pub struct Session {
    policy: Policy,
    count: usize,
    cache: BTreeMap<String, (usize, Value)>,
    learned: Vec<(usize, Value)>,
}

fn read(d: &Value) -> Result<(System, Row), String> {
    fields(d, &["goal", "initial", "modes"])?;
    let system = System::read(d)?;
    let x = row(&d["initial"], system.goal.len() - 1, Rules::INPUT_BYTES)?;
    system.check_scale(&x)?;
    Ok((system, x))
}

impl Session {
    pub fn new(policy: &str) -> Result<Self, String> {
        let policy = match policy {
            "fresh" => Policy::Fresh,
            "exact" => Policy::Exact,
            "equations" => Policy::Equations,
            "first" => Policy::First,
            "ablated" => Policy::Ablated,
            "rolling" => Policy::Rolling,
            _ => return Err("unknown policy".into()),
        };
        Ok(Self { policy, count: 0, cache: BTreeMap::new(), learned: Vec::new() })
    }

    /// The caller supplies only the next raw problem, never a proof or a label.
    pub fn step(&mut self, case: &Value) -> Result<Value, String> {
        if self.count >= Rules::STREAM {
            return Err("stream limit".into());
        }
        let (system, start) = read(case)?;
        let key = match self.policy {
            Policy::Exact => case.to_string(),
            Policy::Equations => json!([case["goal"], case["modes"]]).to_string(),
            _ => String::new(),
        };
        let idx = self.count;
        let mut library = vec![];
        match self.policy {
            Policy::Exact => {
                if let Some((origin, cert)) = self.cache.get(&key) {
                    let mut replay = Trace::default();
                    let verdict = verify(&system, &start, cert, &mut replay)?;
                    self.count += 1;
                    return Ok(json!({"verdict":verdict,"certificate":cert,"source":"cache","origin":origin,
                        "search":Trace::default().data(),"replay":replay.data()}));
                }
            }
            Policy::Equations => {
                if let Some((_, lem)) = self.cache.get(&key) {
                    library.push(lem.clone())
                }
            }
            Policy::First | Policy::Rolling => library.extend(self.learned.iter().map(|(_, v)| v.clone())),
            Policy::Ablated | Policy::Fresh => {}
        }
        let mut r = solve(&system, &start, &library)?;
        if let Some(j) = r["source"]["library"].as_u64() {
            let origin = if self.policy == Policy::Equations { self.cache[&key].0 } else { self.learned[j as usize].0 };
            r["origin"] = json!(origin);
        }
        if let Some(cert) = r.get("certificate") {
            if self.policy == Policy::Exact {
                self.cache.entry(key).or_insert_with(|| (idx, cert.clone()));
            } else if let Some(l) = cert.get("lemma") {
                match self.policy {
                    Policy::Equations if r.get("origin").is_none() => {
                        self.cache.insert(key, (idx, l.clone()));
                    }
                    Policy::First | Policy::Ablated if idx == 0 => self.learned.push((idx, l.clone())),
                    Policy::Rolling if !self.learned.iter().any(|(_, v)| v == l) => {
                        self.learned.insert(0, (idx, l.clone()));
                        self.learned.truncate(Rules::ROLLING);
                    }
                    _ => {}
                }
            }
        }
        self.count += 1;
        Ok(r)
    }
}

pub(super) fn stream(d: &Value) -> Result<Value, String> {
    fields(d, &["task", "cases", "policy"])?;
    let mut session = Session::new(d["policy"].as_str().ok_or("missing policy")?)?;
    let cases =
        d["cases"].as_array().filter(|v| (1..=Rules::STREAM).contains(&v.len())).ok_or("invalid stream length")?;
    let replies = cases.iter().map(|v| session.step(v)).collect::<Result<Vec<_>, String>>()?;
    Ok(json!({"policy":d["policy"],"answers":replies}))
}

/// Sufficient separation test only. Equality does not imply equivalence.
/// The ordered word extrema are unchanged by renaming and duplicating letters.
pub(super) fn signature(d: &Value) -> Result<Value, String> {
    fields(d, &["task", "case"])?;
    let (system, start) = read(&d["case"])?;
    if system.modes.len() > Rules::SIGNATURE_MODES || start.len() > Rules::SIGNATURE_DIM {
        return Err("signature input too large".into());
    }
    let mut front = vec![start];
    let mut extrema = vec![];
    for level in 0..=Rules::SIGNATURE_DEPTH {
        let values: Vec<_> = front.iter().map(|x| dot(&system.goal, x)).collect();
        extrema.push(values.iter().min().unwrap().clone());
        extrema.push(values.iter().max().unwrap().clone());
        if level < Rules::SIGNATURE_DEPTH {
            let mut next = Vec::new();
            for x in front {
                for m in &system.modes {
                    next.push(m.iter().map(|r| dot(r, &x)).collect());
                }
            }
            front = next;
        }
    }
    let scale = extrema.iter().find(|q| *q != &0).cloned().map(Q::abs).unwrap_or_else(|| Q::from(1));
    let out: Vec<_> = extrema.into_iter().map(|q| (q / &scale).to_string()).collect();
    Ok(json!({"depth":Rules::SIGNATURE_DEPTH,"extrema":out}))
}
