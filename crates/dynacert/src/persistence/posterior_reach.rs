//! Exact binary posterior reachability under ordered conditional likelihood bounds.
//! See POSTERIOR_REACH.md for the decision model and quantitative obstruction.
use super::binary::{fields, index, label, tuple};
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};

// Keep rational products and the serialized witness bounded.
const MAX_DATES: usize = 256;
const MAX_INPUT_DIGITS: usize = 4096;

fn prob(x: &Q) -> Q {
    x.clone() / (x.clone() + 1u32)
}

struct Model {
    start: Q,
    lo: Q,
    hi: Q,
    caps: Vec<Q>,
}

impl Model {
    fn read(d: &Value) -> Result<Self, String> {
        let row = d["caps"].as_array().ok_or("expected caps array")?;
        if row.len() > MAX_DATES {
            return Err("too many dates".into());
        }
        let target = tuple(&d["target"], 2)?;
        let mut budget = MAX_INPUT_DIGITS;
        let mut number = |v: &Value| -> Result<Q, String> {
            budget = budget
                .checked_sub(v.as_str().map_or_else(|| v.as_i64().map_or(0, |x| x.to_string().len()), str::len))
                .ok_or("input size limit")?;
            q(v)
        };
        let start = number(&d["start"])?;
        let lo = number(&target[0])?;
        let hi = number(&target[1])?;
        let caps = row.iter().map(number).collect::<Result<Vec<_>, _>>()?;
        if lo <= 0 || lo >= hi || start < lo || start > hi || caps.iter().any(|k| k < &1) {
            return Err("require 0 < A < B, A <= start <= B and caps >= 1".into());
        }
        Ok(Self { start, lo, hi, caps })
    }

    fn search(&self) -> Value {
        let mut nodes = Vec::new();
        let mut trace = String::new();
        let (mut a, mut b) = (self.lo.clone(), self.hi.clone());
        let (mut left, mut right) = (0, 1);
        if self.start == a || self.start == b {
            return json!({"nodes":nodes,"root":usize::from(self.start==b)});
        }
        for (i, k) in self.caps.iter().enumerate().rev() {
            let (c, d) = (b.clone() / k, a.clone() * k);
            if c > d {
                trace.push('N');
                continue;
            }
            let edge = if self.start < c {
                'L'
            } else if self.start > d {
                'R'
            } else {
                'S'
            };
            let x = match edge {
                'L' => &c,
                'R' => &d,
                _ => &self.start,
            };
            let id = nodes.len() + 2;
            nodes.push(json!([i + 1, x.to_string(), left, right]));
            trace.push(edge);
            match edge {
                'L' => {
                    b = c;
                    right = id;
                }
                'R' => {
                    a = d;
                    left = id;
                }
                _ => return json!({"nodes":nodes,"root":id}),
            }
        }
        json!({"gap":trace})
    }

    // Check an arbitrary binary policy, independently of the search strategy.
    fn policy(&self, cert: &Value) -> Result<Value, String> {
        fields(cert, &["nodes", "root"])?;
        let rows = cert["nodes"].as_array().ok_or("missing policy nodes")?;
        let n = self.caps.len();
        if rows.len() > n {
            return Err("too many split nodes".into());
        }
        let mut graph = vec![(n + 1, self.lo.clone()), (n + 1, self.hi.clone())];
        let mut weights = Vec::new();
        for row in rows {
            let t = tuple(row, 4)?;
            let date = usize::try_from(label(&t[0])?).map_err(|_| "invalid date")?;
            if date == 0 || date > n || t[1].as_str().is_some_and(|s| s.len() > MAX_INPUT_DIGITS * 3) {
                return Err("invalid date or node size".into());
            }
            let x = q(&t[1])?;
            let (i, a) = &graph[index(&t[2], graph.len())?];
            let (j, b) = &graph[index(&t[3], graph.len())?];
            let k = &self.caps[date - 1];
            if date >= *i || date >= *j || &x <= a || &x >= b || a.clone() * k < x || x.clone() * k < *b {
                return Err("split violates time, ordering or likelihood bound".into());
            }
            // Store the probability of the left branch under the current mixture.
            let (pa, pb) = (prob(a), prob(b));
            let w = (pb.clone() - prob(&x)) / (pb - pa);
            weights.push(w.to_string());
            graph.push((date, x));
        }
        if graph[index(&cert["root"], graph.len())?].1 != self.start {
            return Err("wrong initial odds".into());
        }
        Ok(json!({"reachable":true,"left_weights":weights,"distance_lower":"0","certificate":cert}))
    }

    fn obstruction(&self, cert: &Value) -> Result<Value, String> {
        fields(cert, &["gap"])?;
        let path = cert["gap"].as_str().ok_or("expected gap trace")?.as_bytes();
        if path.len() != self.caps.len() {
            return Err("wrong trace length".into());
        }
        let (mut a, mut b) = (self.lo.clone(), self.hi.clone());
        let mut product = Q::from(1);
        for (&edge, k) in path.iter().zip(self.caps.iter().rev()) {
            let (c, d) = (b.clone() / k, a.clone() * k);
            let width = match edge {
                b'N' if c > d => {
                    if k == &1 {
                        continue;
                    }
                    prob(&c) - prob(&d)
                }
                b'L' if c <= d && self.start < c => {
                    b = c;
                    prob(&b) - prob(&a)
                }
                b'R' if c <= d && self.start > d => {
                    a = d;
                    prob(&b) - prob(&a)
                }
                _ => return Err("gap not certified".into()),
            };
            product *= width / (k.clone() * 2u32);
        }
        let p = prob(&self.start);
        let distance = (p.clone() - prob(&a)).min(prob(&b) - p) * product;
        if distance <= 0 {
            return Err("query outside strict gap".into());
        }
        Ok(json!({"reachable":false,"distance_lower":distance.to_string(),"certificate":cert}))
    }

    fn check(&self, cert: &Value) -> Result<Value, String> {
        if cert.get("gap").is_some() {
            self.obstruction(cert)
        } else {
            self.policy(cert)
        }
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    match d["task"].as_str() {
        Some("search") => {
            fields(d, &["task", "target", "start", "caps"])?;
            let model = Model::read(d)?;
            model.check(&model.search())
        }
        Some("verify") => {
            fields(d, &["task", "target", "start", "caps", "certificate"])?;
            Model::read(d)?.check(&d["certificate"])
        }
        _ => Err("expected search or verify".into()),
    }
}
