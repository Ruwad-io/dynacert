//! Finite rules with a choice of premise. The adversary chooses a rule at
//! the current head. We either pick its best premise or draw one according
//! to the specified distribution. A head with no rules ends the walk.
//!
//! The rank counts worst-case steps with optimal choices. An infinite
//! rank witnesses a nonempty set sustained by the rules. Expected times
//! concern the supplied distributions and may be infinite even for
//! finite ranks if some weights vanish. Replay only checks local equations
//! and, for an infinite global mean, a closed set of positive transitions.
use crate::api::q;
use crate::graph::{scc, solves};
use rug::Rational as Q;
use serde_json::{json, Value};
use std::collections::VecDeque;

struct Rule(Vec<(usize, Q)>);

struct Rules {
    rows: Vec<Vec<Rule>>,
}

enum Cost {
    Mean(Vec<Q>),
    Trap(Vec<usize>),
}

struct Certificate {
    ranks: Vec<Option<usize>>,
    cost: Cost,
}

fn fields(v: &Value, allowed: &[&str]) -> Result<(), String> {
    if v.as_object().ok_or("expected an object for rule_escape")?.keys().any(|k| !allowed.contains(&k.as_str())) {
        return Err("unexpected field for rule_escape".into());
    }
    Ok(())
}

fn array(v: &Value) -> Result<&[Value], String> {
    v.as_array().map(Vec::as_slice).ok_or_else(|| "expected an array".into())
}

fn sized(v: &Value, n: usize) -> Result<&[Value], String> {
    let a = array(v)?;
    if a.len() != n {
        return Err("wrong number of entries".into());
    }
    Ok(a)
}

fn index(v: &Value, n: usize) -> Result<usize, String> {
    v.as_u64().and_then(|u| usize::try_from(u).ok()).filter(|&i| i < n).ok_or_else(|| "index out of range".into())
}

impl Rule {
    fn read(v: &Value, n: usize) -> Result<Self, String> {
        let premises = if v.is_array() {
            array(v)?
        } else {
            fields(v, &["premises", "weights"])?;
            array(&v["premises"])?
        };
        if premises.is_empty() {
            return Err("a rule must have a premise".into());
        }
        let weights = if let Some(w) = v.get("weights") {
            let p = sized(w, premises.len())?.iter().map(q).collect::<Result<Vec<_>, _>>()?;
            if p.iter().any(|x| x < &0) || p.iter().fold(Q::new(), |sum, x| sum + x) != 1 {
                return Err("weights must be nonnegative and sum to one".into());
            }
            p
        } else {
            vec![Q::from((1, premises.len())); premises.len()]
        };
        let edges = premises.iter().zip(weights).map(|(i, p)| Ok((index(i, n)?, p))).collect::<Result<_, String>>()?;
        Ok(Self(edges))
    }

    fn value(&self, mean: &[Q]) -> Q {
        self.0.iter().fold(Q::from(1), |sum, (v, p)| sum + Q::from(p * &mean[*v]))
    }
}

impl Rules {
    fn standard(d: &Value) -> Result<Self, String> {
        fields(d, &["rules", "certificate"])?;
        let input = array(&d["rules"])?;
        if input.is_empty() {
            return Err("at least one vertex is required".into());
        }
        let mut rows = Vec::with_capacity(input.len());
        for row in input {
            rows.push(array(row)?.iter().map(|r| Rule::read(r, input.len())).collect::<Result<_, _>>()?);
        }
        Ok(Self { rows })
    }

    fn read_certificate(&self, c: &Value) -> Result<Certificate, String> {
        let n = self.rows.len();
        fields(c, &["ranks", "mean", "trap"])?;
        let ranks = sized(&c["ranks"], n)?
            .iter()
            .map(|x| if x.is_null() { Ok(None) } else { index(x, n).map(Some) })
            .collect::<Result<_, String>>()?;
        let cost = match (c.get("mean"), c.get("trap")) {
            (Some(m), None) => Cost::Mean(sized(m, n)?.iter().map(q).collect::<Result<_, _>>()?),
            (None, Some(t)) => Cost::Trap(array(t)?.iter().map(|x| index(x, n)).collect::<Result<_, _>>()?),
            _ => return Err("expected exactly one of mean and trap".into()),
        };
        Ok(Certificate { ranks, cost })
    }

    // Breadth-first elimination. Each rule is discharged by its first
    // ranked premise. Each head needs every one of its rules discharged.
    fn peel(&self, weighted: bool) -> Vec<Option<usize>> {
        let n = self.rows.len();
        let mut incoming = vec![Vec::new(); n];
        let mut remaining = Vec::with_capacity(n);
        let mut used = Vec::new();
        let mut queue = VecDeque::new();
        let mut ranks = vec![None; n];
        for (h, rules) in self.rows.iter().enumerate() {
            remaining.push(rules.len());
            if rules.is_empty() {
                ranks[h] = Some(0);
                queue.push_back((h, 0));
            }
            for r in rules {
                for (u, p) in &r.0 {
                    if !weighted || p > &0 {
                        incoming[*u].push((h, used.len()));
                    }
                }
                used.push(false);
            }
        }
        while let Some((u, k)) = queue.pop_front() {
            for &(h, j) in &incoming[u] {
                if !used[j] {
                    used[j] = true;
                    remaining[h] -= 1;
                    if remaining[h] == 0 {
                        ranks[h] = Some(k + 1);
                        queue.push_back((h, k + 1));
                    }
                }
            }
        }
        ranks
    }

    // Evaluate a stationary adversary. Solve each component in sink-first
    // order, so an acyclic part needs no large dense matrices.
    fn evaluate(&self, policy: &[usize]) -> Result<Vec<Q>, String> {
        let active: Vec<_> = self.rows.iter().zip(policy).map(|(r, &i)| r.get(i)).collect();
        let successors: Vec<Vec<usize>> = active
            .iter()
            .map(|r| r.iter().flat_map(|rule| &rule.0).filter(|(_, p)| p > &0).map(|(v, _)| *v).collect())
            .collect();
        let (id, sizes) = scc(&successors);
        let mut blocks: Vec<_> = sizes.iter().map(|&m| Vec::with_capacity(m)).collect();
        let mut offset = Vec::with_capacity(id.len());
        for (v, &j) in id.iter().enumerate() {
            offset.push(blocks[j].len());
            blocks[j].push(v);
        }
        let mut mean = vec![Q::new(); id.len()];
        for (j, vertices) in blocks.iter().enumerate() {
            let m = vertices.len();
            if m == 1 && !successors[vertices[0]].contains(&vertices[0]) {
                let v = vertices[0];
                if let Some(r) = active[v] {
                    mean[v] = r.value(&mean);
                }
                continue;
            }
            let mut a = vec![vec![Q::new(); m]; m];
            let mut b = vec![vec![Q::from(1)]; m];
            for (i, &v) in vertices.iter().enumerate() {
                a[i][i] = Q::from(1);
                let rule = active[v].ok_or("terminal in a cyclic component")?;
                for (u, p) in &rule.0 {
                    if id[*u] == j {
                        a[i][offset[*u]] -= p;
                    } else {
                        b[i][0] += Q::from(p * &mean[*u]);
                    }
                }
            }
            let values = solves(&a, &b).ok_or("singular transient block")?;
            for (&v, row) in vertices.iter().zip(values) {
                mean[v] = row.into_iter().next().ok_or("empty solution row")?;
            }
        }
        Ok(mean)
    }

    // Howard iteration. Without a positive trap every policy is transient.
    // Strict improvements avoid cycling between tied policies.
    fn search(&self) -> Result<Certificate, String> {
        let ranks = self.peel(false);
        let trap: Vec<_> = self.peel(true).iter().enumerate().filter_map(|(i, x)| x.is_none().then_some(i)).collect();
        if !trap.is_empty() {
            return Ok(Certificate { ranks, cost: Cost::Trap(trap) });
        }
        let mut policy = vec![0; self.rows.len()];
        loop {
            let mean = self.evaluate(&policy)?;
            let mut improved = false;
            for (h, rules) in self.rows.iter().enumerate() {
                let mut best = mean[h].clone();
                for (j, r) in rules.iter().enumerate() {
                    let value = r.value(&mean);
                    if value > best {
                        best = value;
                        policy[h] = j;
                        improved = true;
                    }
                }
            }
            if !improved {
                return Ok(Certificate { ranks, cost: Cost::Mean(mean) });
            }
        }
    }

    fn judge(&self, cert: &Certificate) -> Result<Value, String> {
        let n = self.rows.len();
        let ranks = &cert.ranks;
        let mut support = Vec::new();
        for (v, rules) in self.rows.iter().enumerate() {
            let want = rules
                .iter()
                .try_fold(0, |acc, r| r.0.iter().filter_map(|(u, _)| ranks[*u]).min().map(|least| acc.max(least + 1)));
            if want != ranks[v] {
                return Err(format!("invalid rank at vertex {v}"));
            }
            if ranks[v].is_none() {
                support.push(v);
            }
        }
        let mut proof = json!({"ranks": ranks});
        let coefficient = match &cert.cost {
            Cost::Mean(mean) => {
                for (v, rules) in self.rows.iter().enumerate() {
                    let want = rules.iter().map(|r| r.value(mean)).max().unwrap_or_default();
                    if mean[v] < 0 || mean[v] != want {
                        return Err(format!("invalid expected time at vertex {v}"));
                    }
                }
                proof["mean"] = json!(mean.iter().map(ToString::to_string).collect::<Vec<_>>());
                Some(mean.iter().max().ok_or("empty means")?.to_string())
            }
            Cost::Trap(trap) => {
                if trap.is_empty() {
                    return Err("empty trap".into());
                }
                let mut inside = vec![false; n];
                for &v in trap {
                    if inside[v] {
                        return Err("duplicate vertex in trap".into());
                    }
                    inside[v] = true;
                }
                for &v in trap {
                    if !self.rows[v].iter().any(|r| r.0.iter().all(|(u, p)| p == &0 || inside[*u])) {
                        return Err(format!("no closed rule at vertex {v}"));
                    }
                }
                proof["trap"] = json!(trap);
                None
            }
        };
        let height = support.is_empty().then(|| ranks.iter().flatten().copied().max().unwrap_or(0));
        Ok(json!({"verdict":if support.is_empty() {"proved"} else {"false"},
            "support":support,"height":height,"coefficient":coefficient,"certificate":proof}))
    }
}

/// Proves or refutes absence of a nonempty sustained set. A null
/// coefficient means an unbounded worst mean under the supplied weights.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard(d)?;
    let certificate = if let Some(c) = d.get("certificate") { rules.read_certificate(c)? } else { rules.search()? };
    rules.judge(&certificate)
}
