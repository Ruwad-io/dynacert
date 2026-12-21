//! Exact cost of finite derivations with a penalty for each unproved leaf.
//!
//! A rule supplies one unit at its conclusion and consumes one at every
//! occurrence of a premise. Costs, penalties and demands are nonnegative
//! rationals. A valid certificate proves optimality even against arbitrary
//! nonnegative real rule masses. Search uses Knuth's shortest derivation
//! algorithm. The judge checks the potential and a grounded derivation
//! without a priority queue, then checks the balance of their expansion.
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};
use std::cmp::Reverse;
use std::collections::BinaryHeap;

struct Inference {
    conclusion: usize,
    premises: Vec<usize>,
    cost: Q,
}

struct Rules {
    penalties: Vec<Q>,
    demand: Vec<Q>,
    inferences: Vec<Inference>,
    budget: Q,
}

fn fields(d: &Value, names: &[&str]) -> Result<(), String> {
    let m = d.as_object().ok_or("expected an object for proof_balance")?;
    if m.keys().any(|k| !names.contains(&k.as_str())) {
        return Err("unexpected field for proof_balance".into());
    }
    Ok(())
}

fn weight(v: &Value) -> Result<Q, String> {
    let w = q(v)?;
    if w < 0 {
        return Err("expected a nonnegative rational".into());
    }
    Ok(w)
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
    v.as_u64().and_then(|u| usize::try_from(u).ok()).filter(|&i| i < n).ok_or_else(|| "invalid index".into())
}

fn strings(a: &[Q]) -> Vec<String> {
    a.iter().map(ToString::to_string).collect()
}

impl Rules {
    fn standard(d: &Value) -> Result<Self, String> {
        fields(d, &["penalties", "demand", "rules", "budget", "certificate"])?;
        let penalties = array(&d["penalties"])?.iter().map(weight).collect::<Result<Vec<_>, _>>()?;
        let n = penalties.len();
        if n == 0 {
            return Err("at least one item is required".into());
        }
        let demand = sized(&d["demand"], n)?.iter().map(weight).collect::<Result<Vec<_>, _>>()?;
        let mut inferences = Vec::new();
        for r in array(&d["rules"])? {
            fields(r, &["conclusion", "premises", "cost"])?;
            let conclusion = index(&r["conclusion"], n)?;
            let premises = array(&r["premises"])?.iter().map(|v| index(v, n)).collect::<Result<Vec<_>, _>>()?;
            inferences.push(Inference { conclusion, premises, cost: weight(&r["cost"])? });
        }
        // The default question is whether zero cost is possible.
        let budget = d.get("budget").map(weight).transpose()?.unwrap_or_default();
        Ok(Self { penalties, demand, inferences, budget })
    }

    fn search(&self) -> Value {
        let n = self.penalties.len();
        let mut potential = self.penalties.clone();
        let mut choice = vec![None; n];
        let mut order = Vec::with_capacity(n);
        let mut settled = vec![false; n];
        let mut queue = BinaryHeap::new();
        for (i, p) in self.penalties.iter().enumerate() {
            queue.push(Reverse((p.clone(), i, None)));
        }
        let mut uses = vec![Vec::new(); n];
        let mut remaining = Vec::new();
        let mut total = Vec::new();
        for (i, r) in self.inferences.iter().enumerate() {
            remaining.push(r.premises.len());
            total.push(r.cost.clone());
            if r.premises.is_empty() {
                queue.push(Reverse((r.cost.clone(), r.conclusion, Some(i))));
            }
            for &p in &r.premises {
                uses[p].push(i);
            }
        }
        while let Some(Reverse((price, item, source))) = queue.pop() {
            if settled[item] {
                continue;
            }
            settled[item] = true;
            potential[item] = price;
            choice[item] = source;
            order.push(item);
            for &i in &uses[item] {
                remaining[i] -= 1;
                total[i] += &potential[item];
                if remaining[i] == 0 {
                    queue.push(Reverse((total[i].clone(), self.inferences[i].conclusion, Some(i))));
                }
            }
        }
        json!({"order":order, "choice":choice, "potential":strings(&potential)})
    }

    fn judge(&self, certificate: &Value) -> Result<Value, String> {
        fields(certificate, &["potential", "order", "choice"])?;
        let n = self.penalties.len();
        let u = sized(&certificate["potential"], n)?.iter().map(weight).collect::<Result<Vec<_>, _>>()?;
        let order = sized(&certificate["order"], n)?.iter().map(|v| index(v, n)).collect::<Result<Vec<_>, _>>()?;
        let choices = sized(&certificate["choice"], n)?;
        // Dual feasibility, including rules unused by the proposed tree.
        for (v, cap) in u.iter().zip(&self.penalties) {
            if v > cap {
                return Err("potential exceeds leaf penalty".into());
            }
        }
        let mut tight = Vec::new();
        for r in &self.inferences {
            let mut rhs = r.cost.clone();
            for &p in &r.premises {
                rhs += &u[p];
            }
            if u[r.conclusion] > rhs {
                return Err("potential violates a rule".into());
            }
            tight.push(u[r.conclusion] == rhs);
        }

        // A tight cycle alone is not a finite derivation. Every selected
        // inference must have all of its premises strictly earlier.
        let mut selected = vec![None; n];
        let mut seen = vec![false; n];
        for &v in &order {
            if seen[v] {
                return Err("repeated item in certificate order".into());
            }
            if choices[v].is_null() {
                if u[v] != self.penalties[v] {
                    return Err("unproved leaf does not pay its penalty".into());
                }
            } else {
                let i = index(&choices[v], self.inferences.len())?;
                let r = &self.inferences[i];
                if r.conclusion != v || !tight[i] || r.premises.iter().any(|&p| !seen[p]) {
                    return Err("invalid or ungrounded derivation".into());
                }
                selected[v] = Some(i);
            }
            seen[v] = true;
        }

        // Expand counts only, keeping repeated premises. A small certificate
        // may represent a tree with exponentially many nodes.
        let mut needed = self.demand.clone();
        let mut mass = vec![Q::new(); self.inferences.len()];
        let mut paid = vec![Q::new(); n];
        for &v in order.iter().rev() {
            if let Some(i) = selected[v] {
                mass[i] = needed[v].clone();
                for &p in &self.inferences[i].premises {
                    needed[p] += &mass[i];
                }
            } else {
                paid[v] = needed[v].clone();
            }
        }
        let mut balance = paid.clone();
        let mut price = Q::new();
        for (r, amount) in self.inferences.iter().zip(&mass) {
            balance[r.conclusion] += amount;
            for &p in &r.premises {
                balance[p] -= amount;
            }
            price += Q::from(amount * &r.cost);
        }
        let mut bound = Q::new();
        for v in 0..n {
            price += Q::from(&paid[v] * &self.penalties[v]);
            bound += Q::from(&u[v] * &self.demand[v]);
        }
        if balance != self.demand || price != bound {
            return Err("inconsistent primal and dual certificates".into());
        }
        let verdict = if price <= self.budget { "proved" } else { "false" };
        Ok(json!({"verdict":verdict, "minimum":price.to_string(), "budget":self.budget.to_string(),
            "rule_mass":strings(&mass), "unproved_mass":strings(&paid),
            "certificate":{"order":order,"choice":choices,"potential":strings(&u)}}))
    }
}

/// Decide whether the minimum cost of supplying the demand is at most the
/// budget (zero by default). A supplied certificate bypasses the search.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard(d)?;
    match d.get("certificate") {
        Some(c) => rules.judge(c),
        None => rules.judge(&rules.search()),
    }
}
