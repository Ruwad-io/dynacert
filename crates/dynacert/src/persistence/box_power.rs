//! Exact certificates for independent scalar packets and a shared power supply.
//! Natural index order for sign elimination. See RESOURCE_BOUNDS.md.
use super::binary::{fields, index, label, tuple};
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};
use std::collections::BTreeSet;

struct Rules;
impl Rules {
    // Bounds on the input, dense local tables, and intermediate certificates.
    const SITES: usize = 128;
    const BITS: u64 = 48;
    const DIGITS: usize = 80;
    const ARITY: usize = 16;
    const CELLS: usize = 262144;
}

fn read(v: &Value) -> Result<Q, String> {
    if v.as_str().is_some_and(|s| s.len() > Rules::DIGITS) {
        return Err("rational too long".into());
    }
    q(v)
}
fn vector(v: &Value, n: usize) -> Result<Vec<Q>, String> {
    tuple(v, n)?.iter().map(read).collect()
}

struct BoxModel {
    radii: Vec<Q>,
    upper: Vec<Q>,
    lower: Vec<Q>,
    matrix: Vec<Vec<Q>>,
    slack: Vec<Q>,
    prices: Vec<Q>,
    peak: Vec<Q>,
    cap: Vec<Q>,
}

struct Factor {
    vars: Vec<usize>,
    values: Vec<Q>,
}
fn key(vars: &[usize], signs: &[bool]) -> usize {
    vars.iter().enumerate().fold(0, |m, (k, &i)| m | ((signs[i] as usize) << k))
}
fn assign(vars: &[usize], mask: usize, signs: &mut [bool]) {
    for (k, &i) in vars.iter().enumerate() {
        signs[i] = mask & (1 << k) != 0;
    }
}
fn cells(arity: usize, total: &mut usize) -> Result<usize, String> {
    if arity > Rules::ARITY {
        return Err("elimination width limit".into());
    }
    let count = 1usize << arity;
    *total += count;
    if *total > Rules::CELLS {
        return Err("elimination table limit".into());
    }
    Ok(count)
}

impl BoxModel {
    fn parse(d: &Value) -> Result<Self, String> {
        let n =
            d["radii"].as_array().filter(|v| (1..=Rules::SITES).contains(&v.len())).ok_or("invalid dimension")?.len();
        let radii = vector(&d["radii"], n)?;
        let noise = vector(&d["noise"], n)?;
        let prices = vector(&d["prices"], n)?;
        let cap = vector(&d["cap"], n)?;
        let disturbance = vector(&d["drift"], n)?;
        let matrix = tuple(&d["matrix"], n)?.iter().map(|r| vector(r, n)).collect::<Result<Vec<_>, _>>()?;
        let bits = tuple(&d["bits"], n)?;
        let mut upper = Vec::new();
        let mut lower = Vec::new();
        let mut slack = Vec::new();
        let mut peak = Vec::new();
        for i in 0..n {
            let b = label(&bits[i])?;
            if b > Rules::BITS || radii[i] <= 0 || noise[i] < 0 || disturbance[i] < 0 || prices[i] <= 0 || cap[i] < 0 {
                return Err("invalid size, price or bound".into());
            }
            let a = noise[i].clone().min(radii[i].clone());
            let rho = a.clone() + (radii[i].clone() - &a) / (1u64 << b);
            lower.push(if b <= 1 { rho.clone() } else { a });
            upper.push(rho);
            let s = radii[i].clone() - &disturbance[i];
            let spread = matrix[i].iter().zip(&radii).fold(Q::new(), |t, (x, r)| t + x.clone().abs() * r);
            peak.push((spread - &s).max(Q::new()));
            slack.push(s);
        }
        Ok(Self { radii, upper, lower, matrix, slack, prices, peak, cap })
    }

    fn failure(&self, i: usize) -> Option<&'static str> {
        let width = self.matrix[i].iter().zip(&self.upper).fold(Q::new(), |t, (x, r)| t + x.clone().abs() * r);
        if width > self.slack[i] {
            Some("precision")
        } else if self.peak[i] > self.cap[i] {
            Some("actuator")
        } else {
            None
        }
    }

    fn power(&self, i: usize, h: &[Q], signs: &[bool]) -> Q {
        let mut b = Q::new();
        let mut width = Q::new();
        for (j, a) in self.matrix[i].iter().enumerate() {
            if *a == 0 {
                continue;
            }
            let term = (self.radii[j].clone() - &h[j]) * a;
            if signs[j] {
                b += term;
            } else {
                b -= term;
            }
            width += a.clone().abs() * &h[j];
        }
        (b.abs() + width - &self.slack[i]).max(Q::new()).square() * &self.prices[i]
    }

    // Each table is the maximum of the two branches over the eliminated bit.
    // The lower run needs just a maximizing assignment. The upper run checks
    // both branches at every entry against the supplied table.
    fn eliminate(&self, h: &[Q], replay: Option<&Value>) -> Result<(Q, Vec<bool>, Vec<Value>), String> {
        let n = h.len();
        let supplied = replay.map(|v| tuple(v, n)).transpose()?;
        let mut bins: Vec<Vec<Factor>> = (0..n).map(|_| vec![]).collect();
        let mut signs = vec![false; n];
        let mut total = 0;
        let mut constant = Q::new();
        for (i, row) in self.matrix.iter().enumerate() {
            let vars = (0..n).filter(|&j| row[j] != 0 && self.radii[j] != h[j]).collect::<Vec<_>>();
            let count = cells(vars.len(), &mut total)?;
            let values = (0..count)
                .map(|k| {
                    assign(&vars, k, &mut signs);
                    self.power(i, h, &signs)
                })
                .collect::<Vec<_>>();
            if vars.is_empty() {
                constant += &values[0];
            } else {
                bins[vars[0]].push(Factor { vars, values });
            }
        }
        let mut trace = Vec::new();
        let mut tables = Vec::new();
        for i in 0..n {
            let group = std::mem::take(&mut bins[i]);
            let vars = group
                .iter()
                .flat_map(|f| f.vars.iter().copied())
                .filter(|&j| j != i)
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect::<Vec<_>>();
            let count = cells(vars.len(), &mut total)?;
            let mut values = Vec::with_capacity(count);
            let mut choice = Vec::with_capacity(count);
            for k in 0..count {
                assign(&vars, k, &mut signs);
                let mut sum = |bit: bool| {
                    signs[i] = bit;
                    group.iter().fold(Q::new(), |v, f| v + &f.values[key(&f.vars, &signs)])
                };
                let (l, r) = (sum(false), sum(true));
                choice.push(r > l);
                values.push(l.max(r));
            }
            let table = json!(values.iter().map(ToString::to_string).collect::<Vec<_>>());
            if supplied.is_some_and(|rows| rows[i] != table) {
                return Err("upper table mismatch".into());
            }
            tables.push(table);
            trace.push((vars.clone(), choice));
            if vars.is_empty() {
                constant += &values[0];
            } else {
                bins[vars[0]].push(Factor { vars, values });
            }
        }
        for (i, (vars, bits)) in trace.into_iter().enumerate().rev() {
            signs[i] = bits[key(&vars, &signs)];
        }
        Ok((constant, signs, tables))
    }

    fn propose(&self) -> Result<Value, String> {
        for i in 0..self.radii.len() {
            if self.failure(i).is_some() {
                return Ok(json!({"row":i}));
            }
        }
        let (_, signs, _) = self.eliminate(&self.lower, None)?;
        let (_, _, tables) = self.eliminate(&self.upper, None)?;
        Ok(json!({"signs":signs,"tables":tables}))
    }
    fn judge(&self, c: &Value) -> Result<Value, String> {
        let n = self.radii.len();
        if let Some(row) = c.get("row") {
            fields(c, &["row"])?;
            let cause = self.failure(index(row, n)?).ok_or("row is feasible")?;
            return Ok(json!({"verdict":"impossible","cause":cause,"certificate":c}));
        }
        fields(c, &["signs", "tables"])?;
        if (0..n).any(|i| self.failure(i).is_some()) {
            return Err("infeasible plant".into());
        }
        let signs =
            tuple(&c["signs"], n)?.iter().map(|x| x.as_bool().ok_or("invalid sign")).collect::<Result<Vec<_>, _>>()?;
        let low = (0..n).fold(Q::new(), |s, i| s + self.power(i, &self.lower, &signs));
        let (high, _, _) = self.eliminate(&self.upper, Some(&c["tables"]))?;
        Ok(json!({"verdict":if low==high{"exact"}else{"bounded"},
            "lower_power":low.to_string(),"upper_power":high.to_string(),
            "component_peaks":self.peak.iter().map(ToString::to_string).collect::<Vec<_>>(),"certificate":c}))
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys = ["task", "radii", "matrix", "noise", "drift", "bits", "prices", "cap", "certificate"];
    let model = BoxModel::parse(d)?;
    match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys[..8])?;
            model.judge(&model.propose()?)
        }
        Some("verify") => {
            fields(d, &keys)?;
            model.judge(&d["certificate"])
        }
        _ => Err("expected search or verify".into()),
    }
}
