//! A public single-sender bus for noisy scalar flows.
//! Physical deadlines are strict. Certificates are cyclic words or
//! decreasing ranks on a forward-closed set of age vectors.
use super::binary::{fields, index, label, tuple};
use crate::api::q;
use serde_json::{json, Value};
use std::collections::BTreeMap;

struct Rules;
impl Rules {
    // Limits on exact exponent growth and explicit graph storage.
    const SITES: usize = 64;
    const DIGITS: usize = 80;
    const STEPS: usize = 4096;
    const STATES: usize = 50_000;
}

// For integrators, ceil(D*z) retains every comparison with K=N/D.
// Keep separate numerator and denominator for each site's normalized capacity.
struct Grid {
    budget: u64,
    scales: Vec<(u64, u64)>,
}

struct Bus {
    grid: Option<Grid>,
    periods: Vec<u64>,
    bits: Vec<u32>,
}

fn deadline(site: &Value) -> Result<(u64, u32), String> {
    fields(site, &["growth", "drift", "actuation", "error", "radius"])?;
    let get = |key: &str| {
        let v = &site[key];
        if v.as_str().is_some_and(|s| s.len() > Rules::DIGITS) {
            return Err("coefficient too long".to_string());
        }
        q(v)
    };
    let a = get("growth")?;
    let w = get("drift")?;
    let u = get("actuation")?;
    let e = get("error")?;
    let mut r = get("radius")?;
    if a < 1 || w <= 0 || u < 0 || e < 0 || r <= 0 {
        return Err("invalid plant".into());
    }
    if u < w {
        return Ok((0, 0));
    }
    if a > 1 {
        r = r.min((u - &w) / (a.clone() - 1u32));
    }
    // delta(k+1)=(delta(k)-w)/a. The contact delta=e is excluded.
    let (p, delta) = if a == 1 {
        if r <= e {
            return Ok((0, 0));
        }
        let mut steps = ((r.clone() - &e) / &w).ceil().numer().clone();
        steps -= 1;
        let p = steps.to_u64().ok_or("deadline too large")?;
        (p, r.clone() - w * p)
    } else {
        let mut d = r.clone();
        let mut p = 0;
        loop {
            let next = (d.clone() - &w) / &a;
            if next <= e {
                break;
            }
            if p == Rules::STEPS {
                return Err("growth horizon limit".into());
            }
            p += 1;
            d = next;
        }
        (p as u64, d)
    };
    if p == 0 {
        return Ok((0, 0));
    }
    let mut letters = ((r - &e) / (delta - e)).ceil().numer().clone();
    letters -= 1;
    Ok((p, letters.significant_bits()))
}

impl Bus {
    fn read(d: &Value) -> Result<Self, String> {
        let sites =
            d["sites"].as_array().filter(|v| (1..=Rules::SITES).contains(&v.len())).ok_or("invalid site count")?;
        let (periods, bits) = sites.iter().map(deadline).collect::<Result<Vec<_>, _>>()?.into_iter().unzip();
        let grid = if let Some(b) = d.get("packet_bits") {
            let budget = label(b)?;
            let mut scales = Vec::new();
            for site in sites {
                if q(&site["growth"])? != 1 {
                    return Err("packet_bits requires integrators".into());
                }
                let k = (q(&site["radius"])? - q(&site["error"])?) / q(&site["drift"])? - 1u32;
                let pair = if k <= 0 {
                    (0, 1)
                } else {
                    (
                        k.numer().to_u64().ok_or("grid numerator too large")?,
                        k.denom().to_u64().ok_or("grid denominator too large")?,
                    )
                };
                scales.push(pair);
            }
            Some(Grid { budget, scales })
        } else {
            None
        };
        Ok(Self { periods, bits, grid })
    }

    fn step(&self, state: &[u64], sender: usize) -> Option<Vec<u64>> {
        let mut next = state.to_vec();
        if let Some(grid) = &self.grid {
            for (i, x) in next.iter_mut().enumerate() {
                let (limit, scale) = grid.scales[i];
                let sum = u128::from(*x) + u128::from(scale);
                // Sum is positive and fits in 65 bits, even for enormous packet budgets.
                let y = if i == sender { 1 + ((sum - 1) >> grid.budget.min(65)) } else { sum };
                if y > u128::from(limit) {
                    return None;
                }
                *x = y as u64;
            }
            return Some(next);
        }
        for (i, x) in next.iter_mut().enumerate() {
            if i == sender {
                *x = 0;
            } else {
                *x += 1;
            }
            if *x >= self.periods[i] {
                return None;
            }
        }
        Some(next)
    }

    fn valid(&self, s: &[u64]) -> bool {
        if let Some(grid) = &self.grid {
            s.iter().zip(&grid.scales).all(|(x, (limit, _))| x <= limit)
        } else {
            s.iter().zip(&self.periods).all(|(x, p)| x < p)
        }
    }

    fn propose(&self) -> Result<Value, String> {
        let n = self.periods.len();
        if let Some(i) = self.periods.iter().position(|&p| p == 0) {
            return Ok(json!({"blocked":i}));
        }
        if self.grid.is_none() && self.periods.iter().all(|&p| p >= n as u64) {
            return Ok(json!({"cycle":(0..n).collect::<Vec<_>>()}));
        }
        // Iterative depth-first traversal. For a live state, mark its stack position.
        let root = vec![0; n];
        let mut stack = vec![(root.clone(), 0usize, 0u64)];
        let mut live = BTreeMap::from([(root, 0usize)]);
        let mut done = BTreeMap::<Vec<u64>, u64>::new();
        let mut path = Vec::new();
        while let Some((state, sender, rank)) = stack.last_mut() {
            if *sender == n {
                let (s, _, r) = stack.pop().unwrap();
                live.remove(&s);
                done.insert(s, r);
                path.pop();
                if let Some(parent) = stack.last_mut() {
                    parent.2 = parent.2.max(r + 1);
                }
                continue;
            }
            let i = *sender;
            *sender += 1;
            let Some(s) = self.step(state, i) else { continue };
            if let Some(&j) = live.get(&s) {
                path.push(i);
                return if self.grid.is_some() {
                    Ok(json!({"cycle":&path[j..],"start":s}))
                } else {
                    Ok(json!({"cycle":&path[j..]}))
                };
            }
            if let Some(&r) = done.get(&s) {
                *rank = (*rank).max(r + 1);
                continue;
            }
            if done.len() + live.len() >= Rules::STATES {
                return Err("explicit state graph limit".into());
            }
            live.insert(s.clone(), stack.len());
            stack.push((s, 0, 0));
            path.push(i);
        }
        Ok(json!({"ranks":done.into_iter().collect::<Vec<_>>()}))
    }

    fn judge(&self, c: &Value) -> Result<Value, String> {
        let n = self.periods.len();
        let verdict = if self.periods.contains(&0) {
            fields(c, &["blocked"])?;
            if self.periods[index(&c["blocked"], n)?] != 0 {
                return Err("unproved physical obstruction".into());
            }
            "impossible"
        } else if c.get("cycle").is_some() {
            if self.grid.is_some() {
                fields(c, &["cycle", "start"])?;
            } else {
                fields(c, &["cycle"])?;
            }
            let word =
                c["cycle"].as_array().filter(|v| (1..=Rules::STATES).contains(&v.len())).ok_or("invalid word")?;
            if self.grid.is_some() {
                let start = tuple(&c["start"], n)?.iter().map(label).collect::<Result<Vec<_>, _>>()?;
                if !self.valid(&start) {
                    return Err("invalid starting bound".into());
                }
                let mut state = start.clone();
                for sender in word {
                    state = self.step(&state, index(sender, n)?).ok_or("packet bound missed")?;
                }
                if state != start {
                    return Err("integer cycle not closed".into());
                }
            } else {
                let mut last = vec![None; n];
                for (t, x) in word.iter().chain(word).enumerate() {
                    let i = index(x, n)?;
                    if let Some(prev) = last[i] {
                        if (t - prev) as u64 > self.periods[i] {
                            return Err("deadline missed".into());
                        }
                    }
                    last[i] = Some(t);
                }
                if last.contains(&None) {
                    return Err("missing site".into());
                }
            }
            "feasible"
        } else {
            fields(c, &["ranks"])?;
            let list = c["ranks"].as_array().filter(|v| v.len() <= Rules::STATES).ok_or("missing ranks")?;
            let mut map = BTreeMap::new();
            for entry in list {
                let v = tuple(entry, 2)?;
                let s = tuple(&v[0], n)?.iter().map(label).collect::<Result<Vec<_>, _>>()?;
                if !self.valid(&s) || map.insert(s, label(&v[1])?).is_some() {
                    return Err("invalid state vector".into());
                }
            }
            if !map.contains_key(&vec![0; n]) {
                return Err("missing origin".into());
            }
            for (s, r) in &map {
                for i in 0..n {
                    if let Some(next) = self.step(s, i) {
                        if map.get(&next).is_none_or(|v| v >= r) {
                            return Err("rank must decrease".into());
                        }
                    }
                }
            }
            "impossible"
        };
        if let Some(grid) = &self.grid {
            return Ok(json!({"verdict":verdict,"deadlines":self.periods,"packet_bits":grid.budget,"certificate":c}));
        }
        let bits = if verdict == "feasible" { json!(self.bits) } else { Value::Null };
        Ok(json!({"verdict":verdict,"deadlines":self.periods,"sufficient_bits":bits,"certificate":c}))
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let bus = Bus::read(d)?;
    let mut keys = vec!["task", "sites"];
    if bus.grid.is_some() {
        keys.push("packet_bits");
    }
    match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys)?;
            bus.judge(&bus.propose()?)
        }
        Some("verify") => {
            keys.push("certificate");
            fields(d, &keys)?;
            bus.judge(&d["certificate"])
        }
        _ => Err("expected search or verify".into()),
    }
}
