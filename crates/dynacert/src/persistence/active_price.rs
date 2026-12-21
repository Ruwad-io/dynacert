//! Minimum worst-case acquisition cost after bounded-error experiments on a fixed hidden mode.
//! See ACTIVE_PRICE.md for the binary block contract and the Bellman witness.
use super::binary::{fields, label, tuple};
use crate::api::q;
use rug::{ops::Pow, Integer as Z, Rational as Q};
use serde_json::{json, Value};

struct Rules {
    modes: usize,
    depth: usize,
    duration: u32,
    work: usize,
}
impl Rules {
    fn standard() -> Self {
        // Explicit subset tables, bounded transcript and integer sizes.
        Self { modes: 12, depth: 32, duration: 1024, work: 2_000_000 }
    }
}

fn array(v: &Value) -> Result<&[Value], String> {
    v.as_array().map(Vec::as_slice).ok_or("expected an array".into())
}

struct Model {
    n: u32,
    depth: usize,
    full: usize,
    // settings by mode, two letter factors per setting
    gains: Vec<Vec<[u64; 2]>>,
    // for each test, masks at all distinct left endpoints
    outcomes: Vec<Vec<(Q, usize)>>,
}

impl Model {
    fn read(d: &Value, rules: &Rules) -> Result<Self, String> {
        fields(d, &["task", "length", "rounds", "factors", "experiments", "certificate"])?;
        let n = label(&d["length"])?;
        let rounds = label(&d["rounds"])?;
        let rows = array(&d["factors"])?;
        let tests = array(&d["experiments"])?;
        if rows.is_empty()
            || rows.len() > rules.modes
            || n == 0
            || n > u64::from(rules.duration)
            || rounds > rules.depth as u64
        {
            return Err("unsupported modes, length or rounds".into());
        }
        let (n, depth) = (n as u32, rounds as usize);
        let full = (1usize << rows.len()) - 1;
        let settings = array(&rows[0])?.len();
        let size = full * rows.len();
        if settings == 0
            || settings > rules.work / size / (n as usize + 1)
            || tests.len() > rules.work / size / (depth + 1)
        {
            return Err("empty settings or explicit table limit exceeded".into());
        }
        let mut gains = Vec::new();
        for row in rows {
            let mut line = Vec::new();
            for cell in tuple(row, settings)? {
                let v = tuple(cell, 2)?;
                let pair = [label(&v[0])?, label(&v[1])?];
                if pair.contains(&0) {
                    return Err("positive factors required".into());
                }
                line.push(pair);
            }
            gains.push(line);
        }
        let mut outcomes = Vec::new();
        for test in tests {
            let mut bands = Vec::new();
            for cell in tuple(test, rows.len())? {
                let v = tuple(cell, 2)?;
                let (l, r) = (q(&v[0])?, q(&v[1])?);
                if l > r {
                    return Err("reversed observation interval".into());
                }
                bands.push((l, r));
            }
            // Any reply can be moved left to the largest surviving lower
            // endpoint without losing any survivor. Include ties on both sides.
            let mut moves = Vec::new();
            for (x, _) in &bands {
                let mut mask = 0;
                for (i, (l, r)) in bands.iter().enumerate() {
                    if l <= x && x <= r {
                        mask |= 1usize << i;
                    }
                }
                moves.push((x.clone(), mask));
            }
            moves.sort();
            moves.dedup();
            outcomes.push(moves);
        }
        Ok(Self { n, depth, full, gains, outcomes })
    }

    fn prices(&self) -> Vec<Z> {
        let mut sums = vec![Z::new(); self.full + 1];
        let mut count = Z::from(1);
        for k in 0..=self.n {
            let mut best = vec![Z::new(); self.full + 1];
            for j in 0..self.gains[0].len() {
                let costs: Vec<Z> = self
                    .gains
                    .iter()
                    .map(|row| {
                        let [a, b] = row[j];
                        Z::from(a).pow(self.n - k) * Z::from(b).pow(k)
                    })
                    .collect();
                let mut worst = vec![Z::new(); self.full + 1];
                for mask in 1..=self.full {
                    let i = mask.trailing_zeros() as usize;
                    worst[mask] = costs[i].clone().max(worst[mask & (mask - 1)].clone());
                    if j == 0 || worst[mask] < best[mask] {
                        best[mask].clone_from(&worst[mask]);
                    }
                }
            }
            for (sum, cost) in sums.iter_mut().zip(best) {
                *sum += cost * &count;
            }
            count *= self.n - k;
            count /= k + 1;
        }
        sums
    }

    fn search(&self, prices: &[Z]) -> Value {
        let mut values = prices.to_vec();
        let mut layers = Vec::new();
        for _ in 0..self.depth {
            let mut next = prices.to_vec();
            let mut rows = Vec::new();
            for mask in 1..=self.full {
                let mut choice = None;
                let mut adverse = Vec::new();
                for (a, opts) in self.outcomes.iter().enumerate() {
                    let (x, s) = opts
                        .iter()
                        .filter(|(_, s)| s & mask != 0)
                        .max_by_key(|(_, s)| &values[s & mask])
                        .expect("every mode has a report");
                    let value = &values[s & mask];
                    adverse.push(x.to_string());
                    if value < &next[mask] {
                        choice = Some(a);
                        next[mask].clone_from(value);
                    }
                }
                rows.push(json!([next[mask].to_string(), choice, adverse]));
            }
            layers.push(rows);
            values = next;
        }
        json!({"stop":prices[1..].iter().map(Z::to_string).collect::<Vec<_>>(),"layers":layers})
    }

    fn verify(&self, prices: &[Z], cert: &Value) -> Result<Z, String> {
        fields(cert, &["stop", "layers"])?;
        for (c, v) in tuple(&cert["stop"], self.full)?.iter().zip(&prices[1..]) {
            if c.as_str() != Some(v.to_string().as_str()) {
                return Err("incorrect stopping price".into());
            }
        }
        let mut prior = prices.to_vec();
        for layer in tuple(&cert["layers"], self.depth)? {
            let mut next = vec![Z::new()];
            for (i, row) in tuple(layer, self.full)?.iter().enumerate() {
                let mask = i + 1;
                let v = tuple(row, 3)?;
                let value = super::binary::natural(&v[0])?;
                let lower = tuple(&v[2], self.outcomes.len())?;
                // Lower bound for every available action, including stopping.
                if value > prices[mask] {
                    return Err("stopping refutes lower bound".into());
                }
                for (x, opts) in lower.iter().zip(&self.outcomes) {
                    let report = q(x)?;
                    if !opts.iter().any(|(y, s)| y == &report && s & mask != 0 && prior[s & mask] >= value) {
                        return Err("missing adverse report".into());
                    }
                }
                // Upper bound only for the proposed policy.
                if v[1].is_null() {
                    if value != prices[mask] {
                        return Err("invalid stopping decision".into());
                    }
                } else {
                    let a = super::binary::index(&v[1], self.outcomes.len())?;
                    if self.outcomes[a].iter().any(|(_, s)| s & mask != 0 && prior[s & mask] > value) {
                        return Err("policy exceeds claimed price".into());
                    }
                }
                next.push(value);
            }
            prior = next;
        }
        Ok(prior[self.full].clone())
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard();
    let m = Model::read(d, &rules)?;
    let prices = m.prices();
    let cert = match d["task"].as_str() {
        Some("search") if d.get("certificate").is_none() => m.search(&prices),
        Some("verify") => d["certificate"].clone(),
        _ => return Err("expected search without certificate or verify".into()),
    };
    let price = m.verify(&prices, &cert)?;
    let first = if m.depth == 0 { Value::Null } else { cert["layers"][m.depth - 1][m.full - 1][1].clone() };
    Ok(json!({"verdict":"proved","scope":"binary_block_prepaid_measurement",
        "optimal_cost":price.to_string(),"without_calibration":prices[m.full].to_string(),
        "first_experiment":first,"certificate":cert,
        "limits":{"modes":rules.modes,"rounds":rules.depth,"length":rules.duration,"work":rules.work}}))
}
