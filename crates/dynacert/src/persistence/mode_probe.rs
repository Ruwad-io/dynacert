//! Adaptive probes of one fixed hidden mode. Exact normalized deadline guarantee.
//! See MODE_PROBE.md for the reset protocol and strict closed-noise boundary.
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};

struct Rules {
    max_terms: usize,
}
impl Rules {
    fn standard() -> Self {
        Self { max_terms: 1_000_000 }
    }
}

struct Design {
    energy: Q,
    noise: Q,
    radius: Q,
}

// Balanced chains: k of length s, with r of those extended by one.
fn spread(n: u64, k: u64) -> Q {
    let (s, r) = (Q::from(n / k), n % k);
    let mut total = Q::from(&s * &s) - 1u32;
    total *= k;
    total += (Q::from(&s + 1u32) * r) * 3u32;
    total * s / 12u32
}

impl Design {
    fn feasible(&self, n: u64, k: u64) -> bool {
        spread(n, k) * 4u32 * &self.noise * &self.noise < self.energy
    }

    fn best(&self, n: u64) -> u64 {
        let (mut lo, mut hi) = (1, n);
        while lo < hi {
            let k = lo + (hi - lo) / 2;
            if self.feasible(n, k) {
                hi = k;
            } else {
                lo = k + 1;
            }
        }
        lo
    }

    fn gap(&self, n: u64, k: u64) -> Q {
        if self.noise == 0 {
            return self.radius.clone() / n / n;
        }
        let threshold = Q::from(&self.noise * 2u32);
        let slack = self.energy.clone() - spread(n, k) * &threshold * &threshold;
        threshold * (1u32 + slack / &self.energy / 3u32)
    }

    fn search(&self, mut n: u64, mut left: u64) -> Value {
        let mut rows = Vec::new();
        while left > 0 {
            let k = self.best(n);
            let drop = n - k;
            let repeats = n.checked_div(drop).map_or(left, |count| left.min((count - 1).max(1)));
            rows.push(json!({"after_one":k,"repeat":repeats,"gap":self.gap(n,k).to_string()}));
            n -= drop * repeats;
            left -= repeats;
        }
        Value::Array(rows)
    }

    fn check(&self, mut n: u64, mut left: u64, cert: &Value) -> Result<u64, String> {
        for row in cert.as_array().ok_or("certificate array required")? {
            let k = row["after_one"].as_u64().filter(|x| *x > 0 && *x <= n).ok_or("invalid next count")?;
            let repeat = row["repeat"].as_u64().filter(|x| *x > 0 && *x <= left).ok_or("invalid run length")?;
            let gap = q(&row["gap"])?;
            if gap <= Q::from(&self.noise * 2u32) || spread(n, k) * &gap * &gap > self.energy {
                return Err("unattainable gap or energy".into());
            }
            if k > 1 && self.feasible(n, k - 1) {
                return Err("smaller list attainable".into());
            }
            let drop = n - k;
            let end = drop.checked_mul(repeat).and_then(|d| n.checked_sub(d)).ok_or("count underflow")?;
            // At every step of a compressed decreasing run all chains have size at most two.
            if repeat > 1 && end < drop {
                return Err("run exceeds the linear regime".into());
            }
            n = end;
            left -= repeat;
        }
        if left != 0 {
            return Err("incomplete certificate".into());
        }
        Ok(n)
    }

    fn probe(&self, n: u64) -> Result<Vec<Q>, String> {
        let k = self.best(n);
        let gap = self.gap(n, k);
        let mut coefficients = Vec::with_capacity(n as usize);
        let mut energy = Q::new();
        for j in 0..n {
            let chain_len = n / k + u64::from(j % k < n % k);
            let v = (Q::from(j / k) - Q::from(chain_len - 1) / 2u32) * &gap;
            energy += Q::from(&v * &v);
            coefficients.push(v);
        }
        if energy > self.energy {
            return Err("probe energy exceeded".into());
        }
        Ok(coefficients)
    }

    fn run(&self, n: u64, m: u64, d: &Value) -> Result<Value, String> {
        let rules = Rules::standard();
        let replies = d["replies"].as_array().ok_or("expected replies")?;
        if replies.len() as u64 > m || n > rules.max_terms as u64 {
            return Err("history or materialized probe exceeds limit".into());
        }
        let mut work = 0;
        let mut ids: Vec<u64> = (0..n).collect();
        for j in 0..=replies.len() {
            if j as u64 == m || ids.len() == 1 {
                if j != replies.len() {
                    return Err("extra replies after stopping".into());
                }
                return Ok(json!({"candidates":ids,"action":"equal_control"}));
            }
            work += ids.len();
            if work > rules.max_terms {
                return Err("materialized probe limit exceeded".into());
            }
            let coefficients = self.probe(ids.len() as u64)?;
            let Some(answer) = replies.get(j) else {
                let v: Vec<_> = coefficients.iter().map(ToString::to_string).collect();
                return Ok(json!({"candidates":ids,"action":"probe","coefficients":v}));
            };
            let y = q(answer)?;
            ids = ids
                .into_iter()
                .zip(coefficients)
                .filter_map(|(id, v)| ((v - &y).abs() <= self.noise).then_some(id))
                .collect();
            if ids.is_empty() {
                return Err("reply inconsistent with every remaining mode".into());
            }
        }
        Err("unreachable history".into())
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let n = d["modes"].as_u64().filter(|n| *n > 0).ok_or("expected positive modes")?;
    let m = d["queries"].as_u64().ok_or("expected nonnegative queries")?;
    let radius = q(&d["probe_radius"])?;
    let noise = q(&d["noise"])?;
    if radius <= 0 || noise < 0 {
        return Err("require positive radius and nonnegative noise".into());
    }
    let design = Design { energy: Q::from(&radius * &radius), noise, radius };
    let cert = match d["task"].as_str() {
        Some("search") => design.search(n, m),
        Some("verify") => d["certificate"].clone(),
        Some("run") => return design.run(n, m, d),
        _ => return Err("task must be search, verify or run".into()),
    };
    let count = design.check(n, m, &cert)?;
    Ok(json!({"scope":"normalized_hidden_mode_deadline","verdict":"proved","remaining":count,
        "normalized_squared_level":Q::from((1u64,count)).to_string(),"certificate":cert}))
}
