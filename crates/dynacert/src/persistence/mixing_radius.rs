//! Private noisy sources at a positive switched junction. See MIXING_RADIUS.md.
//! A negative witness needs one word only. A positive conclusion requires
//! an exact identity or an upper cover of all suffixes, including the tail.
use super::binary::{fields, index, label, tuple};
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};

struct Rules;
impl Rules {
    // Limit exact rational sizes, exhaustive work and explicit stack depth.
    const SITES: usize = 64;
    const MODES: usize = 64;
    const STEPS: usize = 256;
    const TERMS: usize = 4_000_000;
    const BYTES: usize = 64;
}

type Row = Vec<Q>;
type Matrix = Vec<Row>;
fn scalar(v: &Value) -> Result<Q, String> {
    if v.as_str().is_some_and(|s| s.len() > Rules::BYTES) {
        return Err("coefficient too long".into());
    }
    let a = q(v)?;
    if a < 0 {
        return Err("nonnegative data required".into());
    }
    Ok(a)
}
fn row(v: &Value, n: usize) -> Result<Row, String> {
    tuple(v, n)?.iter().map(scalar).collect()
}
fn distribution(v: &Value, n: usize) -> Result<Row, String> {
    let p = row(v, n)?;
    if p.iter().fold(Q::new(), |s, x| s + x) != 1 {
        return Err("expected probability row".into());
    }
    Ok(p)
}
fn dot(p: &Row, z: &Row) -> Q {
    p.iter().zip(z).fold(Q::new(), |s, (a, b)| s + a.clone() * b)
}
struct Junction {
    modes: Vec<Matrix>,
    readout: Row,
    gain: Q,
    start: Row,
    residual: Row,
    cap: Q,
    floor: Q,
    power: Q,
    lines: usize,
    steps: usize,
    limit: Q,
}

impl Junction {
    fn read(d: &Value) -> Result<Self, String> {
        let gain = scalar(&d["gain"])?;
        if gain <= 0 || gain >= 1 {
            return Err("require gain strictly between zero and one".into());
        }
        let n = d["initial"]
            .as_array()
            .filter(|v| (1..=Rules::SITES).contains(&v.len()))
            .ok_or("invalid site count")?
            .len();
        let start = row(&d["initial"], n)?;
        let readout = distribution(&d["readout"], n)?;
        let rows =
            d["modes"].as_array().filter(|v| (1..=Rules::MODES).contains(&v.len())).ok_or("invalid mode count")?;
        let modes = rows
            .iter()
            .map(|m| tuple(m, n)?.iter().map(|p| distribution(p, n)).collect::<Result<Matrix, String>>())
            .collect::<Result<Vec<_>, _>>()?;
        let source = row(&d["source"], n)?;
        let noise = row(&d["noise"], n)?;
        let drift = row(&d["drift"], n)?;
        let rating = row(&d["rating"], n)?;
        let enabled = tuple(&d["enabled"], n)?;
        let mut power = Q::new();
        let mut lines = 0;
        let mut residual = Vec::new();
        for i in 0..n {
            if rating[i].clone() * 2u32 + &noise[i] > source[i] {
                return Err("rating outside sign-control regime".into());
            }
            let active = enabled[i].as_bool().ok_or("expected channel flag")?;
            lines += usize::from(active);
            power += rating[i].clone().square();
            let mut b = source[i].clone() + &drift[i];
            if active {
                b -= &rating[i];
            }
            residual.push(b);
        }
        let gap = Q::from(1) - &gain;
        let floor = residual.iter().min().unwrap().clone() / &gap;
        let cap = start.iter().max().unwrap().clone().max(residual.iter().max().unwrap().clone() / gap);
        let steps = usize::try_from(label(&d["steps"])?).map_err(|_| "invalid horizon")?;
        if steps > Rules::STEPS {
            return Err("depth limit".into());
        }
        Ok(Self { modes, readout, gain, start, residual, cap, floor, lines, power, steps, limit: scalar(&d["limit"])? })
    }

    fn step(&self, a: usize, z: &Row) -> Row {
        self.modes[a].iter().zip(&self.residual).map(|(p, b)| dot(p, z) * &self.gain + b).collect()
    }

    fn reset_value(&self) -> Option<Q> {
        if self.modes.iter().any(|m| m.iter().any(|p| p != &m[0])) {
            return None;
        }
        let gap = Q::from(1) - &self.gain;
        let l = self.modes.iter().map(|m| dot(&m[0], &self.start).max(dot(&m[0], &self.residual) / &gap)).max()?;
        Some(dot(&self.readout, &self.start).max(dot(&self.readout, &self.residual) + l * &self.gain))
    }

    // Stream all chronology-ordered words. Every longer history enters
    // its last 'steps' updates below the same componentwise cap.
    fn cover(&self) -> Result<Cover, String> {
        let mut out = Cover { lower: self.floor.clone(), upper: Q::new(), word: None, remaining: Rules::TERMS };
        let mut stack = vec![(self.start.clone(), vec![self.cap.clone(); self.start.len()], 0usize)];
        let mut path = Vec::new();
        while let Some((z, u, a)) = stack.last_mut() {
            if *a == 0 {
                out.remaining = out.remaining.checked_sub(self.start.len().pow(2)).ok_or("suffix work limit")?;
                let x = dot(&self.readout, z);
                if x > out.lower {
                    out.lower = x;
                    out.word = Some(path.clone());
                }
                if path.len() == self.steps {
                    out.upper = out.upper.max(dot(&self.readout, u));
                    stack.pop();
                    path.pop();
                    continue;
                }
            }
            if *a == self.modes.len() {
                stack.pop();
                path.pop();
                continue;
            }
            let i = *a;
            *a += 1;
            path.push(i);
            let pair = (self.step(i, z), self.step(i, u), 0);
            stack.push(pair);
        }
        out.upper = out.upper.max(out.lower.clone());
        Ok(out)
    }

    fn search(&self) -> Result<Value, String> {
        if let Some(value) = self.reset_value() {
            return Ok(json!({"reset":value.to_string()}));
        }
        let c = self.cover()?;
        if c.lower > self.limit {
            if let Some(word) = c.word {
                return Ok(json!({"violation":word}));
            }
        }
        Ok(json!({"bounds":[c.lower.to_string(),c.upper.to_string()],"word":c.word}))
    }

    fn evaluate(&self, v: &Value) -> Result<Q, String> {
        let word = v.as_array().filter(|w| w.len() <= self.steps).ok_or("word exceeds horizon")?;
        let mut z = self.start.clone();
        for a in word {
            z = self.step(index(a, self.modes.len())?, &z);
        }
        Ok(dot(&self.readout, &z))
    }

    fn verify(&self, c: &Value) -> Result<Value, String> {
        let (lo, hi) = if let Some(value) = c.get("reset") {
            fields(c, &["reset"])?;
            let exact = self.reset_value().ok_or("not a reset family")?;
            if value != &json!(exact.to_string()) {
                return Err("wrong reset value".into());
            }
            (exact.clone(), exact)
        } else if let Some(word) = c.get("violation") {
            fields(c, &["violation"])?;
            let x = self.evaluate(word)?;
            if x <= self.limit {
                return Err("no strict violation".into());
            }
            (x, self.cap.clone())
        } else {
            fields(c, &["bounds", "word"])?;
            let witness = c.get("word").ok_or("missing witness")?;
            let lo = if witness.is_null() { self.floor.clone() } else { self.evaluate(witness)? };
            let replay = self.cover()?;
            if lo != replay.lower || c["bounds"] != json!([lo.to_string(), replay.upper.to_string()]) {
                return Err("invalid support bounds".into());
            }
            (lo, replay.upper)
        };
        let verdict = if hi <= self.limit {
            "safe"
        } else if lo > self.limit {
            "unsafe"
        } else {
            "inconclusive"
        };
        Ok(json!({"verdict":verdict,"lower":lo.to_string(),"upper":hi.to_string(),
            "channels":self.lines,"rated_power":self.power.to_string(),"certificate":c}))
    }
}

struct Cover {
    lower: Q,
    upper: Q,
    word: Option<Vec<usize>>,
    remaining: usize,
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let mut keys = vec![
        "task", "gain", "initial", "readout", "modes", "source", "noise", "drift", "rating", "enabled", "steps",
        "limit",
    ];
    let model = Junction::read(d)?;
    match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys)?;
            model.verify(&model.search()?)
        }
        Some("verify") => {
            keys.push("certificate");
            fields(d, &keys)?;
            model.verify(&d["certificate"])
        }
        _ => Err("expected search or verify".into()),
    }
}
