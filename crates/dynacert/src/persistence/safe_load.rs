//! Sharp reading budget and safe feedback bounds for a driven fold with Gaussian fluctuations.
//! See SAFE_LOAD.md for the reserve, variance oracle and free-waiting contract.
use super::binary::{fields, label, tuple};
use crate::api::q;
use rug::{Integer as Z, Rational as Q};
use serde_json::{json, Value};

const PREC: u32 = 128;

struct Model {
    a: Q,
    b: Q,
    m: Q,
    c: Q,
    noise: Q,
    error: Q,
}

fn number(v: &Value) -> Result<Q, String> {
    if v.as_str().is_some_and(|s| s.len() > 4096) {
        return Err("rational input too long".into());
    }
    q(v)
}

impl Model {
    fn read(d: &Value) -> Result<Self, String> {
        let a = number(&d["lower"])?;
        let b = number(&d["upper"])?;
        let m = number(&d["margin"])?;
        let noise = number(&d["noise"])?;
        let t = number(&d["hold"])?;
        if a <= 0 || b < a || m <= 0 || m >= 1 || noise < 0 || t <= 0 {
            return Err("require 0 < lower <= upper, 0 < margin < 1, noise >= 0 and hold > 0".into());
        }
        let c = Q::from(1) - m.clone().square();
        // exp(347/500)>2 by its Taylor sum through degree five.
        let bits = (m.clone() * &t * 1000u32 / 347u32).floor();
        let k = bits.numer().to_u32().unwrap_or(u32::MAX).min(4096);
        let amp = m.clone().recip() - 1u32;
        let error = (amp.clone() * (t * 2u32 + 1u32) / (Z::from(1) << k)).min(amp);
        Ok(Self { a, b, m, c, noise, error })
    }

    fn inverse(&self, y: Q) -> Q {
        if y <= 1 {
            return Q::from(0);
        }
        ((Q::from(1) - y.square().recip()) / &self.c).min(Q::from(1))
    }

    fn advance(&self, y: Q) -> Result<Value, String> {
        let radius = self.noise.clone() + &self.error;
        if y.clone() + &radius < 1 || y.clone() - &radius > self.m.clone().recip() {
            return Err("empty stationary enclosure".into());
        }
        let left = self.a.clone().max(self.inverse(y.clone() - &radius) * &self.b);
        let right = self.inverse(y + radius) * &self.b;
        if left > right {
            return Err("empty stationary enclosure".into());
        }
        Ok(json!({"lower":left.to_string(),"upper":right.to_string(),
            "hold_load":(self.c.clone()/&self.b).to_string(),
            "next_load":(self.c.clone()/&right).to_string(),
            "guarantee":(left/right).to_string()}))
    }

    // For z, certify floor(2^PREC sqrt(1-c z)). Verification uses
    // adjacent squares only, never the integer square-root algorithm.
    fn step(&self, z: Q, noise: &Q, upper: bool, supplied: Option<&Value>) -> Result<(Q, String), String> {
        let scale = Z::from(1) << PREC;
        let a = Q::from(1) - self.c.clone() * &z;
        let scaled = a.clone() * scale.clone().square();
        let root = match supplied {
            None => Z::from(scaled.numer() / scaled.denom()).sqrt(),
            Some(v) => {
                let s = v
                    .as_str()
                    .filter(|s| s.len() <= 40 && s.bytes().all(|b| b.is_ascii_digit()))
                    .ok_or("invalid root")?;
                s.parse::<Z>().map_err(|_| "invalid root")?
            }
        };
        let next = root.clone() + 1u32;
        if root.clone().square() > scaled || next.clone().square() <= scaled {
            return Err("invalid adjacent square certificate".into());
        }
        let digit = root.to_string();
        let bound = if upper { root } else { next };
        let denom = (noise.clone() * 2u32 * Q::from((bound, scale.clone())) + 1u32).square();
        let d = ((Q::from(1) - a / denom) / &self.c).min(Q::from(1));
        let raw = z.clone() / d * &scale;
        let rounded = if upper { raw.ceil() } else { raw.floor() };
        Ok(((rounded / scale).max(z).min(Q::from(1)), digit))
    }

    fn bounds(&self, n: usize, proof: Option<&Value>) -> Result<Value, String> {
        let rows = proof.map(|p| tuple(p, n)).transpose()?;
        let initial = self.a.clone() / &self.b;
        let limit = self.inverse(self.m.clone().recip() - self.noise.clone() * 2u32).max(initial.clone());
        let inflated = self.noise.clone() + &self.error;
        let mut states = [initial.clone(), initial.clone(), initial];
        let mut certificate = Vec::with_capacity(n);
        let mut open = None;
        for i in 0..n {
            let row = rows.map(|r| tuple(&r[i], 3)).transpose()?;
            let mut digits = Vec::with_capacity(3);
            for (j, z) in states.iter_mut().enumerate() {
                let noise = if j == 2 { &inflated } else { &self.noise };
                let (new, digit) = self.step(z.clone(), noise, j == 1, row.map(|r| &r[j]))?;
                *z = new.min(limit.clone());
                digits.push(digit);
            }
            if i == 0 {
                open = Some([states[0].to_string(), states[1].to_string()]);
            }
            certificate.push(digits);
        }
        Ok(json!({"certificate":certificate,"limit":limit.to_string(),
            "supremum":[states[0].to_string(),states[1].to_string()],
            "open_loop":open,"hold_guarantee":states[2].to_string(),
            "relaxation_bound":self.error.to_string(),"initial_load":(self.c.clone()/&self.b).to_string()}))
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let task = d["task"].as_str().ok_or("task required")?;
    let mut keys = vec!["task", "lower", "upper", "margin", "noise", "hold"];
    match task {
        "advance" => keys.push("report"),
        "search" => keys.push("readings"),
        "verify" => keys.extend(["readings", "certificate"]),
        _ => return Err("expected search, verify or advance".into()),
    }
    fields(d, &keys)?;
    let model = Model::read(d)?;
    if task == "advance" {
        return model.advance(number(&d["report"])?);
    }
    let n = label(&d["readings"])?;
    if n > 1024 {
        return Err("at most 1024 readings".into());
    }
    model.bounds(n as usize, (task == "verify").then_some(&d["certificate"]))
}
