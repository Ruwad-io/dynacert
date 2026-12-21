//! Bounds for predicting a Gaussian record with a power-law observation Gram matrix.
//! See GRAM_TAIL.md for the two model contracts and the history-preserving TV risk.
use super::binary::{fields, label};
use crate::api::q;
use rug::{
    float::{Constant, Round},
    ops::{MulAssignRound, Pow},
    Float, Integer, Rational as Q,
};
use serde_json::{json, Value};

// Working precision and outward output grid. Size limits bound GMP powers
// and keep all index expressions in u64, including d*n and n+l+1.
const PREC: u32 = 192;
const GRID: u32 = 128;
const MAX_POWER: u64 = 128;
const MAX_INDEX: u64 = 1 << 50;
const MAX_SCALAR: usize = 2048;

fn number(x: &Value) -> Result<Q, String> {
    if x.as_str().is_some_and(|s| s.len() > MAX_SCALAR) {
        return Err("rational too long".into());
    }
    q(x)
}

// All quantities are nonnegative. Round only the final probability to a
// dyadic grid, without converting through a platform floating-point type.
fn endpoint(x: Float, round: Round) -> Result<Q, String> {
    let (z, _) = (x << GRID).to_integer_round(round).ok_or("non-finite probability")?;
    Ok(Q::from((z, Integer::from(1) << GRID)))
}
fn fourth(x: Q, r: Round) -> Float {
    let mut f = Float::with_val_round(PREC, x, r).0;
    f.sqrt_round(r);
    f.sqrt_round(r);
    f
}
fn critical(scale: &Q, r: Round) -> Result<Q, String> {
    let mut x = Float::with_val_round(PREC, Constant::Pi, r).0;
    x.mul_assign_round(scale, r);
    x >>= 3;
    x.sqrt_round(r);
    x.erf_round(r);
    endpoint(x, r)
}

struct Model {
    d: u32,
    n: u64,
    scale: Q,
    attained: bool,
    sharpen: bool,
    tolerance: Q,
}
impl Model {
    fn read(v: &Value) -> Result<Self, String> {
        let d = label(&v["twice_power"])?;
        let n = label(&v["prefix"])?;
        let scale = number(&v["scale_squared"])?;
        let tolerance = number(&v["tolerance"])?;
        let attained = match v["contract"].as_str() {
            Some("attained") => true,
            Some("dominated") => false,
            _ => return Err("expected attained or dominated".into()),
        };
        if d == 0 || d > MAX_POWER || n > MAX_INDEX || scale <= 0 || !(0..=1).contains(&tolerance) {
            return Err("unsupported exponent, prefix, scale or tolerance".into());
        }
        let sharpen = match v.get("hilbert_schmidt") {
            None => false,
            Some(flag) => flag.as_bool().ok_or("expected a boolean")?,
        };
        Ok(Self { d: d as u32, n, scale, attained, sharpen, tolerance })
    }

    fn witness(&self) -> Option<u64> {
        if self.attained && self.d > 2 {
            let d = u64::from(self.d);
            Some((d * self.n + 1) / (d - 2))
        } else {
            None
        }
    }

    fn upper(&self) -> Result<Q, String> {
        if self.d == 1 {
            return Ok(Q::from(1));
        }
        if self.d == 2 {
            return critical(&self.scale, Round::Up);
        }
        let b = 2 * self.n + 1;
        // T^2 is rational even for odd d. erf(sqrt(T/8)) is G(sqrt(T)).
        let mut t2 = (self.scale.clone() * (Q::from((b, self.d - 2)) + 1u32)).square() / Integer::from(b).pow(self.d);
        if self.sharpen && self.n > 0 {
            let hs =
                self.scale.clone().square() / Integer::from(2 * self.n).pow(self.d - 2) / (self.d - 1) / (self.d - 2);
            t2 = t2.min(hs);
        }
        let mut x = fourth(t2 / 64u32, Round::Up);
        x.erf_round(Round::Up);
        endpoint(x, Round::Up)
    }

    fn lower(&self, index: Option<u64>) -> Result<Q, String> {
        if !self.attained {
            return Ok(Q::from(0));
        }
        if self.d == 1 {
            return Ok(Q::from(1));
        }
        if self.d == 2 {
            return critical(&self.scale, Round::Down);
        }
        let l = index.ok_or("missing witness row")?;
        if l > 4 * MAX_INDEX {
            return Err("witness index too large".into());
        }
        let c2 = self.scale.clone().square() * Integer::from(2 * l + 1).pow(self.d);
        let tail = Q::from((1, Integer::from(1 + self.n + l).pow(self.d - 1) * (self.d - 1)));
        let total = Q::from((1, Integer::from(1 + l).pow(self.d)))
            + Q::from((1, Integer::from(1 + l).pow(self.d - 1) * (self.d - 1)));
        // erfc is decreasing. Its argument must be rounded up.
        let mut a = fourth((total - &tail).square() * &c2 / 4u32, Round::Up);
        a.erfc_round(Round::Down);
        let mut b = fourth(tail.square() * c2 / 4u32, Round::Down);
        b.erf_round(Round::Down);
        a.mul_assign_round(&b, Round::Down);
        a >>= 1;
        endpoint(a, Round::Down)
    }

    fn check(&self, certificate: Option<&Value>) -> Result<Value, String> {
        let index = if let Some(c) = certificate {
            fields(c, &["index", "lower", "upper"])?;
            if self.attained && self.d > 2 {
                Some(label(&c["index"])?)
            } else {
                None
            }
        } else {
            self.witness()
        };
        let lo = self.lower(index)?;
        let hi = self.upper()?;
        let proof = json!({"index":index,"lower":lo.to_string(),"upper":hi.to_string()});
        if certificate.is_some_and(|c| c != &proof) || lo > hi {
            return Err("invalid TV certificate".into());
        }
        let verdict = if hi <= self.tolerance {
            "sufficient"
        } else if lo > self.tolerance {
            "insufficient"
        } else {
            "undetermined"
        };
        Ok(json!({"verdict":verdict,"certificate":proof}))
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys =
        ["task", "contract", "twice_power", "prefix", "scale_squared", "tolerance", "hilbert_schmidt", "certificate"];
    let verify = match d["task"].as_str() {
        Some("search") => false,
        Some("verify") => true,
        _ => return Err("expected search or verify".into()),
    };
    fields(d, if verify { &keys } else { &keys[..7] })?;
    Model::read(d)?.check(verify.then_some(&d["certificate"]))
}
