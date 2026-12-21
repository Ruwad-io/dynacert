//! Bound messages needed under simultaneous actuation and residual oracle check budgets.
use super::binary::{fields, label, natural};
use rug::{ops::Pow, Integer};
use serde_json::{json, Value};

// K^n uses at most 65537 bits with two u32 alphabets and 1024 dates.
// Larger input budgets than its decimal length cannot improve the answer.
const MAX_LENGTH: u64 = 1024;
const MAX_DIGITS: usize = 20000;

struct Model {
    register: Integer,
    alphabet: Integer,
    n: u32,
    budget: u32,
    checks: Integer,
    messages: Integer,
}

fn count(v: &Value) -> Result<Integer, String> {
    if v.as_str().is_some_and(|s| s.len() > MAX_DIGITS) {
        return Err("count too long".into());
    }
    natural(v)
}
impl Model {
    fn read(d: &Value) -> Result<Self, String> {
        let m = label(&d["register"])?;
        let k = label(&d["tape"])?;
        let n = label(&d["length"])?;
        let budget = label(&d["budget"])?;
        let checks = count(&d["checks"])?;
        if m == 0 || k == 0 || m.max(k) > u64::from(u32::MAX) || n == 0 || n > MAX_LENGTH || budget > n || checks == 0 {
            return Err("unsupported alphabets, length or budgets".into());
        }
        Ok(Self {
            register: m.into(),
            alphabet: Integer::from(m) * k,
            n: n as u32,
            budget: budget as u32,
            checks,
            messages: count(&d["messages"])?,
        })
    }

    fn outputs(&self, t: u32) -> Integer {
        self.alphabet.clone().pow(self.n - t)
    }
    fn search(&self) -> u32 {
        // First t with K^(n-t) <= L, clamped to the budget.
        let (mut lo, mut hi) = (0, self.budget);
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if self.outputs(mid) <= self.checks {
                hi = mid
            } else {
                lo = mid + 1
            }
        }
        lo
    }
    fn scaled(&self, t: u32) -> Integer {
        self.register.clone().pow(t) * self.outputs(t).max(self.checks.clone())
    }
    fn ceiling(&self, x: Integer) -> Integer {
        (x + &self.checks - 1u32) / &self.checks
    }
    fn check(&self, t: u32, claim: Option<&Value>) -> Result<Value, String> {
        if t > self.budget
            || (t > 0 && self.outputs(t - 1) <= self.checks)
            || (t < self.budget && self.outputs(t) > self.checks)
        {
            return Err("invalid crossing".into());
        }
        let mut paid = t;
        if t > 0 && self.scaled(t - 1) <= self.scaled(t) {
            paid = t - 1
        }
        let lower = self.ceiling(self.scaled(paid));
        let upper = self.register.clone().pow(paid) * self.ceiling(self.outputs(paid));
        let verdict = if self.messages < lower {
            "insufficient"
        } else if self.messages >= upper {
            "sufficient"
        } else {
            "undetermined"
        };
        let proof = json!({"crossing":t,"paid":paid,"lower":lower.to_string(),"upper":upper.to_string()});
        if claim.is_some_and(|c| c != &proof) {
            return Err("invalid action cover bounds".into());
        }
        Ok(json!({"verdict":verdict,"certificate":proof}))
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys = ["task", "register", "tape", "length", "budget", "checks", "messages", "certificate"];
    let model = Model::read(d)?;
    match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys[..7])?;
            model.check(model.search(), None)
        }
        Some("verify") => {
            fields(d, &keys)?;
            let c = &d["certificate"];
            let t = u32::try_from(label(&c["crossing"])?).map_err(|_| "invalid index")?;
            model.check(t, Some(c))
        }
        _ => Err("expected search or verify".into()),
    }
}
