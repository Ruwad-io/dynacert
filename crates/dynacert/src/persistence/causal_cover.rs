//! Exact public transcript and private probe minima for two causally observed streams.
use super::binary::{fields, label, natural};
use rug::{ops::Pow, Integer};
use serde_json::{json, Value};

// All path counts are at most m^n, below 2^65536. The certificate
// is logarithmic in the probe search range apart from these integers.
const MAX_LENGTH: u64 = 2048;
const MAX_DIGITS: usize = 20000;

struct Model {
    p: u32,
    double_letters: u32,
    m: u32,
    n: u32,
    holds: u32,
    probes: u32,
    s: u32,
    messages: Integer,
}

impl Model {
    fn read(d: &Value) -> Result<Self, String> {
        let p = label(&d["single_tags"])?;
        let q = label(&d["double_tags"])?;
        let m = label(&d["hold_alphabet"])?;
        let n = label(&d["length"])?;
        let holds = label(&d["holds"])?;
        let probes = label(&d["probes"])?;
        let s = label(&d["check_bits"])?;
        if n == 0
            || n > MAX_LENGTH
            || holds > n
            || probes > n
            || s > 32 * n
            || p == 0
            || q == 0
            || m > u64::from(u32::MAX)
            || p > m
            || q > (m - p) / 2
            || d["messages"].as_str().is_some_and(|v| v.len() > MAX_DIGITS)
        {
            return Err("unsupported alphabets, horizon or budgets".into());
        }
        Ok(Self {
            p: p as u32,
            double_letters: (2 * q) as u32,
            m: m as u32,
            n: n as u32,
            holds: holds as u32,
            probes: probes as u32,
            s: s as u32,
            messages: natural(&d["messages"])?,
        })
    }
    fn words(&self, n: u32) -> Integer {
        Integer::from(self.p + self.double_letters).pow(n)
    }
    fn bins(&self, count: Integer) -> Integer {
        ((count - 1u32) >> self.s) + 1u32
    }
    // Count paths by the first time the u-th double tag is reached.
    // Successive binomial summands have exact rational ratios.
    fn paths(&self, u: u32) -> Integer {
        let n = self.n;
        if u == 0 {
            return Integer::from(self.m).pow(n);
        }
        if u >= n {
            return self.words(n);
        }
        let mut term = Integer::from(self.p).pow(n);
        let mut total = term.clone();
        for h in 1..u {
            term *= n - h + 1;
            term *= self.double_letters;
            term /= u64::from(h) * u64::from(self.p);
            total += &term;
        }
        term = Integer::from(self.double_letters).pow(u) * Integer::from(self.m).pow(n - u);
        total += &term;
        for j in u..n {
            term *= j;
            term *= self.p;
            term /= u64::from(j + 1 - u) * u64::from(self.m);
            total += &term;
        }
        total
    }
    fn feasible(&self, probes: u32) -> bool {
        let u = self.s + probes;
        u + self.holds >= self.n && self.bins(self.paths(u)) <= self.messages
    }
    fn minimum(&self) -> Option<u32> {
        if self.bins(self.words(self.n)) > self.messages {
            return None;
        }
        let (mut lo, mut hi) = (0, self.n.saturating_sub(self.s));
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if self.feasible(mid) {
                hi = mid
            } else {
                lo = mid + 1
            }
        }
        Some(lo)
    }
    fn check(&self, minimum: Option<u32>, claim: Option<&Value>) -> Result<Value, String> {
        let full = self.bins(self.words(self.n));
        match minimum {
            Some(a) if a > self.n || !self.feasible(a) || (a > 0 && self.feasible(a - 1)) => {
                return Err("invalid minimum probes".into())
            }
            None if full <= self.messages => return Err("missing probe threshold".into()),
            _ => {}
        }
        let u = self.s + self.probes;
        let t = self.n.min(u);
        let holds = self.n - t;
        let mut proof = json!({"full":full.to_string(),"minimum_probes":minimum,"minimum_holds":holds,
            "causal":null,"fixed":null});
        let verdict = if self.holds < holds {
            "impossible"
        } else {
            let causal = self.bins(self.paths(u));
            let fixed = Integer::from(self.m).pow(holds) * self.bins(self.words(t));
            proof["causal"] = json!(causal.to_string());
            proof["fixed"] = json!(fixed.to_string());
            if causal <= self.messages {
                "sufficient"
            } else {
                "insufficient"
            }
        };
        if claim.is_some_and(|c| c != &proof) {
            return Err("invalid transcript certificate".into());
        }
        Ok(json!({"verdict":verdict,"certificate":proof}))
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys = [
        "task",
        "single_tags",
        "double_tags",
        "hold_alphabet",
        "length",
        "holds",
        "probes",
        "check_bits",
        "messages",
        "certificate",
    ];
    let model = Model::read(d)?;
    match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys[..9])?;
            model.check(model.minimum(), None)
        }
        Some("verify") => {
            fields(d, &keys)?;
            let c = &d["certificate"];
            let min = if c["minimum_probes"].is_null() {
                None
            } else {
                Some(u32::try_from(label(&c["minimum_probes"])?).map_err(|_| "invalid probe count")?)
            };
            model.check(min, Some(c))
        }
        _ => Err("expected search or verify".into()),
    }
}
