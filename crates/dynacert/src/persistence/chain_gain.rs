//! Minimum number of diagonal increments making a symmetric tridiagonal matrix PSD.
//! See CHAIN_GAIN.md. Search and certificate replay use exact Schur pivots.
use super::binary::{fields, tuple};
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};

struct Chain {
    diagonal: Vec<Q>,
    links: Vec<Q>,
    gain: Q,
}

fn coefficient(v: &Value) -> Result<Q, String> {
    if let Some(s) = v.as_str() {
        let digits = |x: &str| !x.is_empty() && x.bytes().all(|b| b.is_ascii_digit());
        let (num, den) = s.split_once('/').unwrap_or((s, "1"));
        if s.len() > 160
            || !digits(num.strip_prefix('-').unwrap_or(num))
            || !digits(den)
            || den.bytes().all(|b| b == b'0')
        {
            return Err("invalid rational".into());
        }
    }
    q(v)
}

impl Chain {
    fn read(v: &Value) -> Result<Self, String> {
        let d = v["diagonal"].as_array().filter(|d| (1..=256).contains(&d.len())).ok_or("invalid chain length")?;
        let diagonal = d.iter().map(coefficient).collect::<Result<Vec<_>, _>>()?;
        let links = tuple(&v["links_squared"], d.len() - 1)?.iter().map(coefficient).collect::<Result<Vec<_>, _>>()?;
        let gain = coefficient(&v["gain"])?;
        if gain < 0 || links.iter().any(|b| b < &0) {
            return Err("negative gain or squared link".into());
        }
        Ok(Self { diagonal, links, gain })
    }

    // A zero pivot is legal precisely at the end of a connected component.
    fn pivot(&self, i: usize, previous: &Q, add: bool) -> Option<Q> {
        let mut p = self.diagonal[i].clone();
        if add {
            p += &self.gain;
        }
        if i > 0 && self.links[i - 1] != 0 {
            if previous <= &0 {
                return None;
            }
            p -= self.links[i - 1].clone() / previous;
        }
        (p > 0 || (p == 0 && self.links.get(i).is_none_or(|b| b == &0))).then_some(p)
    }

    fn failure(&self, selected: impl Fn(usize) -> bool) -> Option<usize> {
        let mut p = Q::new();
        for i in 0..self.diagonal.len() {
            match self.pivot(i, &p, selected(i)) {
                Some(x) => p = x,
                None => return Some(i),
            }
        }
        None
    }

    fn propose(&self) -> Value {
        if let Some(i) = self.failure(|_| true) {
            return json!({"blocked_at":i});
        }
        let mut prev = vec![Some(Q::new())];
        let mut rows = Vec::new();
        for i in 0..self.diagonal.len() {
            let mut next = vec![None; i + 2];
            let mut row = vec![b'.'; i + 2];
            for (j, p) in prev.iter().enumerate() {
                if let Some(p) = p {
                    for add in [false, true] {
                        let k = j + usize::from(add);
                        let x = self.pivot(i, p, add);
                        if x > next[k] {
                            row[k] = if add { b'1' } else { b'0' };
                            next[k] = x;
                        }
                    }
                }
            }
            rows.push(String::from_utf8(row).expect("ASCII choices"));
            prev = next;
        }
        let mut k = prev.iter().position(Option::is_some).expect("all increments feasible");
        let mut selected = Vec::new();
        for (i, row) in rows.iter().enumerate().rev() {
            if row.as_bytes()[k] == b'1' {
                selected.push(i);
                k -= 1;
            }
        }
        selected.reverse();
        json!({"selected":selected,"choices":rows})
    }

    fn judge(&self, c: &Value) -> Result<Value, String> {
        if let Some(index) = c.get("blocked_at") {
            fields(c, &["blocked_at"])?;
            let i = self.failure(|_| true).ok_or("all increments feasible")?;
            if index.as_u64() != Some(i as u64) {
                return Err("wrong obstruction".into());
            }
            return Ok(json!({"verdict":"impossible","certificate":c}));
        }
        fields(c, &["selected", "choices"])?;
        let n = self.diagonal.len();
        let indices = c["selected"].as_array().filter(|s| s.len() <= n).ok_or("invalid selection")?;
        let mut selected = vec![false; n];
        let mut start = 0;
        for index in indices {
            let j = index
                .as_u64()
                .and_then(|x| usize::try_from(x).ok())
                .filter(|&j| (start..n).contains(&j))
                .ok_or("indices must increase and be in range")?;
            selected[j] = true;
            start = j + 1;
        }
        if self.failure(|i| selected[i]).is_some() {
            return Err("selection is not positive semidefinite".into());
        }
        // Each declared representative must be reachable and dominate BOTH
        // incoming transitions. The checker never constructs an optimizing path.
        let mut prev = vec![Some(Q::new())];
        for (i, row) in tuple(&c["choices"], n)?.iter().enumerate() {
            let bytes = row.as_str().filter(|s| s.len() == i + 2).ok_or("wrong choice row length")?.as_bytes();
            let mut next = Vec::with_capacity(i + 2);
            for (j, &symbol) in bytes.iter().enumerate() {
                let from = |k| prev.get(k).and_then(Option::as_ref);
                let a = from(j).and_then(|p| self.pivot(i, p, false));
                let b = j.checked_sub(1).and_then(from).and_then(|p| self.pivot(i, p, true));
                next.push(match symbol {
                    b'.' if a.is_none() && b.is_none() => None,
                    b'0' if a.is_some() && a >= b => a,
                    b'1' if b.is_some() && b >= a => b,
                    _ => return Err("choice absent or not dominant".into()),
                });
            }
            prev = next;
        }
        let count = indices.len();
        if prev[..count].iter().any(Option::is_some) || prev[count].is_none() {
            return Err("selection is not minimal".into());
        }
        Ok(json!({"verdict":"optimal","minimum":count,"certificate":c}))
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys = ["task", "diagonal", "links_squared", "gain", "certificate"];
    match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys[..4])?;
            let model = Chain::read(d)?;
            model.judge(&model.propose())
        }
        Some("verify") => {
            fields(d, &keys)?;
            Chain::read(d)?.judge(&d["certificate"])
        }
        _ => Err("expected search or verify".into()),
    }
}
