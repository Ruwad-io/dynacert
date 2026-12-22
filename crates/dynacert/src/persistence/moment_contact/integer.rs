//! Exact integer counts for a prescribed mass. The real optimum can
//! certify impossibility, but zero real defect need not be attainable
//! at this mass. Replay uses only GMP integers and rationals.

use super::{fields, matrix, q, strings, tuple, Geometry, Integer, Problem, Q};
use crate::persistence::binary::{index, natural};
use serde_json::{json, Value};

struct Task {
    real: Problem,
    total: Integer,
    support_bound: u64,
}

enum Proof {
    Counts(Vec<(usize, Integer)>),
    Positive(Vec<Q>),
    Residue(Vec<Q>, Integer),
}

fn positive(v: &Value) -> Result<Integer, String> {
    let a = natural(v)?;
    if a == 0 {
        return Err("positive integer required".into());
    }
    Ok(a)
}

impl Task {
    fn read(d: &Value) -> Result<Self, String> {
        fields(d, &["vectors", "total", "certificate"])?;
        let total = positive(&d["total"])?;
        let table = matrix(&d["vectors"])?;
        if table.iter().flatten().any(|x| x.denom() != &1) {
            return Err("integer moments require integral entries".into());
        }
        let rows = table.len();
        let cols = table[0].len();
        // Orient each coordinate so that shifting the minimum to
        // zero costs the smaller offset. The mass has its own channel.
        let mut support_bound = u64::from(total.significant_bits());
        for j in 0..cols {
            let mut up = Integer::new();
            let mut down = Integer::new();
            for row in &table {
                let x = row[j].numer();
                if x > &up {
                    up = x.clone();
                }
                if x < &down {
                    down = x.clone();
                }
            }
            let target = up.min(-down) * &total;
            support_bound = support_bound
                .checked_add(u64::from(target.significant_bits()))
                .ok_or("integer support bound is too large")?;
        }
        let real = Problem { data: Geometry::Rows(table), rows, cols };
        Ok(Self { real, total, support_bound })
    }

    fn proof(&self, v: &Value) -> Result<Proof, String> {
        if let Some(raw) = v.get("counts") {
            fields(v, &["counts"])?;
            let pairs = raw
                .as_array()
                .filter(|a| !a.is_empty() && a.len() <= self.real.rows)
                .ok_or("need nonempty sparse counts")?;
            let mut out = Vec::with_capacity(pairs.len());
            for pair in pairs {
                let t = tuple(pair, 2)?;
                out.push((index(&t[0], self.real.rows)?, positive(&t[1])?));
            }
            return Ok(Proof::Counts(out));
        }
        fields(v, &["weights", "modulus"])?;
        let w = tuple(&v["weights"], self.real.cols)?.iter().map(q).collect::<Result<Vec<_>, _>>()?;
        Ok(match v.get("modulus") {
            Some(m) => Proof::Residue(w, positive(m)?),
            None => Proof::Positive(w),
        })
    }

    // Only propose a coordinate congruence, an already certified real
    // separator or a real optimizer that scales to exact integer counts.
    // No rounding of the latter is allowed.
    fn search(&self) -> Option<Proof> {
        if let Geometry::Rows(table) = &self.real.data {
            if let Some(i) = table.iter().position(|r| r.iter().all(|x| x == &0)) {
                return Some(Proof::Counts(vec![(i, self.total.clone())]));
            }
            for j in 0..self.real.cols {
                let base = table[0][j].numer();
                let mut m = Integer::new();
                for row in table.iter().skip(1) {
                    m.gcd_mut(&Integer::from(row[j].numer() - base));
                    if m == 1 {
                        break;
                    }
                }
                if m > 1 && !Integer::from(&self.total * base).is_divisible(&m) {
                    let mut w = vec![Q::new(); self.real.cols];
                    w[j] = 1.into();
                    return Some(Proof::Residue(w, m));
                }
            }
        }
        let (cert, exact) = self.real.discover()?;
        if exact.defect > 0 {
            return Some(Proof::Positive(cert.a));
        }
        let mut out = Vec::new();
        for (i, p) in cert.p.into_iter().enumerate() {
            if p == 0 {
                continue;
            }
            let n = p * &self.total;
            if n.denom() != &1 {
                return None;
            }
            out.push((i, n.numer().clone()));
        }
        Some(Proof::Counts(out))
    }

    fn check(&self, p: &Proof) -> Result<Value, String> {
        let mut report = json!({"total":self.total.to_string(),"support_bound":self.support_bound});
        match p {
            Proof::Counts(counts) => {
                let mut sum = Integer::new();
                let mut moments = vec![Integer::new(); self.real.cols];
                let mut prev = None;
                let mut pairs = Vec::with_capacity(counts.len());
                for (i, count) in counts {
                    if *i >= self.real.rows || prev.is_some_and(|j| *i <= j) || count <= &0 {
                        return Err("counts need increasing distinct indices and positive integers".into());
                    }
                    prev = Some(*i);
                    sum += count;
                    if sum > self.total {
                        return Err("mass exceeds prescribed total".into());
                    }
                    for (j, m) in moments.iter_mut().enumerate() {
                        *m += self.real.coefficient(*i, j).numer() * count;
                    }
                    pairs.push(json!([i, count.to_string()]));
                }
                if sum != self.total || moments.iter().any(|v| v != &0) {
                    return Err("wrong mass or nonzero integer moment".into());
                }
                report["verdict"] = json!("proved");
                report["outcome"] = json!("integer_contact");
                report["support"] = json!(counts.len());
                report["within_bound"] = json!((counts.len() as u64) <= self.support_bound);
                report["certificate"] = json!({"counts":pairs});
            }
            Proof::Positive(w) => {
                if w.len() != self.real.cols || (0..self.real.rows).any(|i| self.real.dot(i, w) <= 0) {
                    return Err("a strict separator is required".into());
                }
                report["verdict"] = json!("false");
                report["outcome"] = json!("separated");
                report["certificate"] = json!({"weights":strings(w)});
            }
            Proof::Residue(w, m) => {
                if w.len() != self.real.cols || m <= &1 || w.iter().any(|x| x.denom() != &1) {
                    return Err("congruence requires integer weights and modulus above one".into());
                }
                let base = self.real.dot(0, w);
                if Integer::from(base.numer() * &self.total).is_divisible(m)
                    || (1..self.real.rows)
                        .any(|i| !Integer::from(self.real.dot(i, w).numer() - base.numer()).is_divisible(m))
                {
                    return Err("congruence does not obstruct the total".into());
                }
                report["verdict"] = json!("false");
                report["outcome"] = json!("congruence");
                report["certificate"] = json!({"weights":strings(w),"modulus":m.to_string()});
            }
        }
        Ok(report)
    }
}

pub(super) fn call_json(d: &Value) -> Result<Value, String> {
    let p = Task::read(d)?;
    let cert = match d.get("certificate") {
        Some(v) => p.proof(v)?,
        None => match p.search() {
            Some(c) => c,
            None => {
                return Ok(json!({"verdict":"not_concluded","total":p.total.to_string(),
                                   "support_bound":p.support_bound}))
            }
        },
    };
    p.check(&cert)
}
