//! Strict votes on a hit table, or a uniform sample of difficult columns.
//! The search exchanges one column at a time using exact exponential
//! weights, then builds a vote by a second potential. A sample alone
//! generally cannot disprove the existence of a short vote.
//! Replay needs neither the exchange sequence nor the order of the vote.

use super::binary::{fields, index, label, signs, tuple};
use rug::Integer;
use serde_json::{json, Value};

struct Problem {
    hit: Vec<Vec<u8>>,
    n: usize,
    r: usize,
    k: usize,
    limit: usize,
}

enum Proof {
    Vote(Vec<usize>),
    Sample(Vec<usize>),
}

impl Proof {
    fn value(&self) -> Value {
        match self {
            Self::Vote(rows) => json!({"vote": rows}),
            Self::Sample(sample) => json!({"sample": sample}),
        }
    }
}

impl Problem {
    fn read(value: &Value) -> Result<Self, String> {
        fields(value, &["hits", "sample_size", "inverse_margin", "certificate"])?;
        let hit = signs(&value["hits"])?;
        let n = hit[0].len();
        let r = usize::try_from(label(&value["sample_size"])?).map_err(|_| "sample size out of range")?;
        let k = usize::try_from(label(&value["inverse_margin"])?).map_err(|_| "inverse margin out of range")?;
        if r == 0 || r > n || k < 4 {
            return Err("need 1 <= sample_size <= columns and inverse_margin >= 4".into());
        }
        // (1 - 1/(2k^2))^(2k^2) < 1/2. One group per binary digit
        // of n brings the total error potential strictly below one.
        let bits = (usize::BITS - n.leading_zeros()) as usize;
        let limit =
            k.checked_mul(k).and_then(|v| v.checked_mul(2 * bits)).ok_or("vote length bound exceeds index range")?;
        Ok(Self { hit, n, r, k, limit })
    }

    fn proof(&self, v: &Value) -> Result<Proof, String> {
        if let Some(rows) = v.get("vote") {
            fields(v, &["vote"])?;
            let rows = rows
                .as_array()
                .filter(|s| !s.is_empty() && s.len() <= self.limit)
                .ok_or("vote outside length bound")?;
            Ok(Proof::Vote(rows.iter().map(|j| index(j, self.hit.len())).collect::<Result<_, _>>()?))
        } else {
            fields(v, &["sample"])?;
            let mut seen = vec![false; self.n];
            let mut sample = Vec::with_capacity(self.r);
            for j in tuple(&v["sample"], self.r)? {
                let x = index(j, self.n)?;
                if seen[x] {
                    return Err("duplicate sample column".into());
                }
                seen[x] = true;
                sample.push(x);
            }
            Ok(Proof::Sample(sample))
        }
    }

    fn weights(&self, sample: &[usize]) -> Vec<Integer> {
        self.hit
            .iter()
            .map(|row| {
                let mut w = Integer::from(1);
                for &x in sample {
                    w *= self.k + usize::from(row[x] == b'+');
                }
                w
            })
            .collect()
    }

    fn columns(&self, weights: &[Integer]) -> (Integer, Vec<Integer>) {
        let mut total = Integer::new();
        let mut score = vec![Integer::new(); self.n];
        for (row, w) in self.hit.iter().zip(weights) {
            total += w;
            for (s, sign) in score.iter_mut().zip(row) {
                if *sign == b'+' {
                    *s += w;
                }
            }
        }
        (total, score)
    }

    // Only the complement of the sample and one selected column need
    // strict majorities. Multiplying all updated weights by k(k+1)
    // avoids rational arithmetic without changing the best row.
    fn vote(&self, inside: &[bool], x: usize) -> Result<Proof, String> {
        let mut weights = inside
            .iter()
            .enumerate()
            .map(|(i, &in_set)| Integer::from(usize::from(!in_set || i == x)))
            .collect::<Vec<_>>();
        let mut correct = vec![0usize; self.n];
        let mut rows = Vec::new();
        for _ in 0..self.limit {
            let mut best = Integer::new();
            let mut h = 0;
            for (i, row) in self.hit.iter().enumerate() {
                let mut hits = Integer::new();
                for (s, w) in row.iter().zip(&weights) {
                    if *s == b'+' {
                        hits += w;
                    }
                }
                if hits > best {
                    h = i;
                    best = hits;
                }
            }
            rows.push(h);
            for (j, w) in weights.iter_mut().enumerate() {
                let good = self.hit[h][j] == b'+';
                correct[j] += usize::from(good);
                let base = self.k + usize::from(!good);
                *w *= base * base;
            }
            if correct.iter().filter(|&&c| c <= rows.len() / 2).count() < self.r {
                return Ok(Proof::Vote(rows));
            }
        }
        Err("vote potential did not reach its bound".into())
    }

    fn search(&self) -> Result<Proof, String> {
        if let Some(h) = self.hit.iter().position(|row| row.iter().filter(|&&s| s == b'-').count() < self.r) {
            return Ok(Proof::Vote(vec![h]));
        }
        let mut inside = (0..self.n).map(|i| i < self.r).collect::<Vec<_>>();
        let mut weights = self.weights(&(0..self.r).collect::<Vec<_>>());
        loop {
            let (total, score) = self.columns(&weights);
            let x = (0..self.n).filter(|&i| inside[i]).max_by_key(|&i| &score[i]).ok_or("empty sample")?;
            if Integer::from(&score[x] * (2 * self.k)) < Integer::from(&total * (self.k + 3)) {
                return Ok(Proof::Sample((0..self.n).filter(|&i| inside[i]).collect()));
            }
            let outside = (0..self.n).filter(|&i| !inside[i]).min_by_key(|&i| &score[i]);
            let Some(y) = outside else {
                return self.vote(&inside, x);
            };
            if Integer::from(&score[y] * (2 * self.k)) >= Integer::from(&total * (self.k + 1)) {
                return self.vote(&inside, x);
            }
            // Replacing x by y strictly decreases total weight. Every
            // division below removes an existing factor of the weight.
            inside[x] = false;
            inside[y] = true;
            for (row, w) in self.hit.iter().zip(&mut weights) {
                if row[x] != row[y] {
                    *w /= self.k + usize::from(row[x] == b'+');
                    *w *= self.k + usize::from(row[y] == b'+');
                }
            }
        }
    }

    fn check(&self, proof: &Proof) -> Result<Value, String> {
        match proof {
            Proof::Vote(rows) => {
                let mut errors = Vec::new();
                for j in 0..self.n {
                    let count = rows.iter().filter(|&&h| self.hit[h][j] == b'+').count();
                    if count <= rows.len() / 2 {
                        errors.push(j);
                    }
                }
                if errors.len() >= self.r {
                    return Err("too many errors or ties in the proposed vote".into());
                }
                Ok(json!({"verdict":"proved","max_votes":self.limit,"errors":errors,"certificate":proof.value()}))
            }
            Proof::Sample(sample) => {
                // Check the weighted condition on all sample columns. The
                // recorded single-row bound uses unweighted counts only.
                let weights = self.weights(sample);
                let (total, score) = self.columns(&weights);
                let cap = total * (self.k + 3);
                for &x in sample {
                    if Integer::from(&score[x] * (2 * self.k)) >= cap {
                        return Err("sample lacks the required strict weighted bound".into());
                    }
                }
                let hits: Vec<_> =
                    self.hit.iter().map(|row| sample.iter().filter(|&&x| row[x] == b'+').count()).collect();
                let max_hits = hits.iter().copied().max().ok_or("no rows")?;
                let all =
                    self.hit.iter().map(|row| row.iter().filter(|&&v| v == b'+').count()).max().ok_or("no rows")?;
                let uncovered = score.iter().filter(|w| w.is_zero()).count();
                // A strict vote on n-r+1 columns needs more than half
                // that many hits per row on average.
                let needed = self.n - self.r + 1;
                let impossible = uncovered >= self.r || all <= needed / 2;
                Ok(json!({
                    "verdict":if impossible {"false"} else {"not concluded"}, "max_votes":self.limit,
                    "row_hits":hits,"sample_max_hits":max_hits,"all_max_hits":all,"uncovered":uncovered,
                    "certificate":proof.value()
                }))
            }
        }
    }
}

pub fn call_json(data: &Value) -> Result<Value, String> {
    let p = Problem::read(data)?;
    let proof = match data.get("certificate") {
        Some(cert) => p.proof(cert)?,
        None => p.search()?,
    };
    p.check(&proof)
}
