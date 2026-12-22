//! Test a target against the two-coordinate projections of an explicit
//! Boolean relation. A missing target compatible on all pairs gives a
//! concrete triple of original rows whose coordinatewise majority is absent.
//! The Hamming distance also certifies how many arbitrary erasures still
//! leave this target outside the projected relation.

use super::binary::{fields, index, signs, tuple};
use serde_json::{json, Value};

struct Problem {
    rows: Vec<Vec<u8>>,
    target: Vec<u8>,
}

enum Proof {
    Member,
    Missing(usize, usize),
    Gap { cover: Vec<usize>, triple: [usize; 3] },
}

struct Certificate {
    nearest: usize,
    proof: Proof,
}

impl Problem {
    fn read(value: &Value) -> Result<Self, String> {
        fields(value, &["rows", "target", "certificate"])?;
        let rows = signs(&value["rows"])?;
        let target = value["target"].as_str().ok_or("expected a target sign string")?.as_bytes();
        if target.len() != rows[0].len() || target.iter().any(|b| !matches!(b, b'+' | b'-')) {
            return Err("target must contain one sign per column".into());
        }
        Ok(Self { rows, target: target.to_vec() })
    }

    fn distance(&self, r: usize) -> usize {
        self.rows[r].iter().zip(&self.target).filter(|(a, b)| a != b).count()
    }

    fn agrees(&self, r: usize, i: usize) -> bool {
        self.rows[r][i] == self.target[i]
    }

    // Each column has a bit set for each row agreeing at that site.
    // Equal masks have the same pair witnesses, even on the diagonal.
    // Search records one witness per mask pair. Replay uses only the
    // submitted rows and need not reconstruct the selected cover.
    fn missing(&self, indices: &[usize], mut record: impl FnMut(usize)) -> Option<(usize, usize)> {
        let mut unique = std::collections::BTreeMap::new();
        let mut mask = vec![0u64; indices.len().div_ceil(64)];
        for j in 0..self.target.len() {
            mask.fill(0);
            for (p, &r) in indices.iter().enumerate() {
                if self.agrees(r, j) {
                    mask[p / 64] |= 1u64 << (p % 64);
                }
            }
            if !unique.contains_key(mask.as_slice()) {
                unique.insert(mask.clone(), j);
            }
        }
        let groups: Vec<_> = unique.into_iter().collect();
        for (start, (left, i)) in groups.iter().enumerate() {
            for (right, j) in &groups[start..] {
                let found = left.iter().zip(right).enumerate().find_map(|(p, (&a, &b))| {
                    let both = a & b;
                    (both != 0).then(|| indices[64 * p + both.trailing_zeros() as usize])
                });
                match found {
                    Some(r) => record(r),
                    None => return Some(((*i).min(*j), (*i).max(*j))),
                }
            }
        }
        None
    }

    // Let S be the sites where x matches the target. Among the rows
    // matching a missed site i choose z with the fewest losses on S.
    // There is a loss j, or z would be closer than x. A third row
    // correcting i,j makes the majority keep i and strictly improve on S.
    fn missing_majority(&self, x: usize) -> Result<[usize; 3], String> {
        let cols = 0..self.target.len();
        let i = cols.clone().find(|&k| !self.agrees(x, k)).ok_or("target already present")?;
        let lost = |r: usize, k| self.agrees(x, k) && !self.agrees(r, k);
        let z = (0..self.rows.len())
            .filter(|&r| self.agrees(r, i))
            .min_by_key(|&r| cols.clone().filter(|&k| lost(r, k)).count())
            .ok_or("uncovered diagonal")?;
        let j = cols.clone().find(|&k| lost(z, k)).ok_or("better row than nearest")?;
        let t = (0..self.rows.len()).find(|&r| self.agrees(r, i) && self.agrees(r, j)).ok_or("uncovered pair")?;
        Ok([x, z, t])
    }

    fn search(&self) -> Result<Certificate, String> {
        let all: Vec<_> = (0..self.rows.len()).collect();
        let nearest = *all.iter().min_by_key(|&&r| self.distance(r)).ok_or("empty relation")?;
        let proof = if self.distance(nearest) == 0 {
            Proof::Member
        } else {
            let mut used = vec![false; all.len()];
            match self.missing(&all, |r| used[r] = true) {
                Some((i, j)) => Proof::Missing(i, j),
                None => Proof::Gap {
                    cover: all.into_iter().filter(|&r| used[r]).collect(),
                    triple: self.missing_majority(nearest)?,
                },
            }
        };
        Ok(Certificate { nearest, proof })
    }

    fn parse(&self, v: &Value) -> Result<Certificate, String> {
        let n = self.target.len();
        let m = self.rows.len();
        let nearest = index(&v["nearest"], m)?;
        let proof = if let Some(pair) = v.get("missing_pair") {
            fields(v, &["nearest", "missing_pair"])?;
            let p = tuple(pair, 2)?;
            Proof::Missing(index(&p[0], n)?, index(&p[1], n)?)
        } else if let Some(ids) = v.get("cover") {
            fields(v, &["nearest", "cover", "triple"])?;
            let ids = ids.as_array().filter(|a| !a.is_empty() && a.len() <= m).ok_or("invalid cover length")?;
            let cover = ids.iter().map(|r| index(r, m)).collect::<Result<Vec<_>, _>>()?;
            if cover.windows(2).any(|p| p[0] >= p[1]) {
                return Err("cover must be strictly increasing".into());
            }
            let t = tuple(&v["triple"], 3)?;
            Proof::Gap { cover, triple: [index(&t[0], m)?, index(&t[1], m)?, index(&t[2], m)?] }
        } else {
            fields(v, &["nearest"])?;
            Proof::Member
        };
        Ok(Certificate { nearest, proof })
    }

    fn check(&self, c: Certificate) -> Result<Value, String> {
        let nearest = c.nearest;
        let distance = self.distance(nearest);
        if distance > 0 && (0..self.rows.len()).any(|r| self.distance(r) < distance) {
            return Err("a strictly closer row exists".into());
        }
        let mut majority = None;
        let (verdict, proof) = match c.proof {
            Proof::Member => {
                if distance != 0 {
                    return Err("target is absent".into());
                }
                ("proved", json!({"nearest":nearest}))
            }
            Proof::Missing(i, j) => {
                if i > j || (0..self.rows.len()).any(|r| self.agrees(r, i) && self.agrees(r, j)) {
                    return Err("expected an ordered pair missed by all rows".into());
                }
                ("false", json!({"nearest":nearest,"missing_pair":[i,j]}))
            }
            Proof::Gap { cover, triple } => {
                if distance == 0 || self.missing(&cover, |_| {}).is_some() {
                    return Err("gap needs an absent target and a complete pair cover".into());
                }
                let [a, b, c] = triple.map(|i| self.rows[i].as_slice());
                let word: String =
                    (0..self.target.len()).map(|i| char::from(if a[i] == b[i] { a[i] } else { c[i] })).collect();
                if self.rows.iter().any(|r| r == word.as_bytes()) {
                    return Err("the triple's majority is present".into());
                }
                majority = Some(word);
                ("proved", json!({"nearest":nearest,"cover":cover,"triple":triple}))
            }
        };
        let erasures = majority.as_ref().map(|_| distance - 1);
        Ok(json!({"verdict":verdict,"certificate":proof,"distance":distance,
            "absent_majority":majority,"robust_through":erasures}))
    }
}

/// Check membership in the majority closure. A proved result with
/// positive distance witnesses nonclosure after any fewer erasures.
pub fn call_json(v: &Value) -> Result<Value, String> {
    let p = Problem::read(v)?;
    let cert = if let Some(c) = v.get("certificate") { p.parse(c)? } else { p.search()? };
    p.check(cert)
}
