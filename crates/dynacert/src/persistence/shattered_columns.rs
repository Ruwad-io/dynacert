//! Project an explicit sign table onto columns realizing every word.
//! One sweep of downward shifts gives a constructive counting bound.
//! Replay uses the original rows and does not depend on the shifts.

use super::binary::{fields, index, label, signs, tuple};
use serde_json::{json, Value};

struct Problem {
    rows: Vec<Vec<u8>>,
    target: u64,
    distinct: usize,
    splits: usize,
    lower: usize,
    upper: usize,
}

struct Proof {
    columns: Vec<usize>,
    extensions: Vec<usize>,
}

// Refine equivalence classes by one binary digit. Class numbers always
// lie below ids.len(). This same step codes processed suffixes in search.
fn refine(ids: &mut [usize], digits: impl Iterator<Item = bool>, scratch: &mut [usize]) -> usize {
    scratch.fill(usize::MAX);
    let mut count = 0;
    for (id, digit) in ids.iter_mut().zip(digits) {
        let rank = &mut scratch[2 * *id + usize::from(digit)];
        if *rank == usize::MAX {
            *rank = count;
            count += 1;
        }
        *id = *rank;
    }
    count
}

// One extra constant column. Compare columns after flipping each so
// its first entry is negative. The extra class is then discarded.
fn count_splits(rows: &[Vec<u8>]) -> usize {
    let n = rows[0].len();
    let mut ids = vec![0; n + 1];
    let mut scratch = vec![0; 2 * (n + 1)];
    let mut classes = 1;
    for row in rows.iter().skip(1) {
        let digits = row.iter().zip(&rows[0]).map(|(x, y)| x != y).chain([false]);
        classes = refine(&mut ids, digits, &mut scratch);
    }
    classes - 1
}

// Stop as soon as the partial sum covers the number of distinct rows.
// While continuing, the old coefficient is strictly below this count.
// On 32/64-bit platforms all products of two usize values fit in u128.
fn count_bound(splits: usize, distinct: usize) -> usize {
    let (mut term, mut sum) = (1u128, 1u128);
    let mut d = 0;
    while sum < distinct as u128 {
        term = term * (splits - d) as u128 / (d + 1) as u128;
        sum += term;
        d += 1;
    }
    d
}

fn pattern(row: &[u8], columns: &[usize]) -> usize {
    columns.iter().enumerate().fold(0, |v, (i, &c)| v | (usize::from(row[c] == b'+') << i))
}

impl Problem {
    fn read(value: &Value) -> Result<Self, String> {
        fields(value, &["patterns", "min_columns", "certificate"])?;
        let rows = signs(&value["patterns"])?;
        let target = label(&value["min_columns"])?;
        let splits = count_splits(&rows);
        let mut ids = vec![0; rows.len()];
        let mut scratch = vec![0; 2 * rows.len()];
        let mut distinct = 1;
        for i in 0..rows[0].len() {
            distinct = refine(&mut ids, rows.iter().map(|r| r[i] == b'+'), &mut scratch);
        }
        let lower = count_bound(splits, distinct);
        let upper = splits.min(distinct.ilog2() as usize);
        Ok(Self { rows, target, distinct, splits, lower, upper })
    }

    fn proof(&self, v: &Value) -> Result<Proof, String> {
        fields(v, &["columns", "extensions"])?;
        let c = v["columns"].as_array().ok_or("expected a column array")?;
        if c.len() < self.lower || c.len() > self.upper {
            return Err("dimension outside counting bounds".into());
        }
        let columns = c.iter().map(|j| index(j, self.rows[0].len())).collect::<Result<Vec<_>, _>>()?;
        let extensions = tuple(&v["extensions"], 1usize << columns.len())?
            .iter()
            .map(|r| index(r, self.rows.len()))
            .collect::<Result<_, _>>()?;
        Ok(Proof { columns, extensions })
    }

    fn search(&self) -> Result<Proof, String> {
        let mut sorted = (0..self.rows.len()).collect::<Vec<_>>();
        // Minus precedes plus at every split in decreasing ASCII order.
        sorted.sort_unstable_by(|&i, &j| self.rows[j].cmp(&self.rows[i]));
        sorted.dedup_by(|i, j| self.rows[*i] == self.rows[*j]);
        let h = sorted.len();
        let mut lcp = vec![0; h];
        for (i, pair) in sorted.windows(2).enumerate() {
            lcp[i + 1] = self.rows[pair[0]].iter().zip(&self.rows[pair[1]]).take_while(|(a, b)| a == b).count();
        }
        let mut suffix = vec![0; h];
        let mut scratch = vec![0; 2 * h];
        let mut owner = vec![0; h];
        let mut keep = vec![false; h];
        let mut supports = vec![Vec::<usize>::new(); h];
        for c in (0..self.rows[0].len()).rev() {
            owner.fill(0);
            let mut group = 1;
            for (i, &r) in sorted.iter().enumerate() {
                if lcp[i] < c {
                    group = i + 1;
                }
                // Every row in this group has the same unprocessed prefix.
                // Keep a plus exactly when its minus counterpart is present.
                if self.rows[r][c] == b'-' {
                    owner[suffix[i]] = group;
                    keep[i] = false;
                } else {
                    keep[i] = owner[suffix[i]] == group;
                    if keep[i] {
                        supports[i].push(c);
                    }
                }
            }
            refine(&mut suffix, keep.iter().copied(), &mut scratch);
        }
        let mut columns = supports.into_iter().max_by_key(Vec::len).ok_or("empty shift family")?;
        columns.reverse();
        if columns.len() < self.lower || columns.len() > self.upper {
            return Err("shift failed the counting bounds".into());
        }
        let mut extensions = vec![usize::MAX; 1usize << columns.len()];
        for (i, row) in self.rows.iter().enumerate() {
            let at = pattern(row, &columns);
            extensions[at] = extensions[at].min(i);
        }
        Ok(Proof { columns, extensions })
    }

    fn check(&self, p: &Proof) -> Result<Value, String> {
        let d = p.columns.len();
        if d < self.lower
            || d > self.upper
            || p.extensions.len() != 1usize << d
            || p.columns.windows(2).any(|w| w[0] >= w[1])
            || p.columns.last().is_some_and(|&j| j >= self.rows[0].len())
        {
            return Err("need an increasing set of columns within the counting bounds and all extensions".into());
        }
        for (i, &r) in p.extensions.iter().enumerate() {
            let row = self.rows.get(r).ok_or("missing extension")?;
            for (j, &col) in p.columns.iter().enumerate() {
                if (row[col] == b'+') != (i >> j & 1 == 1) {
                    return Err("row does not extend the claimed pattern".into());
                }
            }
        }
        let verdict = if self.target <= d as u64 {
            "proved"
        } else if self.target > self.upper as u64 {
            "false"
        } else {
            "not concluded"
        };
        Ok(json!({"verdict":verdict,"distinct_patterns":self.distinct,"distinct_splits":self.splits,
            "count_lower":self.lower,"count_upper":self.upper,
            "certificate":{"columns":p.columns,"extensions":p.extensions}}))
    }
}

pub fn call_json(data: &Value) -> Result<Value, String> {
    let p = Problem::read(data)?;
    let cert = match data.get("certificate") {
        Some(v) => p.proof(v)?,
        None => p.search()?,
    };
    p.check(&cert)
}
