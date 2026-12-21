//! Average distinguishability of parity answers about one index.
//!
//! There are 2^d indices i = t * 2^k + p. For a uniform seed u of d-1
//! bits the answer is p XOR M(u)t, with M(u)[j,l] = u[j+l]. Each test
//! is its Boolean truth table at offset u * 2^k + y. The signed difference
//! is the probability of acceptance with this answer minus the probability
//! with an independent uniform k-bit y. No claims are made about the
//! viability of the selected index in any external problem.
use rug::Integer;
use serde_json::{json, Value};

struct Rules<'a> {
    k: usize,
    answers: usize,
    tails: usize,
    seeds: usize,
    area: usize,
    tests: Vec<&'a [u8]>,
}

fn fields(v: &Value, allowed: &[&str]) -> Result<(), String> {
    let m = v.as_object().ok_or("expected an object for profile_parity")?;
    if m.keys().any(|k| !allowed.contains(&k.as_str())) {
        return Err("unexpected field for profile_parity".into());
    }
    Ok(())
}

fn integer(v: &Value) -> Result<usize, String> {
    v.as_u64().and_then(|v| usize::try_from(v).ok()).ok_or_else(|| "expected a nonnegative index or width".into())
}

// Unnormalized transform, binary coordinates numbered from the low bit.
fn walsh(data: &mut [i128]) {
    let mut width = 1;
    while width < data.len() {
        for pair in data.chunks_exact_mut(2 * width) {
            let (left, right) = pair.split_at_mut(width);
            for (a, b) in left.iter_mut().zip(right) {
                (*a, *b) = (*a + *b, *a - *b);
            }
        }
        width *= 2;
    }
}

// The seed frequency of the character y -> (-1)^<a,y> applied to M(u)t.
fn frequency(mut a: usize, t: usize) -> usize {
    let mut f = 0;
    while a != 0 {
        f ^= t << a.trailing_zeros();
        a &= a - 1;
    }
    f
}

impl<'a> Rules<'a> {
    fn standard(d: &'a Value) -> Result<Self, String> {
        fields(d, &["index_bits", "answer_bits", "tests", "certificate"])?;
        let bits = integer(&d["index_bits"])?;
        let k = integer(&d["answer_bits"])?;
        if k == 0 || k > bits || bits >= usize::BITS as usize {
            return Err("expected 1 <= answer_bits <= index_bits below the machine word size".into());
        }
        let answers = 1usize << k;
        let tails = 1usize << (bits - k);
        let seeds = 1usize << (bits - 1);
        // All transform entries have magnitude <= area. The second
        // transform is bounded by area * answers <= area^2. The layout
        // limit also rules out impossible scratch vectors.
        let area = answers
            .checked_mul(seeds)
            .filter(|&n| n <= isize::MAX as usize / std::mem::size_of::<i128>())
            .ok_or("parity table exceeds the address space")?;
        let mut tests = Vec::new();
        for table in d["tests"].as_array().ok_or("expected a list of parity test tables")? {
            let bytes = table.as_str().ok_or("expected a binary test string")?.as_bytes();
            if bytes.len() != area || !bytes.iter().all(|&b| b == b'0' || b == b'1') {
                return Err("wrong parity table length or nonbinary character".into());
            }
            tests.push(bytes);
        }
        if tests.is_empty() {
            return Err("at least one Boolean test is required".into());
        }
        Ok(Self { k, answers, tails, seeds, area, tests })
    }

    // At frequency a over offsets p, the transform of the counts
    // equals the full table transform at (frequency(a,t),a). Setting
    // the constant term to zero centers the counts. The second
    // unnormalized transform scales them by the number of answers.
    fn differences(&self, table: &[u8], mut consume: impl FnMut(usize, i128)) {
        let mut data: Vec<_> = table.iter().map(|b| i128::from(*b - b'0')).collect();
        walsh(&mut data);
        let mut row = vec![0; self.answers];
        for t in 0..self.tails {
            row[0] = 0;
            for (a, value) in row.iter_mut().enumerate().skip(1) {
                *value = data[frequency(a, t) * self.answers + a];
            }
            walsh(&mut row);
            for (p, &value) in row.iter().enumerate() {
                consume(t * self.answers + p, value);
            }
        }
    }

    fn search(&self) -> usize {
        let mut scores = vec![Integer::new(); self.tails * self.answers];
        for &table in &self.tests {
            self.differences(table, |i, z| scores[i] += Integer::from(z).square());
        }
        scores.iter().enumerate().min_by_key(|(_, v)| *v).expect("positive population").0
    }

    // A separate direct evaluation of M(u)t, without the transform.
    fn answer(&self, i: usize, u: usize) -> usize {
        let mut y = i % self.answers;
        let t = i / self.answers;
        for j in 0..self.k {
            y ^= ((((u >> j) & t).count_ones() & 1) as usize) << j;
        }
        y
    }

    fn direct(&self, i: usize, table: &[u8]) -> (usize, usize, i128) {
        let total = table.iter().filter(|&&b| b == b'1').count();
        let hits = (0..self.seeds).filter(|&u| table[u * self.answers + self.answer(i, u)] == b'1').count();
        (total, hits, (hits * self.answers) as i128 - total as i128)
    }

    fn judge(&self, i: usize) -> Result<Value, String> {
        if i >= self.tails * self.answers {
            return Err("parity certificate index outside the population".into());
        }
        let mut score = Integer::new();
        let mut differences = Vec::new();
        for &table in &self.tests {
            let (total, hits, z) = self.direct(i, table);
            score += Integer::from(z).square();
            differences.push(json!({"total":total,"hits":hits,"numerator":z.to_string()}));
        }
        let left = score.clone() * self.tails * 4u32;
        let right = Integer::from(self.area).square() * self.tests.len();
        let verdict = if left <= right { "proved" } else { "false" };
        Ok(json!({"verdict":verdict,"certificate":{"index":i},"offset":i%self.answers,
            "tail":i/self.answers,"seeds":self.seeds,"answers":self.answers,
            "differences":differences,"denominator":self.area,"squared_sum_numerator":score.to_string(),
            "left":left.to_string(),"right":right.to_string()}))
    }
}

/// Check 4 * 2^(d-k) * sum(difference^2) <= number of tests.
/// With no certificate, select a minimizer. A false verdict refutes
/// the bound for the supplied index only. Replay never uses the search.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let r = Rules::standard(d)?;
    let i = if let Some(cert) = d.get("certificate") {
        fields(cert, &["index"])?;
        integer(&cert["index"])?
    } else {
        r.search()
    };
    r.judge(i)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_small_table_matches_the_direct_counts() {
        for (d, k) in [(1, 1), (2, 1), (2, 2), (3, 1), (3, 2), (4, 1)] {
            let size = 1 << (d + k - 1);
            let data = json!({"index_bits":d,"answer_bits":k,"tests":["0".repeat(size)]});
            let r = Rules::standard(&data).unwrap();
            for value in 0..1usize << size {
                let table: Vec<_> = (0..size).map(|i| b'0' + ((value >> i) & 1) as u8).collect();
                let mut sum = 0i128;
                let mut indices = 0;
                r.differences(&table, |i, z| {
                    assert_eq!(i, indices);
                    assert_eq!(z, r.direct(i, &table).2);
                    sum += z * z;
                    indices += 1;
                });
                assert_eq!(indices, 1 << d);
                assert!(4 * sum <= (r.answers * size * size) as i128);
            }
        }
    }

    #[test]
    fn nonzero_tail_differences_are_balanced() {
        for d in 1..=8 {
            for k in 1..=d {
                let data = json!({"index_bits":d,"answer_bits":k,"tests":["0".repeat(1<<(d+k-1))]});
                let r = Rules::standard(&data).unwrap();
                for t in 1..r.tails {
                    let mut histogram = vec![0; r.answers];
                    for u in 0..r.seeds {
                        histogram[r.answer(t * r.answers, u)] += 1;
                    }
                    assert!(histogram.iter().all(|&count| count == r.seeds / r.answers));
                }
            }
        }
    }
}
