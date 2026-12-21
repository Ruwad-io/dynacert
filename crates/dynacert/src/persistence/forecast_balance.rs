//! Finite online forecasts against a common binary word.
//!
//! A test is a string over 0,1,? or a machine with one such string per
//! state. The prediction uses the current state and time, before the next
//! bit. A question mark abstains. The machine reads the actual bit, even on
//! abstention. Each active priority can force one error, in the given order
//! among priorities currently predicting. All indices are zero-based.
//!
//! For each test, stake 2^-r (r from 0 to max(1,ceil(log2 n))) and sign,
//! start with weight one. Multiply by 1 +/- 2^-r on hits or misses, with
//! the signs interchanged for the opposite orientation. A proved word
//! respects the forced bits and the final total is at most the initial
//! total times two to the number of forced rounds. The checker uses only
//! replayed counts and integer powers, with no greedy search.
use rug::{ops::Pow, Integer};
use serde_json::{json, Value};

struct Test<'a> {
    outputs: Vec<&'a [u8]>,
    next: Vec<[usize; 2]>,
    initial: usize,
}

fn fields(v: &Value, allowed: &[&str]) -> Result<(), String> {
    let m = v.as_object().ok_or("expected an object for forecast_balance")?;
    if m.keys().any(|k| !allowed.contains(&k.as_str())) {
        return Err("unexpected field for forecast_balance".into());
    }
    Ok(())
}

fn index(v: &Value, n: usize) -> Result<usize, String> {
    v.as_u64().and_then(|i| usize::try_from(i).ok()).filter(|&i| i < n).ok_or("invalid forecast index".into())
}

fn read_row<'a>(v: &'a Value, length: &mut Option<usize>) -> Result<&'a [u8], String> {
    let row = v.as_str().ok_or("expected a forecast string")?.as_bytes();
    if row.is_empty() || row.iter().any(|b| !matches!(b, b'0' | b'1' | b'?')) {
        return Err("expected nonempty forecasts over 0,1,?".into());
    }
    if row.len() != *length.get_or_insert(row.len()) {
        return Err("unequal forecast lengths".into());
    }
    Ok(row)
}

impl<'a> Test<'a> {
    fn read(v: &'a Value, length: &mut Option<usize>) -> Result<Self, String> {
        if v.is_string() {
            return Ok(Self { outputs: vec![read_row(v, length)?], next: vec![[0, 0]], initial: 0 });
        }
        fields(v, &["outputs", "next", "initial"])?;
        let rows = v["outputs"].as_array().ok_or("expected outputs per state")?;
        let n = rows.len();
        let initial = index(&v["initial"], n)?;
        let transitions = v["next"].as_array().filter(|a| a.len() == n).ok_or("expected transitions per state")?;
        let mut next = Vec::with_capacity(n);
        for line in transitions {
            let pair = line.as_array().filter(|p| p.len() == 2).ok_or("expected a pair of next states")?;
            next.push([index(&pair[0], n)?, index(&pair[1], n)?]);
        }
        let outputs = rows.iter().map(|r| read_row(r, length)).collect::<Result<Vec<_>, _>>()?;
        Ok(Self { outputs, next, initial })
    }
}

struct Rules<'a> {
    tests: Vec<Test<'a>>,
    priority: Vec<usize>,
    n: usize,
    levels: u32,
    initial_total: usize,
}

struct Play<'a> {
    state: Vec<usize>,
    priority: &'a [usize],
    retired: Vec<bool>,
}

impl<'a> Play<'a> {
    fn start(r: &'a Rules<'_>) -> Self {
        Self {
            state: r.tests.iter().map(|t| t.initial).collect(),
            priority: &r.priority,
            retired: vec![false; r.tests.len()],
        }
    }
    fn forecasts(&self, r: &Rules<'_>, step: usize) -> Vec<i8> {
        r.tests
            .iter()
            .zip(&self.state)
            .map(|(t, &s)| match t.outputs[s][step] {
                b'0' => -1,
                b'1' => 1,
                _ => 0,
            })
            .collect()
    }
    fn take_priority(&mut self, values: &[i8]) -> Option<usize> {
        let &chosen = self.priority.iter().find(|&&j| !self.retired[j] && values[j] != 0)?;
        self.retired[chosen] = true;
        Some(chosen)
    }
    fn advance(&mut self, r: &Rules<'_>, one: bool) {
        for (s, test) in self.state.iter_mut().zip(&r.tests) {
            *s = test.next[*s][usize::from(one)];
        }
    }
}

// For stake 2^-r both entries are numerators over 2^(r * step).
#[derive(Clone)]
struct Pair(Integer, Integer);

impl Pair {
    fn update(&mut self, r: u32, agreement: i8) {
        let unit = 1i64 << r;
        self.0 *= unit + i64::from(agreement);
        self.1 *= unit - i64::from(agreement);
    }
}

impl<'a> Rules<'a> {
    fn standard(v: &'a Value) -> Result<Self, String> {
        fields(v, &["tests", "priority", "certificate"])?;
        let rows = v["tests"].as_array().filter(|a| !a.is_empty()).ok_or("expected at least one forecast test")?;
        let mut length = None;
        let tests = rows.iter().map(|t| Test::read(t, &mut length)).collect::<Result<Vec<_>, _>>()?;
        let n = length.ok_or("expected a positive forecast length")?;
        let levels = (usize::BITS - (n - 1).leading_zeros()).max(1);
        // All common-denominator shifts, exponents, and signed factors fit.
        if levels >= 62 || u32::try_from(n).ok().and_then(|k| k.checked_mul(levels)).is_none() {
            return Err("forecast denominator exponent is too large".into());
        }
        let initial_total = tests.len().checked_mul(2 * (levels as usize + 1)).ok_or("too many forecasters")?;
        let mut priority = Vec::new();
        if let Some(p) = v.get("priority") {
            let mut seen = vec![false; tests.len()];
            for entry in p.as_array().ok_or("expected a priority list")? {
                let i = index(entry, tests.len())?;
                if seen[i] {
                    return Err("duplicate priority".into());
                }
                seen[i] = true;
                priority.push(i);
            }
        }
        Ok(Self { tests, priority, n, levels, initial_total })
    }

    fn search(&self) -> String {
        let mut play = Play::start(self);
        let mut weights =
            vec![vec![Pair(Integer::from(1), Integer::from(1)); self.tests.len()]; self.levels as usize + 1];
        let mut word = String::with_capacity(self.n);
        for step in 0..self.n {
            let predictions = play.forecasts(self, step);
            let sign = if let Some(j) = play.take_priority(&predictions) {
                -predictions[j]
            } else {
                // Sum signed slopes at a common dyadic scale. A tie gives 0.
                let mut slope = Integer::new();
                for pairs in &weights {
                    slope <<= step + 1;
                    for (Pair(up, down), &p) in pairs.iter().zip(&predictions) {
                        match p {
                            1 => {
                                slope += up;
                                slope -= down;
                            }
                            -1 => {
                                slope += down;
                                slope -= up;
                            }
                            _ => {}
                        }
                    }
                }
                if slope < 0 {
                    1
                } else {
                    -1
                }
            };
            for (r, pairs) in weights.iter_mut().enumerate() {
                for (pair, &p) in pairs.iter_mut().zip(&predictions) {
                    pair.update(r as u32, p * sign);
                }
            }
            word.push(if sign > 0 { '1' } else { '0' });
            play.advance(self, sign > 0);
        }
        word
    }

    fn judge(&self, word: &str) -> Result<Value, String> {
        if word.len() != self.n || word.bytes().any(|b| !matches!(b, b'0' | b'1')) {
            return Err("expected a binary forecast certificate of the common length".into());
        }
        let mut play = Play::start(self);
        let mut counts = vec![[0u32, 0]; self.tests.len()];
        let mut forced = Vec::new();
        let mut violation = None;
        for (step, bit) in word.bytes().enumerate() {
            let predictions = play.forecasts(self, step);
            let sign = if bit == b'1' { 1 } else { -1 };
            if let Some(j) = play.take_priority(&predictions) {
                forced.push(json!({"step":step,"test":j}));
                if predictions[j] == sign && violation.is_none() {
                    violation = Some(step);
                }
            }
            for (count, &p) in counts.iter_mut().zip(&predictions) {
                if p != 0 {
                    count[usize::from(p != sign)] += 1;
                }
            }
            play.advance(self, sign > 0);
        }
        let exponent = self.n as u32 * self.levels;
        let mut sum = Integer::new();
        let mut report = Vec::new();
        for [hits, errors] in counts {
            for r in 0..=self.levels {
                let unit = 1i64 << r;
                let up = Integer::from(unit + 1).pow(hits) * Integer::from(unit - 1).pow(errors);
                let down = Integer::from(unit - 1).pow(hits) * Integer::from(unit + 1).pow(errors);
                sum += (up + down) << (exponent - r * (hits + errors));
            }
            report.push(json!({"hits":hits,"errors":errors,"covered":hits+errors}));
        }
        let limit = (Integer::from(self.initial_total) << exponent) << forced.len();
        let verdict = if sum <= limit && violation.is_none() { "proved" } else { "false" };
        Ok(json!({"verdict":verdict,"certificate":{"word":word},"stake_exponent_max":self.levels,
            "initial_total":self.initial_total,"denominator_pow2":exponent,
            "final_numerator":sum.to_string(),"limit_numerator":limit.to_string(),
            "perfect_limit":self.initial_total.ilog2() as usize+forced.len(),
            "tests":report,"forced":forced,"first_forced_violation":violation}))
    }
}

/// Search for a word when no certificate is supplied. A false verdict
/// objects only to that particular word. Replay does not require the
/// submitted word to minimize any intermediate or final weight.
pub fn call_json(v: &Value) -> Result<Value, String> {
    let r = Rules::standard(v)?;
    if let Some(cert) = v.get("certificate") {
        fields(cert, &["word"])?;
        r.judge(cert["word"].as_str().ok_or("expected a forecast word")?)
    } else {
        r.judge(&r.search())
    }
}
