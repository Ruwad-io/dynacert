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
//!
//! A profile uses rows of unsigned labels in place of predictions. It
//! averages all fixed interpretations of the labels (0, 1, abstain with
//! probabilities 1/4, 1/4, 1/2 independently for each label). A product
//! over the labels replaces enumeration of interpretations. Decisions can
//! depend on previous bits through the same machine format as for tests.
use rug::{ops::Pow, Integer};
use serde_json::{json, Value};
use std::collections::BTreeMap;

struct Machine<T> {
    outputs: Vec<T>,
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

fn read_labels(v: &Value, length: &mut Option<usize>) -> Result<Vec<u64>, String> {
    let row = v.as_array().filter(|a| !a.is_empty()).ok_or("expected nonempty profile labels")?;
    if row.len() != *length.get_or_insert(row.len()) {
        return Err("unequal forecast lengths".into());
    }
    row.iter().map(|x| x.as_u64().ok_or("expected an unsigned profile label".into())).collect()
}

fn rows<'a>(v: &'a Value, name: &str) -> Result<&'a [Value], String> {
    match v.get(name) {
        None => Ok(&[]),
        Some(arr) => arr.as_array().map(Vec::as_slice).ok_or("expected an array of forecast machines".into()),
    }
}

impl<T> Machine<T> {
    fn read<'a>(
        v: &'a Value,
        length: &mut Option<usize>,
        parse: impl Fn(&'a Value, &mut Option<usize>) -> Result<T, String>,
    ) -> Result<Self, String> {
        if !v.is_object() {
            return Ok(Self { outputs: vec![parse(v, length)?], next: vec![[0, 0]], initial: 0 });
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
        let outputs = rows.iter().map(|r| parse(r, length)).collect::<Result<Vec<_>, _>>()?;
        Ok(Self { outputs, next, initial })
    }
}

struct Rules<'a> {
    tests: Vec<Machine<&'a [u8]>>,
    profiles: Vec<Machine<Vec<u64>>>,
    padding: u32,
    priority: Vec<usize>,
    n: usize,
    levels: u32,
    initial_total: usize,
}

struct Play<'a> {
    state: Vec<usize>,
    profile_state: Vec<usize>,
    priority: &'a [usize],
    retired: Vec<bool>,
}

impl<'a> Play<'a> {
    fn start(r: &'a Rules<'_>) -> Self {
        Self {
            state: r.tests.iter().map(|t| t.initial).collect(),
            profile_state: r.profiles.iter().map(|t| t.initial).collect(),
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
    fn labels(&self, r: &Rules<'_>, step: usize) -> Vec<u64> {
        r.profiles.iter().zip(&self.profile_state).map(|(t, &s)| t.outputs[s][step]).collect()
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
        for (s, profile) in self.profile_state.iter_mut().zip(&r.profiles) {
            *s = profile.next[*s][usize::from(one)];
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

// For one label, the numerator for the two active choices and the
// combined numerator of the two equivalent silent choices.
#[derive(Clone)]
struct Label {
    active: Pair,
    silent: Integer,
}

#[derive(Clone)]
struct Mixture {
    cells: BTreeMap<u64, Label>,
    // At round i the denominator is 2^(2*n + r*i). For each used label
    // the product includes its factor, divided by four. Thus even a new
    // label's initial factor four divides the product before the last bit.
    total: Integer,
}

impl Mixture {
    fn start(padding: u32) -> Self {
        Self { cells: BTreeMap::new(), total: Integer::from(2) << padding }
    }
    fn slope(&self, label: u64) -> Integer {
        let Some(cell) = self.cells.get(&label) else { return Integer::new() };
        let diff = Integer::from(&cell.active.0 - &cell.active.1);
        if diff == 0 {
            return diff;
        }
        let factor = Integer::from(&cell.active.0 + &cell.active.1) + &cell.silent;
        // The silent term keeps every factor strictly positive.
        Integer::from(&self.total / &factor) * diff
    }
    fn update(&mut self, label: u64, r: u32, bit: i8, delta: &Integer) {
        self.total <<= r;
        if bit > 0 {
            self.total += delta;
        } else {
            self.total -= delta;
        }
        let cell = self
            .cells
            .entry(label)
            .or_insert_with(|| Label { active: Pair(Integer::from(1), Integer::from(1)), silent: Integer::from(2) });
        cell.active.update(r, bit);
        cell.silent <<= r;
    }
}

fn pair_sum(r: u32, hits: u32, errors: u32) -> Integer {
    let unit = 1i64 << r;
    let up = Integer::from(unit + 1).pow(hits) * Integer::from(unit - 1).pow(errors);
    let down = Integer::from(unit - 1).pow(hits) * Integer::from(unit + 1).pow(errors);
    up + down
}

impl<'a> Rules<'a> {
    fn standard(v: &'a Value) -> Result<Self, String> {
        fields(v, &["tests", "profiles", "priority", "certificate"])?;
        let mut length = None;
        let tests =
            rows(v, "tests")?.iter().map(|t| Machine::read(t, &mut length, read_row)).collect::<Result<Vec<_>, _>>()?;
        let profiles = rows(v, "profiles")?
            .iter()
            .map(|t| Machine::read(t, &mut length, read_labels))
            .collect::<Result<Vec<_>, _>>()?;
        let n = length.ok_or("expected a positive forecast length")?;
        let levels = (usize::BITS - (n - 1).leading_zeros()).max(1);
        // All common-denominator shifts, exponents, and signed factors fit.
        let extra = if profiles.is_empty() { 0 } else { 2 };
        if levels >= 62 || u32::try_from(n).ok().and_then(|k| k.checked_mul(levels + extra)).is_none() {
            return Err("forecast denominator exponent is too large".into());
        }
        let padding = extra * n as u32;
        let initial_total =
            (tests.len() + profiles.len()).checked_mul(2 * (levels as usize + 1)).ok_or("too many forecasters")?;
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
        Ok(Self { tests, profiles, padding, priority, n, levels, initial_total })
    }

    fn search(&self) -> String {
        let mut play = Play::start(self);
        let unit = Integer::from(1) << self.padding;
        let mut weights = vec![vec![Pair(unit.clone(), unit); self.tests.len()]; self.levels as usize + 1];
        let mut groups = vec![vec![Mixture::start(self.padding); self.profiles.len()]; self.levels as usize + 1];
        let mut word = String::with_capacity(self.n);
        for step in 0..self.n {
            let predictions = play.forecasts(self, step);
            let labels = play.labels(self, step);
            let deltas: Vec<Vec<_>> =
                groups.iter().map(|line| line.iter().zip(&labels).map(|(g, &l)| g.slope(l)).collect()).collect();
            let sign = if let Some(j) = play.take_priority(&predictions) {
                -predictions[j]
            } else {
                // Sum signed slopes at a common dyadic scale. A tie gives 0.
                let mut slope = Integer::new();
                for (pairs, group_delta) in weights.iter().zip(&deltas) {
                    slope <<= step + 1;
                    for delta in group_delta {
                        slope += delta;
                    }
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
            for (r, (line, delta)) in groups.iter_mut().zip(&deltas).enumerate() {
                for ((g, d), &l) in line.iter_mut().zip(delta).zip(&labels) {
                    g.update(l, r as u32, sign, d);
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
        let mut by_label = vec![BTreeMap::<u64, [u32; 2]>::new(); self.profiles.len()];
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
            for (counts, l) in by_label.iter_mut().zip(play.labels(self, step)) {
                counts.entry(l).or_default()[usize::from(sign < 0)] += 1;
            }
            play.advance(self, sign > 0);
        }
        let exponent = self.n as u32 * self.levels + self.padding;
        let mut sum = Integer::new();
        let mut report = Vec::new();
        for [hits, errors] in counts {
            for r in 0..=self.levels {
                sum += pair_sum(r, hits, errors) << (exponent - r * (hits + errors));
            }
            report.push(json!({"hits":hits,"errors":errors,"covered":hits+errors}));
        }
        let mut summaries = Vec::new();
        let full_limit = self.initial_total.ilog2() as usize + forced.len();
        for counts in by_label {
            let distinct = counts.len();
            let mut pure = 0;
            let mut l1 = 0;
            for &[a, b] in counts.values() {
                if a == 0 || b == 0 {
                    pure += a + b;
                }
                l1 += a.abs_diff(b);
            }
            for r in 0..=self.levels {
                let mut product = Integer::from(1);
                for &[a, b] in counts.values() {
                    product *= pair_sum(r, a, b) + (Integer::from(2) << (r * (a + b)));
                }
                let shift = exponent - r * self.n as u32 - 2 * distinct as u32;
                sum += (product << shift) * 2u32;
            }
            summaries.push(json!({"distinct":distinct,"pure_covered":pure,"imbalance_l1":l1,
                "perfect_limit":full_limit+2*distinct-1}));
        }
        let limit = (Integer::from(self.initial_total) << exponent) << forced.len();
        let verdict = if sum <= limit && violation.is_none() { "proved" } else { "false" };
        Ok(json!({"verdict":verdict,"certificate":{"word":word},"stake_exponent_max":self.levels,
            "initial_total":self.initial_total,"denominator_pow2":exponent,
            "final_numerator":sum.to_string(),"limit_numerator":limit.to_string(),
            "perfect_limit":full_limit,
            "tests":report,"profiles":summaries,"forced":forced,"first_forced_violation":violation}))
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
