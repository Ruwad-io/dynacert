//! A finite-state clock with a fixed number of markers per row.
//!
//! A normal step moves the last marker in the first run one cell to the
//! right. If a nonempty prefix of the run remains away from the origin,
//! reset steps shift that prefix left, one cell at a time. Consecutive rows
//! can be checked by a finite automaton. No traversal of the clock is needed
//! to select or to verify a row with a given remaining duration (inclusive).
//! Widths, positions and times are arbitrary-precision unsigned integers.
use super::binary::fields;
use crate::arith::binom_wide as choose;
use rug::Integer as Z;
use serde_json::{json, Value};

struct Row {
    positions: Vec<Z>,
    reset: bool,
}

fn natural(v: &Value) -> Result<Z, String> {
    if let Some(n) = v.as_u64() {
        return Ok(n.into());
    }
    if let Some(s) = v.as_str() {
        if !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit()) {
            return s.parse().map_err(|_| "invalid decimal integer".into());
        }
    }
    Err("expected a nonnegative decimal integer".into())
}

// For m >= 2 the row count increases strictly up to floor(m/2)
// and is nonincreasing thereafter. A single column has just one row.
fn peak(m: &Z) -> Z {
    if m == &1 {
        Z::from(1)
    } else {
        m.clone() >> 1
    }
}

fn duration(m: &Z, r: u32) -> Z {
    choose(m, r) + choose(&(m.clone() - 1), r) - m + r
}

// Contribution of the i-th marker (zero based) at position p >= i.
fn term(i: u32, p: &Z) -> Z {
    if i == 0 {
        return p.clone();
    }
    choose(p, i + 1) + choose(&(p.clone() - 1), i + 1)
}

impl Row {
    fn read(value: &Value, m: &Z) -> Result<Self, String> {
        fields(value, &["positions", "reset"])?;
        let reset = value["reset"].as_bool().ok_or("expected a reset flag")?;
        let list = value["positions"].as_array().ok_or("expected a position array")?;
        if list.is_empty() || u32::try_from(list.len()).is_err() {
            return Err("expected a positive u32 marker count".into());
        }
        let mut positions = Vec::with_capacity(list.len());
        for value in list {
            let p = natural(value)?;
            if &p >= m || positions.last().is_some_and(|last| last >= &p) {
                return Err("positions must be strictly increasing inside the row".into());
            }
            positions.push(p);
        }
        let row = Self { positions, reset };
        if reset && (row.positions[0] == 0 || row.first_run() == row.positions.len()) {
            return Err("a reset needs a movable first run and a later marker".into());
        }
        Ok(row)
    }

    fn as_json(&self) -> Value {
        json!({"reset":self.reset,"positions":self.positions.iter().map(Z::to_string).collect::<Vec<_>>()})
    }

    fn first_run(&self) -> usize {
        self.positions.windows(2).take_while(|w| w[1] == w[0].clone() + 1).count() + 1
    }

    // For a reset, rank its destination and subtract the remaining shifts.
    // The destination's leading block contributes zero.
    fn rank(&self) -> Z {
        let skip = if self.reset { self.first_run() } else { 0 };
        let sum: Z = self.positions.iter().enumerate().skip(skip).map(|(i, p)| term(i as u32, p)).sum();
        if self.reset {
            sum - &self.positions[0]
        } else {
            sum
        }
    }

    fn step(&mut self, m: &Z) -> bool {
        let j = self.first_run();
        if self.reset {
            for p in &mut self.positions[..j] {
                *p -= 1;
            }
            self.reset = self.positions[0] > 0;
        } else {
            if self.positions[j - 1].clone() + 1 >= *m {
                return false;
            }
            self.positions[j - 1] += 1;
            self.reset = j > 1 && self.positions[0] > 0;
        }
        true
    }
}

// Seek the greatest normal rank <= target, from the highest marker down.
// Earlier markers can always be packed at the origin with contribution zero.
fn select(m: &Z, r: u32, mut target: Z) -> Result<Row, String> {
    let mut positions = Vec::new();
    let mut upper = m.clone();
    for i in (0..r).rev() {
        let mut lower = Z::from(i);
        while lower.clone() + 1 < upper {
            let mid: Z = (lower.clone() + &upper) >> 1;
            if term(i, &mid) <= target {
                lower = mid;
            } else {
                upper = mid;
            }
        }
        target -= term(i, &lower);
        upper.clone_from(&lower);
        positions.push(lower);
    }
    positions.reverse();
    let mut row = Row { positions, reset: false };
    if target != 0 {
        if !row.step(m) || !row.reset || target > row.positions[0] {
            return Err("inconsistent clock offset".into());
        }
        let j = row.first_run();
        target -= 1;
        for p in &mut row.positions[..j] {
            *p -= &target;
        }
    }
    Ok(row)
}

fn search(m: &Z, remaining: &Z) -> Result<Value, String> {
    let peak = peak(m);
    // For r <= m/2 there are at least 2^r normal rows. Consequently
    // no useful r exceeds the binary length of the requested duration.
    let mut hi = remaining.significant_bits();
    if peak < hi {
        hi = peak.to_u32().ok_or("invalid clock peak")?;
    }
    if duration(m, hi) < *remaining {
        return Ok(json!({"peak":hi}));
    }
    let mut lo = 1;
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if duration(m, mid) < *remaining {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    Ok(select(m, lo, duration(m, lo) - remaining)?.as_json())
}

// Replay uses only the rank, the duration, and two adjacent marker counts.
fn verify(m: &Z, remaining: &Z, cert: &Value) -> Result<Value, String> {
    if let Some(k) = cert.get("peak") {
        fields(cert, &["peak"])?;
        let r = k.as_u64().and_then(|i| u32::try_from(i).ok()).ok_or("expected a peak index")?;
        if peak(m) != r || r > remaining.significant_bits() || duration(m, r) >= *remaining {
            return Err("the claimed peak does not exclude this time".into());
        }
        return Ok(json!({"verdict":"false","maximum_rows":duration(m,r).to_string(),"certificate":{"peak":r}}));
    }
    let mut row = Row::read(cert, m)?;
    let r = row.positions.len() as u32;
    if r > remaining.significant_bits() || peak(m) < r || (r > 1 && duration(m, r - 1) >= *remaining) {
        return Err("nonminimal marker count".into());
    }
    let count = duration(m, r);
    let rank = row.rank();
    if rank < 0 || rank.clone() + remaining != count {
        return Err("wrong remaining duration".into());
    }
    let certificate = row.as_json();
    let next = if row.step(m) {
        if row.rank() != rank.clone() + 1 {
            return Err("incorrect successor rank".into());
        }
        row.as_json()
    } else {
        Value::Null
    };
    if next.is_null() != (remaining == &1) {
        return Err("incorrect terminal row".into());
    }
    Ok(json!({"verdict":"proved","markers":r,"rows":count.to_string(),"rank":rank.to_string(),
        "certificate":certificate,"next":next}))
}

/// Input: columns and remaining (including the current row). Optional
/// certificate: zero-based marker positions and a reset flag, or a peak
/// marker count proving that no duration this large is available.
pub fn call_json(d: &Value) -> Result<Value, String> {
    fields(d, &["columns", "remaining", "certificate"])?;
    let m = natural(&d["columns"])?;
    let t = natural(&d["remaining"])?;
    if m < 1 || t < 1 {
        return Err("positive columns and remaining duration required".into());
    }
    match d.get("certificate") {
        Some(c) => verify(&m, &t, c),
        None => verify(&m, &t, &search(&m, &t)?),
    }
}
