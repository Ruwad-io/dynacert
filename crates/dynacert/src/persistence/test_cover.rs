//! Small covers of finite events by a list of points.
//!
//! The input is either a hit matrix (with positive column weights), or
//! truth tables each depending on just a few coordinates of a binary
//! word. In the latter case the point space itself is never enumerated.
//! The proof is a cover within a bound derived from the minimum hit
//! probability, or an empty row. Replay does not need the greedy path.

use super::binary::{fields, index, label, natural, signs, tuple};
use rug::{Integer, Rational};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

struct Event {
    // Strictly increasing indices into the compressed coordinate list.
    positions: Vec<usize>,
    table: Vec<u8>,
}

struct Local {
    labels: Vec<u64>,
    events: Vec<Event>,
    incidence: Vec<Vec<usize>>,
}

enum Space {
    Matrix { hits: Vec<Vec<u8>>, weights: Vec<Integer> },
    Cube(Local),
}

enum Point {
    Column(usize),
    Word(Vec<u8>),
}

enum Certificate {
    Empty(usize),
    Cover(Vec<Point>),
}

struct Problem {
    space: Space,
    minimum: Rational,
    bound: Option<usize>,
}

fn count_plus(xs: &[u8]) -> usize {
    xs.iter().filter(|&&c| c == b'+').count()
}

impl Local {
    fn read(value: &Value) -> Result<Self, String> {
        let list = value.as_array().filter(|s| !s.is_empty()).ok_or("expected nonempty events")?;
        let mut keys = BTreeSet::new();
        let mut raw = Vec::new();
        for row in list {
            fields(row, &["positions", "table"])?;
            let pos = row["positions"]
                .as_array()
                .ok_or("expected a list of position labels")?
                .iter()
                .map(label)
                .collect::<Result<Vec<_>, _>>()?;
            if pos.windows(2).any(|p| p[0] >= p[1]) {
                return Err("positions must be strictly increasing".into());
            }
            let table = row["table"].as_str().ok_or("expected a sign table")?.as_bytes();
            if !table.len().is_power_of_two()
                || table.len().ilog2() as usize != pos.len()
                || table.iter().any(|c| !matches!(c, b'+' | b'-'))
            {
                return Err("expected exactly 2^arity signs + or -".into());
            }
            keys.extend(pos.iter().copied());
            raw.push((pos, table.to_vec()));
        }
        let labels: Vec<u64> = keys.into_iter().collect();
        let ids: BTreeMap<_, _> = labels.iter().copied().enumerate().map(|(i, k)| (k, i)).collect();
        let mut incidence = vec![vec![]; labels.len()];
        let mut events = Vec::with_capacity(raw.len());
        for (i, (pos, table)) in raw.into_iter().enumerate() {
            let positions: Vec<usize> = pos.iter().map(|k| ids[k]).collect();
            for &j in &positions {
                incidence[j].push(i);
            }
            events.push(Event { positions, table });
        }
        Ok(Self { labels, events, incidence })
    }

    fn choose(&self, active: &[bool]) -> Point {
        // After fixing a prefix, the still-possible local patterns
        // form an interval in each truth table. Each half is equally
        // likely. Ignore terms common to both conditional expectations.
        let mut intervals: Vec<_> = self.events.iter().map(|row| row.table.as_slice()).collect();
        let mut word = Vec::with_capacity(self.labels.len());
        for incident in &self.incidence {
            let mut gap = Rational::new();
            for &i in incident {
                if active[i] {
                    let rem = intervals[i];
                    let (zero, one) = rem.split_at(rem.len() / 2);
                    let difference = Integer::from(count_plus(one)) - count_plus(zero);
                    gap += Rational::from((difference, zero.len()));
                }
            }
            let one = gap > 0;
            word.push(if one { b'1' } else { b'0' });
            for &i in incident {
                let t = intervals[i];
                let (l, r) = t.split_at(t.len() / 2);
                intervals[i] = if one { r } else { l };
            }
        }
        Point::Word(word)
    }
}

impl Space {
    fn read(v: &Value) -> Result<Self, String> {
        if let Some(events) = v.get("events") {
            fields(v, &["events", "certificate"])?;
            return Ok(Self::Cube(Local::read(events)?));
        }
        fields(v, &["hits", "weights", "certificate"])?;
        let hits = signs(&v["hits"])?;
        let n = hits[0].len();
        let weights = if let Some(ws) = v.get("weights") {
            let w = tuple(ws, n)?.iter().map(natural).collect::<Result<Vec<_>, _>>()?;
            if w.iter().any(|x| x == &0) {
                return Err("column weights must be positive".into());
            }
            w
        } else {
            vec![Integer::from(1); n]
        };
        Ok(Self::Matrix { hits, weights })
    }

    fn rows(&self) -> usize {
        match self {
            Self::Matrix { hits, .. } => hits.len(),
            Self::Cube(c) => c.events.len(),
        }
    }

    fn empty(&self, i: usize) -> bool {
        match self {
            Self::Matrix { hits, .. } => !hits[i].contains(&b'+'),
            Self::Cube(c) => !c.events[i].table.contains(&b'+'),
        }
    }

    fn minimum(&self) -> Rational {
        match self {
            Self::Matrix { hits, weights } => {
                let total: Integer = weights.iter().sum();
                let least = hits
                    .iter()
                    .map(|row| row.iter().zip(weights).filter_map(|(&a, w)| (a == b'+').then_some(w)).sum::<Integer>())
                    .min()
                    .expect("nonempty matrix");
                Rational::from((least, total))
            }
            Self::Cube(c) => c
                .events
                .iter()
                .map(|row| Rational::from((count_plus(&row.table), row.table.len())))
                .min()
                .expect("nonempty events"),
        }
    }

    fn choose(&self, active: &[bool]) -> Point {
        match self {
            Self::Matrix { hits, weights } => {
                let mut counts = vec![0usize; weights.len()];
                for (used, row) in active.iter().zip(hits) {
                    if *used {
                        for (count, &a) in counts.iter_mut().zip(row) {
                            *count += usize::from(a == b'+');
                        }
                    }
                }
                // The first maximum is at least the weighted mean.
                let mut best = 0;
                for j in 1..counts.len() {
                    if counts[j] > counts[best] {
                        best = j;
                    }
                }
                Point::Column(best)
            }
            Self::Cube(c) => c.choose(active),
        }
    }

    fn hit(&self, i: usize, p: &Point) -> bool {
        match (self, p) {
            (Self::Matrix { hits, .. }, Point::Column(j)) => hits[i][*j] == b'+',
            (Self::Cube(c), Point::Word(word)) => {
                let row = &c.events[i];
                let k = row.positions.iter().fold(0, |k, &j| 2 * k + usize::from(word[j] == b'1'));
                row.table[k] == b'+'
            }
            _ => false,
        }
    }
}

impl Problem {
    fn read(v: &Value) -> Result<Self, String> {
        let space = Space::read(v)?;
        let minimum = space.minimum();
        let bound = if minimum == 0 {
            None
        } else {
            let mut m = space.rows();
            let mut steps = 0;
            let miss = Integer::from(minimum.denom() - minimum.numer());
            while m > 0 {
                // In [0,m), since the minimum is strictly positive.
                m = (Integer::from(&miss * m) / minimum.denom()).to_usize().ok_or("cover size overflow")?;
                steps += 1;
            }
            Some(steps)
        };
        Ok(Self { space, minimum, bound })
    }

    fn search(&self) -> Result<Certificate, String> {
        let n = self.space.rows();
        let Some(limit) = self.bound else {
            let i = (0..n).find(|&i| self.space.empty(i)).ok_or("missing empty row")?;
            return Ok(Certificate::Empty(i));
        };
        let mut active = vec![true; n];
        let mut chosen = Vec::new();
        while active.contains(&true) {
            if chosen.len() >= limit {
                return Err("cover did not meet the contraction bound".into());
            }
            let p = self.space.choose(&active);
            for (i, live) in active.iter_mut().enumerate() {
                if *live && self.space.hit(i, &p) {
                    *live = false;
                }
            }
            chosen.push(p);
        }
        Ok(Certificate::Cover(chosen))
    }

    fn parse(&self, v: &Value) -> Result<Certificate, String> {
        if let Some(e) = v.get("empty_row") {
            fields(v, &["empty_row"])?;
            return Ok(Certificate::Empty(index(e, self.space.rows())?));
        }
        let bound = self.bound.ok_or("no cover of an empty row")?;
        let key = match self.space {
            Space::Matrix { .. } => "columns",
            Space::Cube(_) => "words",
        };
        fields(v, &[key])?;
        let list = v[key].as_array().filter(|l| !l.is_empty() && l.len() <= bound).ok_or("invalid cover length")?;
        let mut chosen = Vec::with_capacity(list.len());
        for p in list {
            chosen.push(match &self.space {
                Space::Matrix { weights, .. } => Point::Column(index(p, weights.len())?),
                Space::Cube(c) => {
                    let s = p.as_str().ok_or("expected a binary word")?.as_bytes();
                    if s.len() != c.labels.len() || s.iter().any(|a| !matches!(a, b'0' | b'1')) {
                        return Err("binary word does not match the coordinate list".into());
                    }
                    Point::Word(s.to_vec())
                }
            });
        }
        Ok(Certificate::Cover(chosen))
    }

    fn check(&self, cert: Certificate) -> Result<Value, String> {
        let labels = match &self.space {
            Space::Cube(c) => Some(&c.labels),
            Space::Matrix { .. } => None,
        };
        let (verdict, proof, remaining) = match cert {
            Certificate::Empty(i) => {
                if !self.space.empty(i) {
                    return Err("designated row is not empty".into());
                }
                ("false", json!({"empty_row": i}), vec![])
            }
            Certificate::Cover(chosen) => {
                if chosen.is_empty() || chosen.len() > self.bound.ok_or("empty row")? {
                    return Err("cover outside the size bound".into());
                }
                let mut left = vec![0usize; chosen.len()];
                // Check each original event until its first hit.
                for i in 0..self.space.rows() {
                    let first = chosen.iter().position(|p| self.space.hit(i, p)).ok_or("uncovered row")?;
                    left[first] += 1;
                }
                let mut count = self.space.rows();
                for hits in &mut left {
                    count -= *hits;
                    *hits = count;
                }
                let proof = match self.space {
                    Space::Matrix { .. } => json!({"columns": chosen.iter().map(Point::value).collect::<Vec<_>>()}),
                    Space::Cube(_) => json!({"words": chosen.iter().map(Point::value).collect::<Vec<_>>()}),
                };
                ("proved", proof, left)
            }
        };
        Ok(json!({"verdict": verdict, "certificate": proof, "positions": labels,
            "min_hit": self.minimum.to_string(), "bound": self.bound, "remaining": remaining}))
    }
}

impl Point {
    fn value(&self) -> Value {
        match self {
            Self::Column(j) => json!(j),
            Self::Word(s) => json!(std::str::from_utf8(s).expect("ASCII bits")),
        }
    }
}

/// Find or replay a cover in the given explicit or local event space.
pub fn call_json(v: &Value) -> Result<Value, String> {
    let problem = Problem::read(v)?;
    let cert = if let Some(proof) = v.get("certificate") { problem.parse(proof)? } else { problem.search()? };
    problem.check(cert)
}
