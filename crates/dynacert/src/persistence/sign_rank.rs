//! Fourth-moment certificates for the **sign rank**, the minimum real
//! rank of a matrix with the specified *strict* signs. This does not
//! compute the ordinary rank of the supplied table.
//!
//! Let m >= n be the dimensions, Q = ||H^T H||_F^2 and K = Q - n*m^2.
//! In isotropic position on the m side, the signed correlation S of a
//! rank-r realization satisfies mn/r <= S and
//! S^2 <= m (mn + sqrt(n(n-1)K)). The latter bound keeps the diagonal
//! exact before applying Cauchy-Schwarz. The former needs only r^2 < m,
//! automatic for a rank excluded by the test. See
//! pistes/g-complexite/MOMENT-DES-SIGNES.md for the normalization argument.
//!
//! Q counts all ordered rectangles with their product signs. A stream
//! automaton can count them in a product of four copies without expanding
//! its 2^length entries. Replay uses a backward count of negative rectangles.
//! Bounds use arbitrary-precision integers and strict comparisons only.
use super::binary::{fields, natural, Automaton};
use rug::Integer as Z;
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

type Square = [usize; 4];

struct Stream {
    machine: Automaton,
    order: Vec<u8>,
}

enum Table {
    Dense(Vec<Vec<u8>>),
    Automatic(Stream),
}

struct Bounds {
    area: Z,
    long: Z,
    short: Z,
    fourth: Z,
    // (n-1) times the squared off-diagonal Frobenius norm
    spread: Z,
}

impl Bounds {
    fn new(rows: &Z, cols: &Z, fourth: Z) -> Result<Self, String> {
        let area = Z::from(rows * cols);
        let long = rows.max(cols).clone();
        let short = rows.min(cols).clone();
        let off = &fourth - Z::from(&long * &area);
        if off < 0 || fourth > area.clone().square() {
            return Err("fourth moment outside its admissible range".into());
        }
        let spread = off * Z::from(&short - 1u32);
        Ok(Self { area, long, short, fourth, spread })
    }

    fn excludes(&self, rank: &Z) -> bool {
        let r2 = rank.clone().square();
        let gap = &self.area - Z::from(&self.long * &r2);
        gap > 0 && gap.square() * &self.short > r2.square() * &self.spread
    }

    fn search(&self) -> Z {
        // Rounding the square root in the denominator down changes the
        // squared bound by less than mn/m^2 <= 1. One correction suffices.
        let u = Z::from(&self.spread / &self.short).sqrt() + &self.long;
        let mut r = (&self.area / u).sqrt();
        if self.excludes(&r) {
            r += 1;
        }
        r
    }

    fn verify(&self, lower: &Z) -> Result<(), String> {
        if lower < &1 || lower > &self.short || !self.excludes(&Z::from(lower - 1u32)) || self.excludes(lower) {
            return Err("wrong integer rounding of the moment bound".into());
        }
        Ok(())
    }
}

impl Stream {
    // The four corners are 00,01,10,11. Row letters are shared on
    // horizontal pairs, column letters on vertical pairs.
    fn children(&self, q: Square, step: u8) -> [Square; 4] {
        let t = &self.machine.next;
        std::array::from_fn(|bits| {
            let (a, b) = (bits & 1, bits >> 1);
            let letters = if step == b'x' { [a, a, b, b] } else { [a, b, a, b] };
            std::array::from_fn(|i| t[q[i]][letters[i]])
        })
    }

    fn minus(&self, q: Square) -> bool {
        q.iter().fold(0, |acc, &i| acc ^ self.machine.labels[i]) == 1
    }

    fn forward(&self) -> Z {
        let mut now = BTreeMap::from([([self.machine.initial; 4], Z::from(1))]);
        for &step in &self.order {
            let mut next = BTreeMap::<Square, Z>::new();
            for (q, n) in now {
                for [a, b, c, d] in self.children(q, step) {
                    // Only swaps of whole rows or columns commute with the
                    // same suffix distribution. Transposition is not used.
                    let key = [a, b, c, d].min([b, a, d, c]).min([c, d, a, b]).min([d, c, b, a]);
                    *next.entry(key).or_default() += &n;
                }
            }
            now = next;
        }
        now.into_iter().fold(Z::new(), |s, (q, n)| if self.minus(q) { s - n } else { s + n })
    }

    fn replay(&self) -> Z {
        // Reachability sets contain no multiplicities. Use all labelled
        // states here, independent of the forward symmetry quotient.
        let root = [self.machine.initial; 4];
        let mut now = BTreeSet::from([root]);
        let mut layers = Vec::with_capacity(self.order.len());
        for &step in &self.order {
            let next = now.iter().flat_map(|&q| self.children(q, step)).collect();
            layers.push(now);
            now = next;
        }
        let mut cost: BTreeMap<_, _> = now.into_iter().map(|q| (q, Z::from(self.minus(q) as u8))).collect();
        for (states, &step) in layers.into_iter().zip(&self.order).rev() {
            cost = states
                .into_iter()
                .map(|q| {
                    let v = self.children(q, step).into_iter().fold(Z::new(), |s, to| s + &cost[&to]);
                    (q, v)
                })
                .collect();
        }
        cost.remove(&root).expect("reachable root")
    }
}

impl Table {
    fn read(d: &Value) -> Result<(Self, Z, Z), String> {
        match (d.get("rows"), d.get("automaton")) {
            (Some(rows), None) => {
                fields(d, &["rows", "certificate"])?;
                let rows = rows.as_array().filter(|v| !v.is_empty()).ok_or("expected nonempty sign table")?;
                let mut dense: Vec<Vec<u8>> = Vec::with_capacity(rows.len());
                for row in rows {
                    let line = row.as_str().ok_or("expected a sign string")?.as_bytes();
                    if line.is_empty()
                        || line.iter().any(|b| !matches!(b, b'+' | b'-'))
                        || dense.first().is_some_and(|r| r.len() != line.len())
                    {
                        return Err("expected a rectangular table with entries + or -".into());
                    }
                    dense.push(line.to_vec());
                }
                let (m, n) = (dense.len(), dense[0].len());
                // Keep the smaller dimension as the outside pair loop.
                if m > n {
                    dense = (0..n).map(|j| dense.iter().map(|r| r[j]).collect()).collect();
                }
                Ok((Self::Dense(dense), m.into(), n.into()))
            }
            (None, Some(a)) => {
                fields(d, &["automaton", "order", "certificate"])?;
                let machine = Automaton::read(a)?;
                if machine.labels.iter().any(|&v| v > 1) {
                    return Err("expected final sign labels 0 or 1".into());
                }
                let order = d["order"].as_str().ok_or("expected a reading order")?.as_bytes().to_vec();
                if order.iter().any(|c| !matches!(c, b'x' | b'y')) {
                    return Err("expected x for a row bit or y for a column bit".into());
                }
                let rows = order.iter().filter(|&&c| c == b'x').count();
                let cols = order.len() - rows;
                Ok((Self::Automatic(Stream { machine, order }), Z::from(1) << rows, Z::from(1) << cols))
            }
            _ => Err("expected exactly one of rows or automaton".into()),
        }
    }

    fn fourth(&self) -> Z {
        match self {
            Self::Automatic(a) => a.forward(),
            Self::Dense(t) => {
                let mut q = Z::from(t[0].len()).square() * t.len();
                for (i, u) in t.iter().enumerate() {
                    for v in &t[..i] {
                        let j = u.iter().zip(v).filter(|(a, b)| a != b).count();
                        q += (Z::from(u.len()) - Z::from(j) * 2u32).square() * 2u32;
                    }
                }
                q
            }
        }
    }

    fn negative(&self) -> Z {
        match self {
            Self::Automatic(a) => a.replay(),
            Self::Dense(t) => {
                let mut result = Z::new();
                for (i, u) in t.iter().enumerate() {
                    for v in &t[..i] {
                        let same = u.iter().zip(v).filter(|(a, b)| a == b).count();
                        // A negative rectangle uses one agreement and
                        // one disagreement. Order both coordinate pairs.
                        result += Z::from(same) * (u.len() - same) * 4u32;
                    }
                }
                result
            }
        }
    }
}

/// A returned lower bound is certified. Zero negative rectangles is
/// equivalent to sign rank one. No exact rank is claimed in general.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let (table, m, n) = Table::read(d)?;
    let total = Z::from(&m * &n).square();
    let (bounds, lower, negative) = if let Some(cert) = d.get("certificate") {
        fields(cert, &["negative_rectangles", "lower"])?;
        let negative = natural(&cert["negative_rectangles"])?;
        let lower = natural(&cert["lower"])?;
        if negative > total || negative != table.negative() {
            return Err("negative rectangle count mismatch".into());
        }
        let bounds = Bounds::new(&m, &n, total - Z::from(&negative * 2u32))?;
        (bounds, lower, negative)
    } else {
        let bounds = Bounds::new(&m, &n, table.fourth())?;
        let lower = bounds.search();
        let negative = (total - &bounds.fourth) / 2u32;
        (bounds, lower, negative)
    };
    bounds.verify(&lower)?;
    Ok(json!({
        "verdict":"proved",
        "dimensions":[m.to_string(),n.to_string()],
        "fourth_moment":bounds.fourth.to_string(),
        "sign_rank_lower":lower.to_string(),
        "rank_one":negative==0,
        "certificate":{"negative_rectangles":negative.to_string(),"lower":lower.to_string()}
    }))
}
