//! Optimal partitions of a finite trace into consecutive nonempty blocks.
//! Each block has a fixed price. Each forward dependency costs its weight
//! once if the two endpoints lie in different blocks, even across many cuts.
//! A partition gives an upper bound and a prefix potential gives a lower
//! bound. Replay checks these independently of the search's predecessors.

use super::binary::{fields, tuple};
use serde_json::{json, Value};

struct Rules {
    unit: u64,
}

impl Rules {
    fn standard() -> Self {
        // With no explicit prices count blocks and dependencies.
        Self { unit: 1 }
    }
}

struct Problem {
    // At destination v each entry gives the source u < v and weight.
    incoming: Vec<Vec<(usize, u64)>>,
    outgoing: Vec<u64>,
    limit: usize,
    block_cost: u64,
    budget: u64,
}

#[derive(Debug)]
struct Proof {
    cuts: Vec<usize>,
    potential: Vec<u64>,
}

fn number(value: &Value) -> Result<u64, String> {
    value.as_u64().ok_or("expected an unsigned 64-bit integer".into())
}

fn position(value: &Value) -> Result<usize, String> {
    usize::try_from(number(value)?).map_err(|_| "position out of range".into())
}

impl Problem {
    fn read(value: &Value) -> Result<Self, String> {
        fields(value, &["incoming", "block_limit", "block_cost", "budget", "certificate"])?;
        let rows = value["incoming"].as_array().ok_or("expected one incoming list per step")?;
        let limit = position(&value["block_limit"])?;
        if limit == 0 {
            return Err("block_limit must be positive".into());
        }
        let rules = Rules::standard();
        let budget = number(&value["budget"])?;
        let block_cost = value.get("block_cost").map(number).transpose()?.unwrap_or(rules.unit);
        // All genuine prefix prices fit in u64. For an arbitrary potential
        // from the caller, comparisons use u128 to avoid any overflow.
        let mut room = u64::MAX - block_cost.checked_mul(rows.len() as u64).ok_or("block cost overflow")?;
        let mut outgoing = vec![0u64; rows.len()];
        let mut incoming = Vec::with_capacity(rows.len());
        for (v, row) in rows.iter().enumerate() {
            let entries = row.as_array().ok_or("expected a list of sources")?;
            let mut list = Vec::with_capacity(entries.len());
            for edge in entries {
                let (u, w) = if edge.is_array() {
                    let pair = tuple(edge, 2)?;
                    (position(&pair[0])?, number(&pair[1])?)
                } else {
                    (position(edge)?, rules.unit)
                };
                if u >= v || w == 0 {
                    return Err("each dependency needs an earlier source and a positive weight".into());
                }
                room = room.checked_sub(w).ok_or("total cost overflow")?;
                outgoing[u] += w;
                list.push((u, w));
            }
            incoming.push(list);
        }
        Ok(Self { incoming, outgoing, limit, block_cost, budget })
    }

    fn read_proof(&self, cert: &Value) -> Result<Proof, String> {
        fields(cert, &["cuts", "potential"])?;
        let cuts = cert["cuts"].as_array().ok_or("missing cuts")?.iter().map(position).collect::<Result<_, _>>()?;
        let potential =
            tuple(&cert["potential"], self.incoming.len() + 1)?.iter().map(number).collect::<Result<_, _>>()?;
        Ok(Proof { cuts, potential })
    }

    // At b the active edges have u < b <= v. A last block [a,b)
    // pays all such edges with source >= a. A step handled by a returns
    // either a new distance (search) or the supplied lower bound (replay).
    fn sweep(&self, mut step: impl FnMut(usize, u128, usize) -> Result<u64, String>) -> Result<(), String> {
        let n = self.incoming.len();
        let mut tree = SuffixTree::new(n);
        let mut prev = 0;
        for b in 1..=n {
            for &(u, w) in &self.incoming[b - 1] {
                tree.expire(u, w);
            }
            tree.set(b - 1, Summary::leaf(b - 1, prev, self.outgoing[b - 1]));
            let (best, a) = tree.best_from(b.saturating_sub(self.limit));
            prev = step(b, best + self.block_cost as u128, a)?;
        }
        Ok(())
    }

    fn search(&self) -> Result<Proof, String> {
        let n = self.incoming.len();
        let mut potential = vec![0; n + 1];
        let mut parent = vec![0; n + 1];
        self.sweep(|b, cost, a| {
            parent[b] = a;
            potential[b] = u64::try_from(cost).map_err(|_| "prefix cost overflow")?;
            Ok(potential[b])
        })?;
        let mut b = n;
        let mut cuts = vec![n];
        while b != 0 {
            b = parent[b];
            cuts.push(b);
        }
        cuts.reverse();
        Ok(Proof { cuts, potential })
    }

    fn check(&self, proof: &Proof) -> Result<u64, String> {
        let n = self.incoming.len();
        if proof.cuts.first() != Some(&0) || proof.cuts.last() != Some(&n) {
            return Err("cuts must run from zero to the trace length".into());
        }
        // Count incoming edges from preceding blocks. This upper bound
        // does not use either the potential or the outgoing sweep.
        let mut price = 0u64;
        for pair in proof.cuts.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            if a >= b || b > n || b - a > self.limit {
                return Err("cuts must give legal nonempty blocks".into());
            }
            price += self.block_cost;
            for inputs in &self.incoming[a..b] {
                for &(u, w) in inputs {
                    if u < a {
                        price += w;
                    }
                }
            }
        }
        if proof.potential.first() != Some(&0) || proof.potential.get(n) != Some(&price) {
            return Err("potential must start at zero and end at the price of the partition".into());
        }
        self.sweep(|b, upper, _| {
            if proof.potential[b] as u128 > upper {
                return Err(format!("invalid potential at boundary {b}"));
            }
            Ok(proof.potential[b])
        })?;
        Ok(price)
    }

    // Average over all offsets of a periodic partition. A dependency
    // u -> v is cut in exactly min(limit, v-u) of the offsets.
    fn average_floor(&self) -> u64 {
        let n = self.incoming.len();
        if n == 0 {
            return 0;
        }
        let m = self.limit as u128;
        let mut sum = (m + (n - 1) as u128) * self.block_cost as u128;
        for (v, row) in self.incoming.iter().enumerate() {
            for &(u, w) in row {
                sum += (v - u).min(self.limit) as u128 * w as u128;
            }
        }
        // Every offset is a legal partition with price at most u64::MAX.
        (sum / m) as u64
    }
}

// For a range of candidate starts, store the active weight and the least
// potential plus active suffix weight, breaking ties by the earliest start.
// Concatenating ranges adds the entire right weight to left candidates.
#[derive(Clone, Copy, Default)]
struct Summary {
    weight: u64,
    best: Option<(u128, usize)>,
}

impl Summary {
    fn leaf(a: usize, p: u64, weight: u64) -> Self {
        Self { weight, best: Some((p as u128 + weight as u128, a)) }
    }

    fn then(self, right: Self) -> Self {
        let left = self.best.map(|(price, a)| (price + right.weight as u128, a));
        let best = match (left, right.best) {
            (Some(l), Some(r)) => Some(l.min(r)),
            (l, r) => l.or(r),
        };
        Self { weight: self.weight + right.weight, best }
    }
}

struct SuffixTree {
    base: usize,
    nodes: Vec<Summary>,
}

impl SuffixTree {
    fn new(n: usize) -> Self {
        let base = n.next_power_of_two();
        Self { base, nodes: vec![Summary::default(); 2 * base] }
    }

    fn set(&mut self, a: usize, value: Summary) {
        let mut j = self.base + a;
        self.nodes[j] = value;
        while j > 1 {
            j /= 2;
            self.nodes[j] = self.nodes[2 * j].then(self.nodes[2 * j + 1]);
        }
    }

    fn expire(&mut self, u: usize, w: u64) {
        let mut leaf = self.nodes[self.base + u];
        leaf.weight -= w;
        leaf.best = leaf.best.map(|(v, a)| (v - w as u128, a));
        self.set(u, leaf);
    }

    fn best_from(&self, a: usize) -> (u128, usize) {
        let mut j = self.base + a;
        let mut interval = self.nodes[j];
        while j > 1 {
            if j % 2 == 0 {
                interval = interval.then(self.nodes[j + 1]);
            }
            j /= 2;
        }
        interval.best.expect("the last inserted start is always available")
    }
}

pub fn call_json(data: &Value) -> Result<Value, String> {
    let problem = Problem::read(data)?;
    let proof = match data.get("certificate") {
        Some(cert) => problem.read_proof(cert)?,
        None => problem.search()?,
    };
    let price = problem.check(&proof)?;
    let average = problem.average_floor();
    if price > average {
        return Err("partition cost exceeds the average upper bound".into());
    }
    Ok(json!({
        "verdict": if price <= problem.budget { "proved" } else { "false" },
        "minimum": price,
        "blocks": proof.cuts.len()-1,
        "crossing_cost": price - (proof.cuts.len()-1) as u64 * problem.block_cost,
        "periodic_average_floor": average,
        "certificate": {"cuts":proof.cuts,"potential":proof.potential}
    }))
}
