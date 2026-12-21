//! Lexicographic cancellation on an implicitly described graph.
//!
//! The system is a complete DFA reading w binary addresses in parallel.
//! Its final table lists the forbidden w-bit values at those addresses.
//! An assignment is a bit at every address and must avoid every forbidden
//! pattern on every ordered tuple of addresses. A certificate describes
//! local balances indexed by binary names of the same length. Each name
//! has exactly one accepting transducer path. Each active port is paired
//! with a reciprocal port of the same priority, reading the same bits
//! and contributing the opposite integer. The first nonzero group sum
//! must be positive whenever the local pattern is allowed, and at the
//! all-zero name such a nonzero group must exist. Summing the vectors
//! gives a contradiction at the first priority used by any nonzero sum.
//!
//! The judge works at any one positive length (unary), or all positive
//! lengths. An invalid proof does not imply the existence of an assignment.
//! Its failing name can be replayed independently of the product searches.
use super::binary::{fields, index, tuple};
use crate::api::q;
use rug::Integer;
use serde_json::{json, Value};
use std::cmp::Ordering;
use std::collections::BTreeSet;

mod replay;

struct System {
    first: usize,
    step: Vec<Vec<usize>>,
    forbidden: Vec<Vec<u8>>,
    width: usize,
}

struct Pair {
    probes: [Vec<usize>; 2],
    weights: Vec<Integer>,
}

struct Edge {
    input: u8,
    to: usize,
    probes: usize,
    neighbors: Vec<u8>,
    ranks: Vec<u8>,
}

struct Record {
    order: Vec<Option<usize>>,
    // The sign of the first nonzero group, per pattern.
    balance: Vec<Ordering>,
}

struct Node {
    edges: Vec<Edge>,
    record: Option<Record>,
}

struct Proof {
    system: System,
    length: Option<usize>,
    pairs: Vec<Pair>,
    nodes: Vec<Node>,
    first: usize,
}

fn array(v: &Value) -> Result<&[Value], String> {
    v.as_array().map(Vec::as_slice).ok_or("expected an array".into())
}

fn bits(v: &Value, size: usize) -> Result<Vec<u8>, String> {
    let a = v.as_str().filter(|s| s.len() == size).ok_or("wrong track width")?;
    a.bytes()
        .map(|x| match x {
            b'0' => Ok(0),
            b'1' => Ok(1),
            _ => Err("nonbinary track".into()),
        })
        .collect()
}

fn select(mask: usize, probes: &[usize]) -> usize {
    probes.iter().enumerate().fold(0, |v, (i, j)| v | (((mask >> j) & 1) << i))
}

impl System {
    fn read(v: &Value) -> Result<Self, String> {
        fields(v, &["initial", "next", "forbidden"])?;
        let rows = array(&v["next"])?;
        let n = rows.len();
        let first = index(&v["initial"], n)?;
        let size = array(&rows[first])?.len();
        if !size.is_power_of_two() {
            return Err("system alphabet must have power-of-two size".into());
        }
        let width = size.trailing_zeros() as usize;
        let mut step = Vec::new();
        let mut forbidden = Vec::new();
        for (row, f) in rows.iter().zip(tuple(&v["forbidden"], n)?) {
            step.push(tuple(row, size)?.iter().map(|t| index(t, n)).collect::<Result<_, _>>()?);
            forbidden.push(bits(f, size)?);
        }
        Ok(Self { first, step, forbidden, width })
    }
}

impl Pair {
    fn read(v: &Value, width: usize) -> Result<Self, String> {
        fields(v, &["positive", "negative", "weights"])?;
        let list = |k: &str| array(&v[k])?.iter().map(|x| index(x, width)).collect::<Result<Vec<_>, _>>();
        let probes = [list("positive")?, list("negative")?];
        let k = probes[0].len();
        if k != probes[1].len() || k >= usize::BITS as usize {
            return Err("invalid support size for a pair of ports".into());
        }
        let weights = tuple(&v["weights"], 1usize << k)?
            .iter()
            .map(|x| {
                let a = q(x)?;
                if a.denom() != &1 {
                    return Err("integer weights required".to_string());
                }
                Ok(a.numer().clone())
            })
            .collect::<Result<_, _>>()?;
        Ok(Self { probes, weights })
    }
}

impl Record {
    fn read(v: &Value, pairs: &[Pair], alphabet: usize) -> Result<Self, String> {
        let n = pairs.len() * 2;
        let mut order = vec![None; n];
        let mut balance = vec![Ordering::Equal; alphabet];
        for (rank, row) in array(v)?.iter().enumerate() {
            let group = array(row)?;
            if group.is_empty() {
                return Err("empty priority group".into());
            }
            let mut sums = vec![Integer::new(); alphabet];
            for v in group {
                let p = index(v, n)?;
                if order[p].replace(rank).is_some() {
                    return Err("port used more than once".into());
                }
                let pair = &pairs[p / 2];
                for (u, s) in sums.iter_mut().enumerate() {
                    let a = &pair.weights[select(u, &pair.probes[p % 2])];
                    if p % 2 == 0 {
                        *s += a;
                    } else {
                        *s -= a;
                    }
                }
            }
            for (sign, value) in balance.iter_mut().zip(sums) {
                *sign = sign.then(value.cmp0());
            }
        }
        Ok(Self { order, balance })
    }

    fn failure(&self, forbidden: &[u8], root: bool) -> Option<usize> {
        self.balance
            .iter()
            .zip(forbidden)
            .position(|(&sign, &flag)| flag == 0 && (sign == Ordering::Less || (root && sign == Ordering::Equal)))
    }

    fn wrong_order(&self, i: usize, j: usize, comparison: Ordering) -> bool {
        matches!((self.order[i],self.order[j]),(Some(a),Some(b)) if a.cmp(&b)!=comparison)
    }
}

impl Proof {
    fn read(d: &Value) -> Result<Self, String> {
        fields(d, &["system", "certificate", "length", "challenge"])?;
        let length = match d["length"].as_str() {
            Some("all") => None,
            Some(s) if !s.is_empty() && s.bytes().all(|b| b == b'1') => Some(s.len()),
            _ => return Err("expected a positive unary length or all".into()),
        };
        let system = System::read(&d["system"])?;
        let alphabet = 1usize << system.width;
        let v = &d["certificate"];
        fields(v, &["initial", "pairs", "nodes"])?;
        let pairs = array(&v["pairs"])?.iter().map(|p| Pair::read(p, system.width)).collect::<Result<Vec<_>, _>>()?;
        let n = pairs.len() * 2;
        let rows = array(&v["nodes"])?;
        let first = index(&v["initial"], rows.len())?;
        let mut nodes = Vec::new();
        for row in rows {
            fields(row, &["edges", "groups"])?;
            let record = row.get("groups").map(|g| Record::read(g, &pairs, alphabet)).transpose()?;
            let mut edges = Vec::new();
            for entry in array(&row["edges"])? {
                let a = tuple(entry, 5)?;
                edges.push(Edge {
                    input: index(&a[0], 2)? as u8,
                    to: index(&a[1], rows.len())?,
                    probes: index(&a[2], alphabet)?,
                    neighbors: bits(&a[3], n)?,
                    ranks: bits(&a[4], n)?,
                });
            }
            nodes.push(Node { edges, record });
        }
        Ok(Self { system, length, pairs, nodes, first })
    }

    fn ports(&self) -> std::ops::Range<usize> {
        0..2 * self.pairs.len()
    }

    fn matching(&self, p: usize, a: &Edge, b: &Edge) -> bool {
        let cols = &self.pairs[p / 2].probes;
        a.input == b.neighbors[p ^ 1]
            && a.ranks[p] == b.ranks[p ^ 1]
            && select(a.probes, &cols[p % 2]) == select(b.probes, &cols[(p ^ 1) % 2])
    }
}

// Store a predecessor only on first discovery. At a fixed length visiting
// the same state on a new level is essential. For all positive lengths we
// mark the initial state only if reached again after a nonempty prefix.
fn witness<S: Ord + Copy>(
    length: Option<usize>,
    start: S,
    mut expand: impl FnMut(S, &mut Vec<(u8, S)>),
    bad: impl Fn(S) -> bool,
) -> Option<Vec<u8>> {
    let mut previous = Vec::new();
    let mut layer = vec![(start, 0usize)];
    let mut seen = BTreeSet::new();
    let mut next = Vec::new();
    let mut edges = Vec::new();
    let mut depth = 0;
    while !layer.is_empty() && length.is_none_or(|n| depth < n) {
        depth += 1;
        if length.is_some() {
            seen.clear();
        }
        for (u, pred) in layer.drain(..) {
            edges.clear();
            expand(u, &mut edges);
            for &(bit, v) in &edges {
                if seen.insert(v) {
                    previous.push((pred, bit));
                    let mut k = previous.len();
                    if length.is_none_or(|n| depth == n) && bad(v) {
                        let mut name = Vec::new();
                        while k != 0 {
                            let (before, b) = previous[k - 1];
                            name.push(b);
                            k = before;
                        }
                        name.reverse();
                        return Some(name);
                    }
                    next.push((v, k));
                }
            }
        }
        std::mem::swap(&mut layer, &mut next);
    }
    None
}

impl Proof {
    fn ambiguity(&self) -> Option<Vec<u8>> {
        witness(
            self.length,
            (self.first, self.first, false),
            |(i, j, split), out| {
                for (p, a) in self.nodes[i].edges.iter().enumerate() {
                    for (q, b) in self.nodes[j].edges.iter().enumerate() {
                        if a.input == b.input {
                            out.push((a.input, (a.to, b.to, split || i != j || p != q)));
                        }
                    }
                }
            },
            |(i, j, split)| split && self.nodes[i].record.is_some() && self.nodes[j].record.is_some(),
        )
    }

    fn extend(&self, counts: &[Integer]) -> Vec<Integer> {
        self.nodes.iter().map(|n| n.edges.iter().fold(Integer::new(), |s, e| s + &counts[e.to])).collect()
    }

    // After checking unambiguity, equality with 2^b means totality.
    // The difference is a scalar matrix sequence of dimension s+1, so
    // equality for lengths 1 through s+1 implies equality for all b>=1.
    fn missing(&self) -> Option<Vec<u8>> {
        let n = self.nodes.len();
        let limit = self.length.unwrap_or(n + 1);
        let mut count: Vec<_> = self.nodes.iter().map(|v| Integer::from(v.record.is_some())).collect();
        let mut full = Integer::from(1);
        let mut all = true;
        for b in 1..=limit {
            count = self.extend(&count);
            full <<= 1;
            all &= count[self.first] == full;
            if self.length.is_none_or(|k| k == b) && count[self.first] != full {
                return Some(self.missing_name(b));
            }
            if b == n + 1 && all {
                break;
            }
        }
        None
    }

    fn missing_name(&self, b: usize) -> Vec<u8> {
        let mut suffix: Vec<Vec<Integer>> =
            vec![self.nodes.iter().map(|v| Integer::from(v.record.is_some())).collect()];
        for h in 1..b {
            suffix.push(self.extend(&suffix[h - 1]));
        }
        let mut prefixes = vec![Integer::new(); self.nodes.len()];
        prefixes[self.first] = Integer::from(1);
        let mut name = Vec::with_capacity(b);
        for (h, rest) in suffix.iter().enumerate().rev() {
            let mut next = [vec![Integer::new(); self.nodes.len()], vec![Integer::new(); self.nodes.len()]];
            for (node, mass) in self.nodes.iter().zip(&prefixes) {
                if *mass != 0 {
                    for e in &node.edges {
                        next[e.input as usize][e.to] += mass;
                    }
                }
            }
            let left = next[0].iter().zip(rest).fold(Integer::new(), |s, (a, b)| s + Integer::from(a * b));
            let bit = usize::from(left >= (Integer::from(1) << h));
            name.push(bit as u8);
            prefixes = std::mem::take(&mut next[bit]);
        }
        name
    }

    fn imbalance(&self) -> Option<Vec<u8>> {
        witness(
            self.length,
            (self.first, self.system.first, true),
            |(i, j, root), out| {
                for e in &self.nodes[i].edges {
                    out.push((e.input, (e.to, self.system.step[j][e.probes], root && e.input == 0)));
                }
            },
            |(i, j, root)| {
                self.nodes[i].record.as_ref().is_some_and(|r| r.failure(&self.system.forbidden[j], root).is_some())
            },
        )
    }

    fn priorities(&self, p: usize, q: usize) -> Option<Vec<u8>> {
        witness(
            self.length,
            (self.first, Ordering::Equal),
            |(i, cmp), out| {
                for e in &self.nodes[i].edges {
                    out.push((e.input, (e.to, e.ranks[p].cmp(&e.ranks[q]).then(cmp))));
                }
            },
            |(i, cmp)| self.nodes[i].record.as_ref().is_some_and(|r| r.wrong_order(p, q, cmp)),
        )
    }

    fn reciprocity(&self, p: usize) -> Option<Vec<u8>> {
        witness(
            self.length,
            (self.first, self.first, false),
            |(i, j, fail), out| {
                for a in &self.nodes[i].edges {
                    for b in &self.nodes[j].edges {
                        if a.neighbors[p] == b.input {
                            out.push((a.input, (a.to, b.to, fail || !self.matching(p, a, b))));
                        }
                    }
                }
            },
            |(i, j, fail)| {
                matches!((&self.nodes[i].record,&self.nodes[j].record),
            (Some(u),Some(v)) if u.order[p].is_some() && (fail||v.order[p^1].is_none()))
            },
        )
    }

    fn obstruction(&self) -> Option<Vec<u8>> {
        let early = self.ambiguity().or_else(|| self.missing()).or_else(|| self.imbalance());
        if early.is_some() {
            return early;
        }
        for p in self.ports() {
            if let Some(name) = self.reciprocity(p) {
                return Some(name);
            }
            for q in 0..p {
                if let Some(name) = self.priorities(p, q) {
                    return Some(name);
                }
            }
        }
        None
    }
}

/// Input length is a string of ones, or "all" for all positive lengths.
/// System rows use the parallel probe column as a binary integer, first
/// probe least significant. A forbidden string has one bit per pattern.
/// An edge is [input, target, probes, neighbor_bits, rank_bits]. A node
/// is accepting iff its groups field is present. Pairs use consecutive
/// even/odd port numbers. Each group has equal rank, groups are strictly
/// increasing, and unused ports are inactive. Ranks arrive low bit first.
/// A failing challenge invalidates the proof only. Replaying a challenge
/// does not run the product searches or certify any other name.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let proof = Proof::read(d)?;
    let name = if let Some(v) = d.get("challenge") {
        let size = v.as_str().ok_or("expected a challenge word")?.len();
        if size == 0 || proof.length.is_some_and(|b| b != size) {
            return Err("challenge length outside requested scope".into());
        }
        Some(bits(v, size)?)
    } else {
        proof.obstruction()
    };
    if let Some(word) = name {
        let problem = proof.inspect(&word).ok_or("challenge does not exhibit a certificate failure")?;
        let name: String = word.iter().map(|&x| char::from(b'0' + x)).collect();
        return Ok(json!({"verdict":"not_concluded","challenge":name,"issue":problem}));
    }
    Ok(json!({"verdict":"proved","property":"no_global_assignment",
          "length":d["length"],"states":proof.nodes.len(),"probes":proof.system.width,"ports":proof.pairs.len()*2}))
}
