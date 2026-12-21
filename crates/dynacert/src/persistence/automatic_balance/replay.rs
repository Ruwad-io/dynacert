//! Direct inspection of one failing name. No product or path count
//! recurrence over the set of all names is needed.
use super::{Edge, Proof, Record};
use serde_json::{json, Value};

struct Path<'a> {
    record: &'a Record,
    edges: Vec<&'a Edge>,
}

impl Proof {
    fn path(&self, word: &[u8]) -> Result<Path<'_>, &'static str> {
        let mut ways = vec![0u8; self.nodes.len()];
        ways[self.first] = 1;
        let mut back = Vec::new();
        for bit in word {
            let mut next = vec![0u8; self.nodes.len()];
            let mut prev = vec![None; self.nodes.len()];
            for (s, &count) in ways.iter().enumerate() {
                if count == 0 {
                    continue;
                }
                for e in &self.nodes[s].edges {
                    if e.input == *bit {
                        next[e.to] = (next[e.to] + count).min(2);
                        prev[e.to] = Some((s, e));
                    }
                }
            }
            ways = next;
            back.push(prev);
        }
        let mut finish = None;
        for (i, &count) in ways.iter().enumerate() {
            if count != 0 {
                if let Some(record) = &self.nodes[i].record {
                    if count > 1 || finish.is_some() {
                        return Err("ambiguous");
                    }
                    finish = Some((i, record));
                }
            }
        }
        let (mut current, record) = finish.ok_or("missing")?;
        let mut edges = Vec::new();
        for prev in back.into_iter().rev() {
            let (s, e) = prev[current].expect("positive path count");
            edges.push(e);
            current = s;
        }
        edges.reverse();
        Ok(Path { record, edges })
    }

    pub(super) fn inspect(&self, word: &[u8]) -> Option<Value> {
        let a = match self.path(word) {
            Ok(p) => p,
            Err(reason) => return Some(json!({"kind":reason})),
        };
        let system = a.edges.iter().fold(self.system.first, |v, e| self.system.step[v][e.probes]);
        let root = word.iter().all(|&x| x == 0);
        if let Some(pattern) = a.record.failure(&self.system.forbidden[system], root) {
            return Some(json!({"kind":"balance","pattern":pattern}));
        }
        for p in self.ports() {
            if a.record.order[p].is_none() {
                continue;
            }
            let neighbor: Vec<_> = a.edges.iter().map(|e| e.neighbors[p]).collect();
            let b = match self.path(&neighbor) {
                Ok(p) => p,
                Err(reason) => return Some(json!({"kind":"partner","port":p,"reason":reason})),
            };
            let q = p ^ 1;
            // Direct comparisons of full tracks and of the addresses used
            // by each of the two ports. No rank or address is packed into
            // a machine integer.
            let paired = b.edges.iter().zip(word).all(|(e, bit)| e.neighbors[q] == *bit);
            let aligned = a.edges.iter().zip(&b.edges).all(|(u, v)| u.ranks[p] == v.ranks[q]);
            let support = &self.pairs[p / 2].probes;
            let same = support[p % 2].iter().zip(&support[q % 2]).all(|(&i, &j)| {
                a.edges.iter().zip(&b.edges).all(|(u, v)| ((u.probes >> i) ^ (v.probes >> j)) & 1 == 0)
            });
            if b.record.order[q].is_none() || !paired || !aligned || !same {
                return Some(json!({"kind":"reciprocity","port":p}));
            }
            for other in 0..p {
                let cmp = a.edges.iter().rev().map(|e| e.ranks[p]).cmp(a.edges.iter().rev().map(|e| e.ranks[other]));
                if a.record.wrong_order(p, other, cmp) {
                    return Some(json!({"kind":"priority","ports":[p,other]}));
                }
            }
        }
        None
    }
}
