//! Spectral information rate for diffusion on unit-length metric graphs.
//! Search brackets clipped eigenvalues. Replay checks only endpoint inertias.
//! See METRIC_RATE.md for the model and exact units.
use super::binary::{fields, index, label, tuple};
use crate::api::q;
use rug::Rational as Q;
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

type Matrix = Vec<Vec<Q>>;

// Encoding limits for dense rational congruences, never zero tolerances.
struct Rules {
    nodes: usize,
    digits: usize,
    bits: u64,
}
impl Rules {
    fn standard() -> Self {
        Self { nodes: 128, digits: 128, bits: 48 }
    }
}

fn swap_axes(a: &mut Matrix, i: usize, j: usize) {
    a.swap(i, j);
    for row in a {
        row.swap(i, j);
    }
}

// Positive index by exact completion of squares. If all diagonals vanish,
// any nonzero off-diagonal gives a block with one positive and one negative square.
fn inertia(mut a: Matrix) -> usize {
    let n = a.len();
    let mut pos = 0;
    let mut k = 0;
    while k < n {
        if let Some(i) = (k..n).find(|&i| a[i][i] != 0) {
            swap_axes(&mut a, i, k);
            pos += usize::from(a[k][k] > 0);
            for r in k + 1..n {
                if a[r][k] == 0 {
                    continue;
                }
                let ratio = a[r][k].clone() / &a[k][k];
                for c in r..n {
                    let v = a[k][c].clone() * &ratio;
                    a[r][c] -= v;
                    a[c][r] = a[r][c].clone();
                }
            }
            k += 1;
        } else {
            let Some((i, j)) = (k..n).find_map(|i| (i + 1..n).find(|&j| a[i][j] != 0).map(|j| (i, j))) else { break };
            swap_axes(&mut a, k, i);
            swap_axes(&mut a, k + 1, j);
            pos += 1;
            for r in k + 2..n {
                for c in r..n {
                    let v = (a[r][k].clone() * &a[k + 1][c] + a[r][k + 1].clone() * &a[k][c]) / &a[k][k + 1];
                    a[r][c] -= v;
                    a[c][r] = a[r][c].clone();
                }
            }
            k += 2;
        }
    }
    pos
}

// Bracket cos(sqrt(z)) or sinc(sqrt(z)) between consecutive alternating sums.
// The caller ensures 0 <= z <= 2. Terms decrease and the first omitted
// magnitude bounds the error, including at z=0.
fn series(z: &Q, sinc: bool, tolerance: &Q) -> (Q, Q) {
    let mut sum = Q::from(1);
    let mut term = sum.clone();
    let mut i = 2 + u32::from(sinc);
    loop {
        term *= -z.clone();
        term /= i * (i - 1);
        if term.clone().abs() < *tolerance {
            return if term < 0 { (sum.clone() + term, sum) } else { (sum.clone(), sum + term) };
        }
        sum += &term;
        i += 2;
    }
}

struct Graph {
    adjacency: Matrix,
    degree: Vec<u32>,
    pin: Vec<Q>,
    cells: u64,
    mesh: Q,
    tolerance: Q,
}
impl Graph {
    fn read(d: &Value) -> Result<Self, String> {
        let rules = Rules::standard();
        let rational = |v: &Value| {
            if v.as_str().is_some_and(|s| s.len() > rules.digits) {
                Err("rational too long".into())
            } else {
                q(v)
            }
        };
        let level = rational(&d["level"])?;
        let bits = label(&d["bits"])?;
        if level <= 0 || level > 2 || bits == 0 || bits > rules.bits {
            return Err("invalid positive level or precision".into());
        }
        let cells = 1u64 << bits;
        let mesh = level / cells;
        let nodes =
            d["damping"].as_array().filter(|v| (2..=rules.nodes).contains(&v.len())).ok_or("invalid damping list")?;
        let n = nodes.len();
        let pin = nodes.iter().map(rational).collect::<Result<Vec<_>, _>>()?;
        if pin.iter().any(|x| *x < 0) {
            return Err("negative damping".into());
        }
        let mut adjacency = vec![vec![Q::new(); n]; n];
        let mut degree = vec![0u32; n];
        for e in d["edges"].as_array().ok_or("missing edges")? {
            let v = tuple(e, 2)?;
            let i = index(&v[0], n)?;
            let j = index(&v[1], n)?;
            if i == j || adjacency[i][j] != 0 {
                return Err("loop or repeated edge".into());
            }
            adjacency[i][j] = Q::from(1);
            adjacency[j][i] = Q::from(1);
            degree[i] += 1;
            degree[j] += 1;
        }
        if degree.contains(&0) {
            return Err("isolated vertex".into());
        }
        let scale = pin.iter().max().unwrap().clone() + n;
        let tolerance = mesh.clone() / scale / 8;
        Ok(Self { adjacency, degree, pin, cells, mesh, tolerance })
    }

    fn count(&self, k: u64) -> (usize, usize) {
        let z = self.mesh.clone() * k;
        let (cl, ch) = series(&z, false, &self.tolerance);
        let (sl, sh) = series(&z, true, &self.tolerance);
        let positive = |c: Q, s: Q| {
            let mut a = self.adjacency.clone();
            for (i, row) in a.iter_mut().enumerate() {
                row[i] = -(c.clone() * self.degree[i] + s.clone() * &self.pin[i]);
            }
            inertia(a)
        };
        (positive(ch, sh), positive(cl, sl))
    }
    fn propose(&self) -> Value {
        let mut cache = BTreeMap::new();
        let mut counts = |k| *cache.entry(k).or_insert_with(|| self.count(k));
        let (_, top) = counts(self.cells);
        let mut levels = vec![];
        for j in 1..=self.pin.len() {
            let (mut l, mut h) = (0, self.cells);
            if j > top {
                l = h;
            }
            while l + 1 < h {
                let mid = (l + h) / 2;
                let (lo, hi) = counts(mid);
                if hi < j {
                    l = mid;
                } else if lo >= j {
                    h = mid;
                } else {
                    // A possible contact is enclosed, never subdivided to decide its sign.
                    l = mid - 1;
                    h = mid + 1;
                    break;
                }
            }
            levels.push([l, h]);
        }
        json!({"levels":levels})
    }
    fn judge(&self, c: &Value) -> Result<Value, String> {
        fields(c, &["levels"])?;
        let mut lo = 0u64;
        let mut hi = 0u64;
        let mut seen = BTreeSet::new();
        for row in tuple(&c["levels"], self.pin.len())? {
            let range = tuple(row, 2)?;
            let l = label(&range[0])?;
            let h = label(&range[1])?;
            if l > h || h > self.cells || h - l > 2 {
                return Err("invalid bracket".into());
            }
            if l > 0 {
                seen.insert(l);
            }
            if h < self.cells {
                seen.insert(h);
            }
            lo += self.cells - h;
            hi += self.cells - l;
        }
        let counts: BTreeMap<_, _> = seen.into_iter().map(|k| (k, self.count(k))).collect();
        for (i, row) in c["levels"].as_array().unwrap().iter().enumerate() {
            let l = label(&row[0])?;
            let h = label(&row[1])?;
            if (l > 0 && counts[&l].1 > i) || (h < self.cells && counts[&h].0 <= i) {
                return Err("unproved spectral bracket".into());
            }
        }
        let verdict = if hi == 0 {
            "zero"
        } else if lo > 0 {
            "positive"
        } else {
            "enclosed"
        };
        Ok(json!({"verdict":verdict,"lower_nats":(self.mesh.clone()*lo).to_string(),
        "upper_nats":(self.mesh.clone()*hi).to_string(),"certificate":c}))
    }
}
// Greedy vertex-disjoint paths (triangles allowed), followed by residual edges.
// The verifier needs only disjointness and coverage, never maximality or eigenvalues.
impl Graph {
    fn packing(&self) -> Value {
        let n = self.pin.len();
        let mut free = self.pin.iter().map(|p| *p == 0).collect::<Vec<_>>();
        let mut blocks = Vec::new();
        for size in [3, 2] {
            for j in 0..n {
                if !free[j] {
                    continue;
                }
                let mut block = vec![j];
                block.extend((0..n).filter(|&i| free[i] && self.adjacency[j][i] != 0).take(size - 1));
                if block.len() == size {
                    for &i in &block {
                        free[i] = false;
                    }
                    blocks.push(block);
                }
            }
        }
        json!({"blocks":blocks})
    }

    fn check_packing(&self, c: &Value) -> Result<Value, String> {
        if self.degree.iter().any(|&v| v != 3)
            || self.pin.iter().any(|p| *p != 0 && *p != 32)
            || self.mesh.clone() * self.cells != 2
        {
            return Err("packing requires cubic topology, pins 0 or 32 and level 2".into());
        }
        fields(c, &["blocks"])?;
        let n = self.pin.len();
        let mut covered = self.pin.iter().map(|p| *p != 0).collect::<Vec<_>>();
        let mut used = covered.clone();
        let mut weight = 0u32;
        for v in c["blocks"].as_array().ok_or("missing blocks")? {
            let b = v.as_array().filter(|b| matches!(b.len(), 2 | 3)).ok_or("invalid block")?;
            let center = index(&b[0], n)?;
            for item in b {
                let i = index(item, n)?;
                if used[i] || (i != center && self.adjacency[center][i] == 0) {
                    return Err("pinned, repeated or nonadjacent site".into());
                }
                used[i] = true;
                covered[i] = i == center || b.len() == 3;
            }
            weight += if b.len() == 3 { 87 } else { 46 };
        }
        for i in 0..n {
            if !covered[i] && (0..i).any(|j| !covered[j] && self.adjacency[i][j] != 0) {
                return Err("uncovered edge".into());
            }
        }
        let cover = (0..n).filter(|&i| covered[i]).collect::<Vec<_>>();
        Ok(json!({"verdict":"cover", "cover":cover, "lower_nats":Q::from((weight,123)).to_string(), "certificate":c}))
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys = ["task", "edges", "damping", "level", "bits", "certificate"];
    let graph = Graph::read(d)?;
    match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys[..5])?;
            graph.judge(&graph.propose())
        }
        Some("verify") => {
            fields(d, &keys)?;
            graph.judge(&d["certificate"])
        }
        Some("pack") => {
            fields(d, &keys[..5])?;
            graph.check_packing(&graph.packing())
        }
        Some("verify_pack") => {
            fields(d, &keys)?;
            graph.check_packing(&d["certificate"])
        }
        _ => Err("expected search, verify, pack or verify_pack".into()),
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn zero_pivots_and_zero_remainder() {
        let a = [[0, 0, 1], [0, 0, 1], [1, 1, 0]];
        assert_eq!(inertia(a.map(|r| r.map(Q::from).to_vec()).to_vec()), 1);
    }
}
