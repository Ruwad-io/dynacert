//! Weighted local feedback on cubic networks. The LP suggests a cover and
//! fractional edge packing. Only bounded integer arithmetic decides the result.
use super::binary::{fields, index, label, tuple};
use crate::lp::{conic, Rules as LpRules, Status};
use serde_json::{json, Value};
use std::collections::{BTreeSet, VecDeque};

struct Rules;
impl Rules {
    // At most 4096 * 10^6 * 10^6 total scaled cost, strictly below 2^53.
    const SITES: usize = 4096;
    const COST: u64 = 1_000_000;
    const SCALE: u64 = 1_000_000;
}

struct Network {
    price: Vec<u64>,
    edges: Vec<(usize, usize)>,
    neighbors: Vec<Vec<usize>>,
}

impl Network {
    fn read(d: &Value) -> Result<Self, String> {
        let list =
            d["costs"].as_array().filter(|v| (4..=Rules::SITES).contains(&v.len())).ok_or("invalid site count")?;
        let n = list.len();
        let price = list.iter().map(label).collect::<Result<Vec<_>, _>>()?;
        if price.iter().any(|&x| x == 0 || x > Rules::COST) {
            return Err("invalid positive cost".into());
        }
        let mut edges = Vec::new();
        let mut neighbors = vec![vec![]; n];
        let mut seen = BTreeSet::new();
        for row in tuple(&d["edges"], 3 * n / 2)? {
            let pair = tuple(row, 2)?;
            let i = index(&pair[0], n)?;
            let j = index(&pair[1], n)?;
            if i == j || !seen.insert((i.min(j), i.max(j))) {
                return Err("loop or repeated edge".into());
            }
            neighbors[i].push(j);
            neighbors[j].push(i);
            edges.push((i, j));
        }
        if neighbors.iter().any(|v| v.len() != 3) {
            return Err("degree three required".into());
        }
        Ok(Self { price, edges, neighbors })
    }

    fn shores(&self) -> Option<Vec<bool>> {
        let mut side = vec![None; self.price.len()];
        for start in 0..side.len() {
            if side[start].is_some() {
                continue;
            }
            let mut queue = VecDeque::from([start]);
            side[start] = Some(true);
            while let Some(i) = queue.pop_front() {
                let next = Some(!side[i]?);
                for &j in &self.neighbors[i] {
                    if side[j].is_none() {
                        side[j] = next;
                        queue.push_back(j);
                    } else if side[j] != next {
                        return None;
                    }
                }
            }
        }
        side.into_iter().collect()
    }

    fn propose(&self) -> Result<Value, String> {
        let n = self.price.len();
        let m = self.edges.len();
        let mut a = Vec::new();
        for (r, &(i, j)) in self.edges.iter().enumerate() {
            a.extend([(r, i, -1.), (r, j, -1.)]);
        }
        a.extend((0..n).map(|i| (m + i, i, -1.)));
        let mut b = vec![-1.; m];
        b.resize(m + n, 0.);
        let lp = conic::ConicProblem {
            n_vars: n,
            q: self.price.iter().map(|&x| x as f64).collect(),
            a,
            b,
            cones: vec![conic::Cone::Nonnegative(m + n)],
        };
        let rules = LpRules::standard();
        let sol = conic::solve(&lp, rules.tolerance, rules.max_iterations);
        if sol.status != Status::Optimal
            || sol.x.len() != n
            || sol.z.len() != m + n
            || sol.x.iter().chain(&sol.z).any(|x| !x.is_finite())
        {
            return Err("no usable LP proposal".into());
        }

        // Sweep one shore by LP value. Removing a vertex requires adding
        // all its neighbors, so every prefix is a cover even with roundoff.
        let mut chosen: Vec<bool> = if let Some(mut left) = self.shores() {
            let mut visit: Vec<_> = (0..n).filter(|&i| left[i]).collect();
            visit.sort_by(|&i, &j| sol.x[i].total_cmp(&sol.x[j]));
            let mut active = left.clone();
            let mut cost: u64 = visit.iter().map(|&i| self.price[i]).sum();
            let mut best = (cost, 0);
            for (step, &i) in visit.iter().enumerate() {
                cost -= self.price[i];
                for &j in &self.neighbors[i] {
                    if !active[j] {
                        cost += self.price[j];
                        active[j] = true;
                    }
                }
                best = best.min((cost, step + 1));
            }
            for &i in &visit[..best.1] {
                left[i] = false;
                for &j in &self.neighbors[i] {
                    left[j] = true;
                }
            }
            left
        } else {
            sol.x.iter().map(|&x| x >= 0.5).collect()
        };
        for &(i, j) in &self.edges {
            if !chosen[i] && !chosen[j] {
                chosen[if self.price[i] <= self.price[j] { i } else { j }] = true;
            }
        }
        let mut order: Vec<_> = (0..n).collect();
        order.sort_by_key(|&i| std::cmp::Reverse(self.price[i]));
        for i in order {
            if self.neighbors[i].iter().all(|&j| chosen[j]) {
                chosen[i] = false;
            }
        }
        let cover = (0..n).filter(|&i| chosen[i]).collect::<Vec<_>>();
        let mut remaining = self.price.iter().map(|w| w * Rules::SCALE).collect::<Vec<_>>();
        let mut dual = Vec::new();
        for (&(i, j), &z) in self.edges.iter().zip(&sol.z) {
            let w = ((z * Rules::SCALE as f64).floor() as u64).min(remaining[i]).min(remaining[j]);
            dual.push(w);
            remaining[i] -= w;
            remaining[j] -= w;
        }
        Ok(json!({"cover":cover,"edge_units":dual}))
    }

    fn judge(&self, c: &Value) -> Result<Value, String> {
        fields(c, &["cover", "edge_units"])?;
        let n = self.price.len();
        let mut chosen = vec![false; n];
        let mut upper = 0;
        for v in c["cover"].as_array().ok_or("missing cover")? {
            let i = index(v, n)?;
            if chosen[i] {
                return Err("duplicate site".into());
            }
            chosen[i] = true;
            upper += self.price[i];
        }
        let mut remaining = self.price.iter().map(|w| w * Rules::SCALE).collect::<Vec<_>>();
        let mut total = 0u64;
        for (&(i, j), z) in self.edges.iter().zip(tuple(&c["edge_units"], self.edges.len())?) {
            if !chosen[i] && !chosen[j] {
                return Err("uncovered edge".into());
            }
            let w = label(z)?;
            if w > remaining[i].min(remaining[j]) {
                return Err("dual site capacity exceeded".into());
            }
            remaining[i] -= w;
            remaining[j] -= w;
            total += w;
        }
        let lower = total.div_ceil(Rules::SCALE);
        Ok(json!({"verdict":if lower==upper {"optimal"}else{"bounded"},
            "lower_cost":lower,"upper_cost":upper,"scale":Rules::SCALE,"certificate":c}))
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys = ["task", "edges", "costs", "certificate"];
    let net = Network::read(d)?;
    match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys[..3])?;
            net.judge(&net.propose()?)
        }
        Some("verify") => {
            fields(d, &keys)?;
            net.judge(&d["certificate"])
        }
        _ => Err("expected search or verify".into()),
    }
}
