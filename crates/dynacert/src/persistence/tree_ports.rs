//! Minimum weighted robust local ports on an inertial tree.
//! Search orients a path cover. Replay uses a zero-forcing queue for feasibility
//! and checks a Bellman lower bound for each of the three edge states.
use super::binary::{fields, index, label, tuple};
use serde_json::{json, Value};
use std::collections::VecDeque;

struct Rules;
impl Rules {
    // All true costs and local sums of proposed potentials fit u64.
    const SITES: usize = 100_000;
    const PRICE: u64 = 1_000_000;
}

struct Tree {
    price: Vec<u64>,
    adj: Vec<Vec<usize>>,
    parent: Vec<usize>,
    order: Vec<usize>,
}

#[derive(Clone, Copy, Default)]
struct Plan {
    cost: u64,
    incoming: Option<usize>,
    outgoing: Option<usize>,
}

// State 0 unused, 1 upward, 2 downward. A self reference reserves a slot for the parent.
impl Tree {
    fn read(d: &Value) -> Result<Self, String> {
        let costs =
            d["costs"].as_array().filter(|v| (2..=Rules::SITES).contains(&v.len())).ok_or("invalid site count")?;
        let n = costs.len();
        let price = costs.iter().map(label).collect::<Result<Vec<_>, _>>()?;
        if price.iter().any(|&p| p > Rules::PRICE) {
            return Err("price too large".into());
        }
        let mut adj = vec![vec![]; n];
        for e in tuple(&d["edges"], n - 1)? {
            let row = tuple(e, 2)?;
            let a = index(&row[0], n)?;
            let b = index(&row[1], n)?;
            adj[a].push(b);
            adj[b].push(a);
        }
        let mut order = vec![0];
        let mut parent = vec![n; n];
        parent[0] = 0;
        for pos in 0..n {
            let v = *order.get(pos).ok_or("not a connected tree")?;
            for &w in &adj[v] {
                if parent[w] == n {
                    parent[w] = v;
                    order.push(w);
                }
            }
        }
        // Connectivity plus n-1 edges also excludes loops and repeated edges.
        Ok(Self { price, adj, parent, order })
    }

    fn children(&self, v: usize) -> impl Iterator<Item = usize> + '_ {
        self.adj[v].iter().copied().filter(move |&i| i != self.parent[v])
    }

    fn plans(&self, v: usize, table: &[[u64; 3]]) -> [Plan; 3] {
        std::array::from_fn(|boundary| {
            let mut best = [None; 4];
            let base = Plan { cost: 0, incoming: (boundary == 2).then_some(v), outgoing: (boundary == 1).then_some(v) };
            best[boundary] = Some(base);
            for w in self.children(v) {
                let mut next: [Option<Plan>; 4] = [None; 4];
                for old in best.into_iter().flatten() {
                    for (state, &cost) in table[w].iter().enumerate() {
                        let mut p = old;
                        match state {
                            1 if p.incoming.is_none() => p.incoming = Some(w),
                            2 if p.outgoing.is_none() => p.outgoing = Some(w),
                            0 => (),
                            _ => continue,
                        }
                        p.cost += cost;
                        let k = usize::from(p.incoming.is_some()) + 2 * usize::from(p.outgoing.is_some());
                        if next[k].is_none_or(|x| x.cost > p.cost) {
                            next[k] = Some(p);
                        }
                    }
                }
                best = next;
            }
            best.into_iter()
                .flatten()
                .map(|mut p| {
                    if p.incoming.is_none() {
                        p.cost += self.price[v];
                    }
                    p
                })
                .min_by_key(|p| p.cost)
                .expect("all child edges unused is feasible")
        })
    }

    fn propose(&self) -> Value {
        let n = self.price.len();
        let mut lower = vec![[0; 3]; n];
        let mut traces = vec![[Plan::default(); 3]; n];
        for &v in self.order.iter().rev() {
            traces[v] = self.plans(v, &lower);
            lower[v] = traces[v].map(|p| p.cost);
        }
        let mut states = vec![0usize; n];
        let mut sites = vec![];
        for &v in &self.order {
            let p = traces[v][states[v]];
            if p.incoming.is_none() {
                sites.push(v);
            }
            for w in self.children(v) {
                states[w] = if p.incoming == Some(w) {
                    1
                } else if p.outgoing == Some(w) {
                    2
                } else {
                    0
                };
            }
        }
        json!({"sites":sites,"lower":lower})
    }

    fn verify(&self, c: &Value) -> Result<Value, String> {
        fields(c, &["sites", "lower"])?;
        let n = self.price.len();
        let mut active = vec![false; n];
        let mut price = 0u64;
        let mut queue = VecDeque::new();
        for x in c["sites"].as_array().ok_or("missing sites")? {
            let i = index(x, n)?;
            if active[i] {
                return Err("duplicate port".into());
            }
            active[i] = true;
            price += self.price[i];
            queue.push_back(i);
        }
        let mut white: Vec<_> = self.adj.iter().map(|a| a.iter().filter(|&&w| !active[w]).count()).collect();
        while let Some(i) = queue.pop_front() {
            if white[i] != 1 {
                continue;
            }
            let w = *self.adj[i].iter().find(|&&j| !active[j]).ok_or("inconsistent white degree")?;
            active[w] = true;
            queue.push_back(w);
            for &j in &self.adj[w] {
                white[j] -= 1;
                if active[j] && white[j] == 1 {
                    queue.push_back(j);
                }
            }
        }
        if active.contains(&false) {
            return Err("zero forcing stalled".into());
        }
        let mut lower = vec![[0; 3]; n];
        for (row, data) in lower.iter_mut().zip(tuple(&c["lower"], n)?) {
            for (p, x) in row.iter_mut().zip(tuple(data, 3)?) {
                *p = label(x)?;
                if *p > n as u64 * Rules::PRICE {
                    return Err("potential too large".into());
                }
            }
        }
        for &v in self.order.iter().rev() {
            let bounds = self.plans(v, &lower);
            if bounds.iter().zip(lower[v]).any(|(b, l)| l > b.cost) {
                return Err("invalid subtree lower bound".into());
            }
        }
        if lower[0][0] != price {
            return Err("optimality gap".into());
        }
        Ok(json!({"verdict":"optimal","cost":price,"certificate":c}))
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys = ["task", "edges", "costs", "certificate"];
    let t = Tree::read(d)?;
    match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys[..3])?;
            t.verify(&t.propose())
        }
        Some("verify") => {
            fields(d, &keys)?;
            t.verify(&d["certificate"])
        }
        _ => Err("expected search or verify".into()),
    }
}
