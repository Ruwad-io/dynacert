//! Upper semicontinuity of the entropy map on a promised synchronous quotient.
//! The selector must be constructed component by component before testing diamonds.
use super::{Graphs, Out, Rules, Subset, Work};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

type Mask = BTreeSet<usize>;

impl Graphs<'_> {
    // All possible images of the full relation state set on finite diagonal contexts.
    fn contexts(&self, reverse: bool, rules: &Rules, work: &mut Work) -> Result<Vec<Vec<Mask>>, String> {
        let n = self.out.len();
        let mut arcs = vec![vec![]; n];
        for (u, row) in self.out.iter().enumerate() {
            for &(_, v, a) in row {
                if self.comp[u] != self.comp[v] {
                    continue;
                }
                let (i, j) = if reverse { (v, u) } else { (u, v) };
                arcs[i].push((j, a));
            }
        }
        let full: Mask = (0..self.size).collect();
        let mut masks = vec![vec![full]; n];
        let mut todo: VecDeque<_> = (0..n).map(|i| (i, 0)).collect();
        let mut count = n;
        while let Some((u, index)) = todo.pop_front() {
            for &(v, a) in &arcs[u] {
                let edges = self.relation.get(&(a, a)).ok_or("missing diagonal")?;
                work.spend(edges.len() + masks[v].len())?;
                let mut m = Mask::new();
                for &(i, j) in edges {
                    let (p, q) = if reverse { (j, i) } else { (i, j) };
                    if masks[u][index].contains(&p) {
                        m.insert(q);
                    }
                }
                if !masks[v].contains(&m) {
                    count += 1;
                    if count > rules.states {
                        return Err("context limit exceeded".into());
                    }
                    todo.push_back((v, masks[v].len()));
                    masks[v].push(m);
                }
            }
        }
        Ok(masks)
    }

    pub(super) fn selector(&self, rules: &Rules, work: &mut Work) -> Result<Out, String> {
        let left = self.contexts(false, rules, work)?;
        let right = self.contexts(true, rules, work)?;
        let mut ids = BTreeMap::new();
        let mut todo = VecDeque::new();
        // One component of the deterministic state per possible left context.
        for (u, masks) in left.iter().enumerate() {
            let sets: Vec<Subset> = masks.iter().map(|m| m.iter().map(|&q| (u, q, false)).collect()).collect();
            let key = (u, sets);
            ids.insert(key.clone(), u);
            todo.push_back(key);
        }
        let mut out = vec![];
        while let Some((u, sets)) = todo.pop_front() {
            let mut row = vec![];
            for &edge @ (id, v, a) in &self.out[u] {
                work.spend(1)?;
                if self.comp[u] != self.comp[v] {
                    continue;
                }
                let mut next = Vec::new();
                let mut allowed = false;
                for set in &sets {
                    let t = self.advance(set, edge, work)?;
                    for mask in &right[v] {
                        work.spend(t.len() + 1)?;
                        if !t.iter().any(|&(w, q, lt)| w == v && lt && mask.contains(&q)) {
                            allowed = true;
                            break;
                        }
                    }
                    next.push(t);
                }
                if !allowed {
                    continue;
                }
                let key = (v, next);
                let j = ids.len();
                if j >= rules.states {
                    return Err("selector state limit exceeded".into());
                }
                let dest = *ids.entry(key.clone()).or_insert_with(|| {
                    todo.push_back(key);
                    j
                });
                row.push((id, dest, a));
            }
            out.push(row);
        }
        Ok(out)
    }
}

type State = (usize, usize, usize);
type Pair = (State, State, bool);
type Step = (usize, usize, usize);

// Both copies of the selector take the same first edge. The two relation
// readings may choose their states independently even on parallel arcs.
fn successors(g: &Graphs<'_>, c: &Out, (l, r, diff): Pair, work: &mut Work) -> Result<Vec<(Pair, Step)>, String> {
    let mut result = vec![];
    for &(id, x, a) in &c[l.0] {
        work.spend(1)?;
        for &(j, y, b) in &c[l.1] {
            work.spend(1)?;
            let Some(first) = g.relation.get(&(a, b)) else { continue };
            for &(k, z, h) in &c[r.1] {
                work.spend(1)?;
                let Some(second) = g.relation.get(&(a, h)) else { continue };
                for &(i, t) in first {
                    work.spend(1)?;
                    if i != l.2 {
                        continue;
                    }
                    for &(p, q) in second {
                        work.spend(1)?;
                        if p == r.2 {
                            result.push((((x, y, t), (x, z, q), diff || j != k), (id, j, k)));
                        }
                    }
                }
            }
        }
    }
    Ok(result)
}

fn find(g: &Graphs<'_>, c: &Out, rules: &Rules, work: &mut Work) -> Result<Option<Vec<Step>>, String> {
    let n = c.len();
    let count = n.checked_mul(n).and_then(|v| v.checked_mul(g.size)).ok_or("product overflow")?;
    work.spend(count)?;
    let mut cyclic = false;
    for x in 0..n {
        for y in 0..n {
            for h in 0..g.size {
                let base = (x, y, h);
                let start = (base, base, false);
                let mut prev = BTreeMap::from([(start, (start, (0, 0, 0)))]);
                let mut todo = VecDeque::from([start]);
                while let Some(u) = todo.pop_front() {
                    for (v, step) in successors(g, c, u, work)? {
                        if v == start {
                            cyclic = true;
                        }
                        if v == (base, base, true) {
                            let mut path = vec![step];
                            let mut cur = u;
                            while cur != start {
                                let (p, e) = prev[&cur];
                                path.push(e);
                                cur = p;
                            }
                            path.reverse();
                            return Ok(Some(path));
                        }
                        if prev.len() >= rules.states {
                            return Err("square search state limit exceeded".into());
                        }
                        prev.entry(v).or_insert_with(|| {
                            todo.push_back(v);
                            (u, step)
                        });
                    }
                }
            }
        }
    }
    if !cyclic {
        return Err("empty selected relation".into());
    }
    Ok(None)
}

pub(super) fn decide(g: &Graphs<'_>, d: &Value, rules: &Rules, work: &mut Work) -> Result<Value, String> {
    let c = g.selector(rules, work)?;
    let diamond = find(g, &c, rules, work)?;
    let cert = json!({"selector":c,"diamond":diamond});
    match d["task"].as_str() {
        Some("search") => (),
        Some("verify") if d["certificate"] == cert => (),
        Some("verify") => return Err("certificate differs from reconstruction".into()),
        _ => return Err("task must be search or verify".into()),
    }
    Ok(
        json!({"scope":"entropy_map_given_sofic_equivalence","upper_semicontinuous":diamond.is_none(),"certificate":cert}),
    )
}
