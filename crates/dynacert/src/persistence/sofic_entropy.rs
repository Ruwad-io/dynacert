//! Exact growth matrix of minimal loop representatives. The mathematical input
//! promise is a synchronous SOFIC EQUIVALENCE relation on the source labels.
//! Its validity is not inferred from finite test words. See SOFIC_ENTROPY.md.
use crate::graph::scc;
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

struct Rules {
    vertices: usize,
    edges: usize,
    states: usize,
    steps: usize,
}
impl Rules {
    fn standard() -> Self {
        Self { vertices: 512, edges: 16384, states: 16384, steps: 16_000_000 }
    }
}
struct Work(usize);
impl Work {
    fn spend(&mut self, n: usize) -> Result<(), String> {
        self.0 = self.0.checked_sub(n).ok_or("automaton work limit exceeded")?;
        Ok(())
    }
}
type Relation = BTreeMap<(u64, u64), Vec<(usize, usize)>>;
type Out = Vec<Vec<(usize, usize, u64)>>;
type Subset = BTreeSet<(usize, usize, bool)>;

fn label(v: &Value) -> Result<u64, String> {
    v.as_u64().ok_or_else(|| "unsigned label expected".into())
}
fn node(v: &Value, n: usize) -> Result<usize, String> {
    usize::try_from(label(v)?).ok().filter(|&i| i < n).ok_or_else(|| "vertex outside graph".into())
}
fn rows(v: &Value, width: usize, limit: usize) -> Result<&Vec<Value>, String> {
    v.as_array()
        .filter(|r| {
            !r.is_empty() && r.len() <= limit && r.iter().all(|e| e.as_array().is_some_and(|a| a.len() == width))
        })
        .ok_or_else(|| "invalid edge list".into())
}

// The first repeated vertex of this deterministic walk supplies a based loop.
fn based_loop(start: usize, out: &Out, component: &[usize]) -> (usize, Vec<u64>) {
    let mut history = BTreeMap::new();
    let mut labels = Vec::new();
    let mut i = start;
    loop {
        if let Some(first) = history.insert(i, labels.len()) {
            return (i, labels.split_off(first));
        }
        let &(_, j, a) = out[i].iter().find(|e| component[e.1] == component[i]).expect("cyclic SCC");
        labels.push(a);
        i = j;
    }
}

fn tails(word: &[u64], n: usize, r: &Relation, reverse: bool, work: &mut Work) -> Result<BTreeSet<usize>, String> {
    let mut states: BTreeSet<_> = (0..n).collect();
    for _ in 0..n {
        let prev = states.clone();
        for t in 0..word.len() {
            let a = word[if reverse { word.len() - 1 - t } else { t }];
            let mut next = BTreeSet::new();
            let arcs = r.get(&(a, a)).ok_or("diagonal tail is missing")?;
            work.spend(arcs.len())?;
            for &(i, j) in arcs {
                let (u, v) = if reverse { (j, i) } else { (i, j) };
                if states.contains(&u) {
                    next.insert(v);
                }
            }
            states = next;
        }
        if states == prev {
            break;
        }
    }
    if states.is_empty() {
        return Err("empty diagonal tail".into());
    }
    Ok(states)
}

struct Graphs<'a> {
    out: &'a Out,
    comp: &'a [usize],
    relation: &'a Relation,
    size: usize,
}

mod frequency;
mod mme;
mod usc;

enum Mode {
    Entropy,
    Usc,
    Mme,
    Frequency,
}
pub(crate) fn frequency_json(d: &Value) -> Result<Value, String> {
    run(d, Mode::Frequency)
}
pub(crate) fn mme_json(d: &Value) -> Result<Value, String> {
    run(d, Mode::Mme)
}
pub(crate) fn usc_json(d: &Value) -> Result<Value, String> {
    run(d, Mode::Usc)
}
impl Graphs<'_> {
    fn advance(&self, set: &Subset, (a, base, s): (usize, usize, u64), work: &mut Work) -> Result<Subset, String> {
        let mut next = Subset::new();
        for &(v, q, lt) in set {
            for &(b, y, t) in &self.out[v] {
                work.spend(1)?;
                if self.comp[y] != self.comp[base] || (!lt && b > a) {
                    continue;
                }
                if let Some(arcs) = self.relation.get(&(s, t)) {
                    work.spend(arcs.len())?;
                    for &(i, j) in arcs {
                        if q == i {
                            next.insert((y, j, lt || b < a));
                        }
                    }
                }
            }
        }
        Ok(next)
    }

    fn block(&self, start: usize, rules: &Rules, work: &mut Work) -> Result<Value, String> {
        let (base, word) = based_loop(start, self.out, self.comp);
        let left = tails(&word, self.size, self.relation, false, work)?;
        let right = tails(&word, self.size, self.relation, true, work)?;
        let initial: Subset = left.iter().map(|&q| (base, q, false)).collect();
        let first = (base, initial);
        let mut ids = BTreeMap::from([(first.clone(), 0)]);
        let mut queue = VecDeque::from([first]);
        let mut edges = Vec::new();
        let mut accept = Vec::new();
        while let Some((u, set)) = queue.pop_front() {
            let id = edges.len();
            if u == base && !set.iter().any(|&(v, q, lt)| v == base && lt && right.contains(&q)) {
                accept.push(id);
            }
            let mut row = Vec::new();
            for &(a, x, s) in &self.out[u] {
                work.spend(1)?;
                if self.comp[x] != self.comp[base] {
                    continue;
                }
                let next = self.advance(&set, (a, x, s), work)?;
                let key = (x, next);
                let to = if let Some(&j) = ids.get(&key) {
                    j
                } else {
                    let j = ids.len();
                    if j >= rules.states {
                        return Err("determinization state limit exceeded".into());
                    }
                    ids.insert(key.clone(), j);
                    queue.push_back(key);
                    j
                };
                row.push(to);
            }
            edges.push(row);
        }
        // All states are reachable. Discard those from which no final state can be reached.
        let mut pred = vec![Vec::new(); edges.len()];
        for (i, row) in edges.iter().enumerate() {
            for &j in row {
                pred[j].push(i);
            }
        }
        let mut keep = vec![false; edges.len()];
        let mut todo = accept.clone();
        while let Some(j) = todo.pop() {
            if !keep[j] {
                keep[j] = true;
                todo.extend_from_slice(&pred[j]);
            }
        }
        let mut order = Vec::new();
        let mut size = 0;
        for &yes in &keep {
            order.push(size);
            size += usize::from(yes);
        }
        let matrix: Vec<Vec<usize>> = edges
            .iter()
            .enumerate()
            .filter(|(i, _)| keep[*i])
            .map(|(_, row)| row.iter().filter(|&&j| keep[j]).map(|&j| order[j]).collect())
            .collect();
        let (scc_id, sizes) = scc(&matrix);
        let cyclic = matrix.iter().enumerate().any(|(i, row)| sizes[scc_id[i]] > 1 || row.contains(&i));
        if !cyclic {
            return Err("no unbounded accepted language on this component".into());
        }
        // An irreducible multigraph has spectral radius > 1 exactly when it branches.
        let positive =
            matrix.iter().enumerate().any(|(i, row)| row.iter().filter(|&&j| scc_id[j] == scc_id[i]).count() > 1);
        let finals: Vec<_> = accept.iter().map(|&i| order[i]).collect();
        Ok(json!({"base":base,"tail_labels":word,"successors":matrix,"finals":finals,"positive":positive}))
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    run(d, Mode::Entropy)
}
fn run(d: &Value, mode: Mode) -> Result<Value, String> {
    let rules = Rules::standard();
    let mut work = Work(rules.steps);
    let size = |name: &str| {
        d[name]
            .as_u64()
            .filter(|&n| n > 0 && n <= rules.vertices as u64)
            .map(|n| n as usize)
            .ok_or("invalid vertex count")
    };
    let n = size("vertices")?;
    let m = size("relation_vertices")?;
    let mut out: Out = vec![vec![]; n];
    let mut adj = vec![vec![]; n];
    for (id, e) in rows(&d["source"], 3, rules.edges)?.iter().enumerate() {
        let (i, j) = (node(&e[0], n)?, node(&e[1], n)?);
        adj[i].push(j);
        out[i].push((id, j, label(&e[2])?));
    }
    let mut r = Relation::new();
    for e in rows(&d["relation"], 4, rules.edges)? {
        r.entry((label(&e[2])?, label(&e[3])?)).or_default().push((node(&e[0], m)?, node(&e[1], m)?));
    }
    let (comp, sizes) = scc(&adj);
    let graphs = Graphs { out: &out, comp: &comp, relation: &r, size: m };
    match mode {
        Mode::Frequency => return frequency::decide(&graphs, d, &rules, &mut work),
        Mode::Mme => return mme::decide(&graphs, d, &rules, &mut work),
        Mode::Usc => return usc::decide(&graphs, d, &rules, &mut work),
        Mode::Entropy => (),
    }
    let mut seen = BTreeSet::new();
    let mut blocks = Vec::new();
    for i in 0..n {
        if (sizes[comp[i]] > 1 || adj[i].contains(&i)) && seen.insert(comp[i]) {
            blocks.push(graphs.block(i, &rules, &mut work)?);
        }
    }
    if blocks.is_empty() {
        return Err("empty source".into());
    }
    let positive = blocks.iter().any(|b| b["positive"] == true);
    let certificate = json!({"blocks":blocks});
    match d["task"].as_str() {
        Some("search") => (),
        Some("verify") if d["certificate"] == certificate => (),
        Some("verify") => return Err("automaton witness differs from reconstruction".into()),
        _ => return Err("task must be search or verify".into()),
    }
    Ok(json!({"scope":"representative_growth_given_sofic_equivalence","verdict":"proved",
           "positive":positive,"certificate":certificate}))
}
