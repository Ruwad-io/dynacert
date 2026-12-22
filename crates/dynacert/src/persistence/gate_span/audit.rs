//! Locate a false Boolean gate equation by adaptive reads of an alleged trace.
//! Precomputation uses the circuit alone. Replay uses only the supplied
//! gate and its arguments, after validating the input format.

use super::{fields, index, Gate};
use serde_json::{json, Value};

struct Audit<'a> {
    gates: Vec<Gate<()>>,
    claims: &'a [u8],
    output: usize,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    // Mismatch iff at least one of the selected arguments is wrong.
    Split,
    // A mismatch forces the selected argument to be wrong.
    Follow,
    // A constant, or two individually sensitive inputs that can cancel.
    Local,
}

struct Step {
    actual: bool,
    mode: Mode,
    edges: Vec<usize>,
    runs: usize,
}

impl Step {
    fn build(g: &Gate<()>, plan: &[Self]) -> Result<Self, String> {
        let actual = g.apply(|p| Ok(plan[p].actual))?;
        let mut ids = g.parents.clone();
        ids.dedup(); // At most two parents, always flip aliases together.
        let mut diff = [false; 4];
        for (m, bit) in diff.iter_mut().enumerate().take(1 << ids.len()).skip(1) {
            *bit = g.apply(|p| {
                let position = usize::from(p != ids[0]);
                Ok(plan[p].actual ^ (m >> position & 1 != 0))
            })? != actual;
        }
        let mut edges = Vec::new();
        let mode = if !diff[1] && !diff[2] && !diff[3] {
            Mode::Local
        } else if (diff[1] || diff[2]) && (ids.len() == 1 || diff[3]) {
            for (p, id) in ids.iter().enumerate() {
                if diff[1 << p] {
                    edges.push(*id);
                }
            }
            Mode::Split
        } else if diff[1] && diff[2] {
            edges = ids;
            Mode::Local
        } else {
            // With two controlling inputs either one is admissible.
            let p = if diff[1] {
                0
            } else if diff[2] {
                1
            } else {
                usize::from(plan[ids[1]].runs < plan[ids[0]].runs)
            };
            edges.push(ids[p]);
            Mode::Follow
        };
        let runs = 1 + edges
            .iter()
            .map(|&p| {
                let same = mode != Mode::Local && plan[p].mode == mode;
                plan[p].runs - usize::from(same)
            })
            .max()
            .unwrap_or(0);
        Ok(Self { actual, mode, edges, runs })
    }
}

const NONE: usize = usize::MAX;

// A region of Split gates ends at its first non-Split gates. Keep a
// path to a queried matching gate for each removed cone. All paths are
// in the original DAG, including paths that pass through shared vertices.
struct Cones {
    removed: Vec<usize>,
    removed_ids: Vec<usize>,
    parent: Vec<usize>,
    weight: Vec<usize>,
    order: Vec<usize>,
}

impl Cones {
    fn new(n: usize) -> Self {
        Self {
            removed: vec![NONE; n],
            removed_ids: Vec::new(),
            parent: vec![NONE; n],
            weight: vec![0; n],
            order: Vec::new(),
        }
    }

    fn reset(&mut self) {
        for j in self.removed_ids.drain(..) {
            self.removed[j] = NONE;
        }
    }

    fn collect(&mut self, plan: &[Step], root: usize) {
        for j in self.order.drain(..) {
            self.parent[j] = NONE;
        }
        self.parent[root] = root;
        self.order.push(root);
        let mut head = 0;
        while head < self.order.len() {
            let g = self.order[head];
            head += 1;
            self.weight[g] = 1;
            if plan[g].mode == Mode::Split {
                for &p in &plan[g].edges {
                    if self.removed[p] == NONE && self.parent[p] == NONE {
                        self.parent[p] = g;
                        self.order.push(p);
                    }
                }
            }
        }
    }

    // A spanning subtree gives a lower bound. If sharing makes the
    // real cone too large, repeat inside it. Each such move is to a
    // strict descendant. No claim has been read in this routine.
    fn pivot(&mut self, plan: &[Step], root: usize) -> Option<usize> {
        self.collect(plan, root);
        let n = self.order.len();
        if n == 1 {
            return None;
        }
        let low = n.div_ceil(4);
        loop {
            let mut choice = root;
            for &j in self.order.iter().rev() {
                if self.weight[j] >= low {
                    choice = j;
                    break;
                }
                self.weight[self.parent[j]] += self.weight[j];
            }
            debug_assert_ne!(self.order[0], choice);
            self.collect(plan, choice);
            if self.order.len() <= n - low {
                return Some(choice);
            }
        }
    }

    fn remove(&mut self) {
        for &j in &self.order {
            self.removed[j] = self.parent[j];
            self.removed_ids.push(j);
        }
    }

    fn path(&self, mut j: usize) -> Vec<usize> {
        let mut path = vec![j];
        while self.removed[j] != j {
            j = self.removed[j];
            path.push(j);
        }
        path.reverse();
        path
    }
}

// Err(i) asks the caller for one more bit. The only access to the
// alleged values during search is via wrong().
struct Probes<'a> {
    plan: Vec<Step>,
    claims: &'a [u8],
    used: Vec<bool>,
    read: Vec<usize>,
}

impl Probes<'_> {
    fn wrong(&mut self, i: usize) -> Result<bool, usize> {
        let c = self.claims[i];
        if c == b'?' {
            return Err(i);
        }
        if !self.used[i] {
            self.used[i] = true;
            self.read.push(i);
        }
        Ok(self.plan[i].actual != (c == b'1'))
    }

    // Only the two endpoint values matter. The path need not be monotone.
    fn bracket(&mut self, path: &[usize], first_wrong: bool) -> Result<usize, usize> {
        let (mut l, mut r) = (0, path.len() - 1);
        while l + 1 < r {
            let i = l + (r - l) / 2;
            if self.wrong(path[i])? == first_wrong {
                l = i;
            } else {
                r = i;
            }
        }
        Ok(path[l])
    }

    fn trace(&mut self, mut g: usize) -> Result<Option<usize>, usize> {
        if !self.wrong(g)? {
            return Ok(None);
        }
        let mut cones = Cones::new(self.plan.len());
        loop {
            match self.plan[g].mode {
                Mode::Split => {
                    cones.reset();
                    while let Some(p) = cones.pivot(&self.plan, g) {
                        if self.wrong(p)? {
                            g = p;
                        } else {
                            cones.remove();
                        }
                    }
                    if self.plan[g].mode == Mode::Split {
                        for i in 0..self.plan[g].edges.len() {
                            let p = self.plan[g].edges[i];
                            if self.wrong(p)? {
                                return self.bracket(&cones.path(p), false).map(Some);
                            }
                        }
                        return Ok(Some(g));
                    }
                }
                Mode::Follow => {
                    let mut path = vec![g];
                    while self.plan[g].mode == Mode::Follow {
                        g = self.plan[g].edges[0];
                        path.push(g);
                    }
                    if !self.wrong(g)? {
                        return self.bracket(&path, true).map(Some);
                    }
                }
                Mode::Local => {
                    let mut next = None;
                    for i in 0..self.plan[g].edges.len() {
                        let p = self.plan[g].edges[i];
                        if self.wrong(p)? {
                            next = Some(p);
                            break;
                        }
                    }
                    match next {
                        Some(p) => g = p,
                        None => return Ok(Some(g)),
                    }
                }
            }
        }
    }

    fn finish(&mut self, task: &Audit<'_>) -> Result<Option<usize>, usize> {
        let found = self.trace(task.output)?;
        if let Some(i) = found {
            self.wrong(i)?;
            for &p in &task.gates[i].parents {
                self.wrong(p)?;
            }
        }
        Ok(found)
    }
}

impl<'a> Audit<'a> {
    fn read(data: &'a Value) -> Result<Self, String> {
        fields(data, &["gates", "claims", "output", "certificate"])?;
        let rows = data["gates"].as_array().filter(|a| !a.is_empty()).ok_or("need a nonempty gate list")?;
        let n = rows.len();
        let claims = data["claims"]
            .as_str()
            .map(str::as_bytes)
            .filter(|s| s.len() == n && s.iter().all(|c| matches!(c, b'0' | b'1' | b'?')))
            .ok_or("need one bit or ? per gate")?;
        let output = data.get("output").map(|v| index(v, n)).transpose()?.unwrap_or(n - 1);
        let mut gates = Vec::with_capacity(n);
        for (i, row) in rows.iter().enumerate() {
            fields(row, &["table", "parents"])?;
            gates.push(Gate::read_rule(row, i, ())?);
        }
        Ok(Self { gates, claims, output })
    }

    fn check(&self, i: usize) -> Result<Value, String> {
        let g = self.gates.get(i).ok_or("invalid gate")?;
        let bit = |p: usize| match self.claims[p] {
            b'0' => Ok(false),
            b'1' => Ok(true),
            _ => Err("missing bit in the proposed local conflict".to_string()),
        };
        let observed = bit(i)?;
        let rule = g.apply(bit)?;
        if observed == rule {
            return Err("the indicated equation holds".into());
        }
        Ok(json!({"verdict":"false","certificate":{"gate":i},
                  "claimed_bit":u8::from(observed),"rule_bit":u8::from(rule)}))
    }

    fn search(&self) -> Result<Value, String> {
        let n = self.gates.len();
        let mut plan = Vec::with_capacity(n);
        for g in &self.gates {
            plan.push(Step::build(g, &plan)?);
        }
        let runs = plan[self.output].runs;
        let lg = (usize::BITS - (n - 1).leading_zeros()) as usize;
        let bound = runs.saturating_mul(4 * lg + 5).saturating_add(1).min(n);
        let mut probes = Probes { plan, claims: self.claims, used: vec![false; n], read: Vec::new() };
        let result = probes.finish(self);
        let (state, next, mut report) = match result {
            Ok(Some(i)) => ("conflict", None, self.check(i)?),
            Ok(None) => ("output_matches", None, json!({"verdict":"inconclusive"})),
            Err(i) => ("request", Some(i), json!({"verdict":"inconclusive"})),
        };
        if probes.read.len() + usize::from(next.is_some()) > bound {
            return Err("probe bound exceeded".into());
        }
        report["search"] = json!({"status":state, "next":next, "queries":probes.read,
                                  "runs":runs,"bound":bound});
        Ok(report)
    }
}

pub fn call_json(data: &Value) -> Result<Value, String> {
    let a = Audit::read(data)?;
    if let Some(cert) = data.get("certificate") {
        fields(cert, &["gate"])?;
        a.check(index(&cert["gate"], a.gates.len())?)
    } else {
        a.search()
    }
}
