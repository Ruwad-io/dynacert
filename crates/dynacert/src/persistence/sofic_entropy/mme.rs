//! Count ergodic maximal measures, conditional on a synchronous equivalence.
//! Every graph retained here is irreducible. See SOFIC_MME.md.
use super::{scc, Graphs, Out, Rules, Work};
use crate::analysis::collatz_wielandt;
use rug::{ops::Pow, Integer, Rational};
use serde_json::{json, Value};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

fn components(out: &Out) -> Vec<Vec<usize>> {
    let adj: Vec<Vec<_>> = out.iter().map(|row| row.iter().map(|e| e.1).collect()).collect();
    let (comp, sizes) = scc(&adj);
    let mut groups = vec![vec![]; sizes.len()];
    for (i, &c) in comp.iter().enumerate() {
        if sizes[c] > 1 || adj[i].contains(&i) {
            groups[c].push(i);
        }
    }
    groups.retain(|v| !v.is_empty());
    groups
}

fn restrict(out: &Out, vertices: &[usize]) -> Out {
    let ids: BTreeMap<_, _> = vertices.iter().copied().enumerate().map(|(i, v)| (v, i)).collect();
    vertices.iter().map(|&u| out[u].iter().filter_map(|&(e, v, a)| Some((e, *ids.get(&v)?, a))).collect()).collect()
}

// Every finite path of a must have a synchronous reading against some path of b.
// Each extends in a, and the compatible bi-infinite reading follows by compactness.
fn included(g: &Graphs<'_>, a: &Out, b: &Out, rules: &Rules, work: &mut Work) -> Result<bool, String> {
    work.spend(a.len().saturating_mul(b.len()).saturating_mul(g.size))?;
    let full: BTreeSet<_> = (0..b.len()).flat_map(|i| (0..g.size).map(move |q| (i, q))).collect();
    let mut todo: VecDeque<_> = (0..a.len()).map(|i| (i, full.clone())).collect();
    let mut seen: BTreeSet<_> = todo.iter().cloned().collect();
    while let Some((u, set)) = todo.pop_front() {
        for &(_, v, x) in &a[u] {
            let mut next = BTreeSet::new();
            for &(i, q) in &set {
                work.spend(b[i].len())?;
                for &(_, j, y) in &b[i] {
                    if let Some(arcs) = g.relation.get(&(x, y)) {
                        work.spend(arcs.len())?;
                        for &(p, r) in arcs {
                            if p == q {
                                next.insert((j, r));
                            }
                        }
                    }
                }
            }
            if next.is_empty() {
                return Ok(false);
            }
            let key = (v, next);
            if seen.insert(key.clone()) {
                if seen.len() > rules.states {
                    return Err("image inclusion state limit exceeded".into());
                }
                todo.push_back(key);
            }
        }
    }
    Ok(true)
}

fn cover(g: &Graphs<'_>, source: &Out, rules: &Rules, work: &mut Work) -> Result<Out, String> {
    let local = Graphs { out: source, comp: &vec![0; source.len()], relation: g.relation, size: g.size };
    let selector = local.selector(rules, work)?;
    for vertices in components(&selector) {
        let candidate = restrict(&selector, &vertices);
        if included(g, source, &candidate, rules, work)? {
            return Ok(candidate);
        }
    }
    Err("no surjective component of the selector".into())
}

struct Radius {
    n: usize,
    bound: usize,
    lo: Rational,
    hi: Rational,
}
impl Radius {
    fn new(out: &Out, work: &mut Work) -> Result<Self, String> {
        let n = out.len();
        let bound = out.iter().map(Vec::len).max().unwrap();
        if out.iter().all(|row| row.len() == bound) {
            return Ok(Self { n, bound, lo: bound.into(), hi: bound.into() });
        }
        work.spend(n.saturating_mul(n).saturating_mul(2000))?;
        let mut matrix = vec![vec![0; n]; n];
        for (i, row) in out.iter().enumerate() {
            for &(_, j, _) in row {
                matrix[i][j] += 1;
            }
        }
        let (lo, hi) = collatz_wielandt(&matrix);
        Ok(Self { n, bound, lo, hi })
    }

    fn compare(&self, b: &Self, work: &mut Work) -> Result<Ordering, String> {
        if self.hi < b.lo {
            return Ok(Ordering::Less);
        }
        if self.lo > b.hi {
            return Ok(Ordering::Greater);
        }
        if self.hi == self.lo && b.hi == b.lo {
            return Ok(Ordering::Equal);
        }
        // Nonzero integral discriminant of the square-free part of the
        // product of characteristic polynomials. All root distances <= 2U.
        let n = self.n + b.n;
        let exp = n * (n - 1) / 2;
        work.spend(exp)?;
        let scale = Integer::from(2 * self.bound.max(b.bound)).pow(exp as u32);
        let width = Rational::from((&self.hi).max(&b.hi) - (&self.lo).min(&b.lo));
        if width * scale < 1 {
            Ok(Ordering::Equal)
        } else {
            Err("inconclusive Perron comparison".into())
        }
    }
}

pub(super) struct Presentation {
    pub(super) sources: Vec<Vec<usize>>,
    pub(super) covers: Vec<Out>,
}
pub(super) fn present(g: &Graphs<'_>, rules: &Rules, work: &mut Work) -> Result<Presentation, String> {
    let sources = components(g.out);
    if sources.is_empty() {
        return Err("empty source".into());
    }
    let mut covers = Vec::new();
    for vertices in &sources {
        covers.push(cover(g, &restrict(g.out, vertices), rules, work)?);
    }
    Ok(Presentation { sources, covers })
}

pub(super) fn decide(g: &Graphs<'_>, d: &Value, rules: &Rules, work: &mut Work) -> Result<Value, String> {
    let Presentation { sources, covers } = present(g, rules, work)?;
    let mut top = vec![0];
    if covers.len() > 1 {
        let mut best = Radius::new(&covers[0], work)?;
        for (i, c) in covers.iter().enumerate().skip(1) {
            let radius = Radius::new(c, work)?;
            match radius.compare(&best, work)? {
                Ordering::Less => continue,
                Ordering::Greater => {
                    best = radius;
                    top.clear();
                }
                Ordering::Equal => (),
            }
            top.push(i);
        }
    }
    let mut groups: Vec<Vec<usize>> = Vec::new();
    'next: for i in top {
        for group in &mut groups {
            let (a, b) = (&covers[i], &covers[group[0]]);
            if included(g, a, b, rules, work)? && included(g, b, a, rules, work)? {
                group.push(i);
                continue 'next;
            }
        }
        groups.push(vec![i]);
    }
    let count = groups.len();
    let certificate = json!({"source_components":sources,"covers":covers,"maximal_image_classes":groups});
    match d["task"].as_str() {
        Some("search") => (),
        Some("verify") if d["certificate"] == certificate => (),
        Some("verify") => return Err("maximal measure witness differs from reconstruction".into()),
        _ => return Err("task must be search or verify".into()),
    }
    Ok(json!({"scope":"ergodic_mme_given_sofic_equivalence","verdict":"proved",
        "ergodic_mme_count":count,"unique":count==1,"certificate":certificate}))
}
