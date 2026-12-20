//! Three-outcome verdict on a box: "proved" (p > 0 everywhere), "not concluded", "false" (exact witness p ≤ 0).
//!
//! Invariants:
//! - intervals never validate wrongly and never conclude "false";
//! - "false" requires exact arithmetic and a witness (vertex of a cell where p ≤ 0);
//! - `auto` mode re-runs in exact arithmetic only the cells left open (fallback per cell).
use crate::arith::Num;
use crate::bernstein::{vertices, Prepare};
use crate::poly::{BoxDomain, Poly};
use rug::Rational;
use std::sync::atomic::{AtomicUsize, Ordering};

#[derive(Clone, Debug, PartialEq)]
pub enum Issue {
    Proved,
    NotConcluded,
    False { witness: Vec<Rational> },
}

/// Test of a single cell, without subdivision.
pub fn cell<N: Num>(pr: &Prepare<N>, b: &BoxDomain) -> Issue {
    let q = pr.coefficients(b);
    if q.c.iter().all(|x| x.pos()) {
        return Issue::Proved;
    }
    if N::EXACT {
        for (idx, choice) in vertices(&q.deg) {
            if q.c[idx].nonpos() {
                let witness =
                    b.iter().zip(&choice).map(|((lo, hi), &c)| if c { hi.clone() } else { lo.clone() }).collect();
                return Issue::False { witness };
            }
        }
    }
    Issue::NotConcluded
}

/// Split the box in two along the axis that maximises width × degree.
pub fn split(b: &BoxDomain, deg: &[usize]) -> (BoxDomain, BoxDomain) {
    let axis = (0..b.len())
        .max_by(|&i, &j| {
            let wi = Rational::from(&b[i].1 - &b[i].0) * deg[i].max(1) as u32;
            let wj = Rational::from(&b[j].1 - &b[j].0) * deg[j].max(1) as u32;
            wi.cmp(&wj)
        })
        .unwrap();
    let mid_ = Rational::from(&b[axis].0 + &b[axis].1) / 2u32;
    let mut g = b.clone();
    let mut d = b.clone();
    g[axis].1 = mid_.clone();
    d[axis].0 = mid_;
    (g, d)
}

#[derive(Debug)]
pub struct Report {
    /// Proved, False (first witness found), or NotConcluded (remaining cells in `remaining`)
    pub outcome: Issue,
    pub cells_tested: usize,
    pub remaining: Vec<BoxDomain>,
}

/// Recursive parallel subdivision (rayon) down to depth `depth`.
pub fn positive<N: Num>(pr: &Prepare<N>, b: &BoxDomain, depth: usize) -> Report {
    let counter = AtomicUsize::new(0);
    let (false_, remaining) = rec(pr, b.clone(), depth, &counter);
    let outcome = match false_ {
        Some(t) => Issue::False { witness: t },
        None if remaining.is_empty() => Issue::Proved,
        None => Issue::NotConcluded,
    };
    Report { outcome, cells_tested: counter.into_inner(), remaining }
}

fn rec<N: Num>(
    pr: &Prepare<N>,
    b: BoxDomain,
    depth: usize,
    n: &AtomicUsize,
) -> (Option<Vec<Rational>>, Vec<BoxDomain>) {
    n.fetch_add(1, Ordering::Relaxed);
    match cell(pr, &b) {
        Issue::Proved => (None, vec![]),
        Issue::False { witness } => (Some(witness), vec![]),
        Issue::NotConcluded if depth == 0 => (None, vec![b]),
        Issue::NotConcluded => {
            let (g, d) = split(&b, &pr.p.deg);
            let ((fg, mut rg), (fd, rd)) = rayon::join(|| rec(pr, g, depth - 1, n), || rec(pr, d, depth - 1, n));
            rg.extend(rd);
            (fg.or(fd), rg)
        }
    }
}

/// Auto mode: intervals first; only the cells left open are re-run in exact arithmetic (with `exact_depth`
/// extra subdivision levels).
pub fn positive_auto(p: &Poly<Rational>, b: &BoxDomain, depth: usize, exact_depth: usize) -> (Report, Option<Report>) {
    let pi: Prepare<crate::arith::Iv> = Prepare::new(p);
    let ri = positive(&pi, b, depth);
    if ri.remaining.is_empty() {
        return (ri, None);
    }
    let pq: Prepare<Rational> = Prepare::new(p);
    let mut tested = 0;
    let mut remaining = vec![];
    let mut false_ = None;
    for c in &ri.remaining {
        let r = positive(&pq, c, exact_depth);
        tested += r.cells_tested;
        if let Issue::False { witness } = r.outcome {
            false_ = Some(witness);
            break;
        }
        remaining.extend(r.remaining);
    }
    let outcome = match false_ {
        Some(t) => Issue::False { witness: t },
        None if remaining.is_empty() => Issue::Proved,
        None => Issue::NotConcluded,
    };
    (ri, Some(Report { outcome, cells_tested: tested, remaining }))
}
