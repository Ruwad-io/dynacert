//! Relative certificate by quasi-homogeneous blow-up (THEORIE-RZ, part I,
//! theorem REL-1 and proposition REL-2).
//!
//! Problem: near a degenerate point (here the origin), Φ vanishes; no **absolute** bound Φ ≥ e > 0 exists, and
//! a judge with absolute error e fails on a whole neighbourhood. Remedy: blow up, then divide exactly.
//! Three steps, all exact (no floating point):
//! 1. Weighted substitution, chart (k, ±): x_k = ±s^{w_k}, x_i = s^{w_i} X_i (i ≠ k), s ∈ [0, s0], |X_i| ≤ 1.
//!    s stays **a single** variable (relaxing s² into a free parameter breaks the cancellations: failure of
//!    an earlier prototype, eclate63.py).
//! 2. Division by s^m, m = smallest weighted degree Σ w_i α_i of the monomials of Φ (the same in every chart).
//! 3. Bernstein judge (`verdict::positive_auto`) on the quotient Q = Φ / s^m.
//! If Q > 0 on every chart: Φ(x) ≥ q_min · ρ_w(x)^m for 0 < ρ_w(x) ≤ s0, where ρ_w(x) = max_k |x_k|^{1/w_k}.
//!
//! Stop criterion (requested by the renormalisation work): P(X) = Q(0, X) is the quasi-homogeneous principal part, read
//! on the exceptional divisor s = 0. If a certified lower bound of P exceeds a certified upper bound of |Q − P| on the
//! chart, Q > 0 is proved by the principal part alone ("stop" = true): no need to blow up further.
//! Written on 2026-12-20. Statements: AI-written proof, not yet reviewed.
use crate::bernstein::{lower_bound_inf, Prepare};
use crate::poly::{BoxDomain, Poly};
use crate::verdict::{positive_auto, Issue};
use rug::Rational;
use serde_json::{json, Value};

/// Chart (k, sign) of the blow-up: variables (s, X_i for i ≠ k).
#[derive(Clone, Debug)]
pub struct Chart {
    pub k: usize,
    pub positive: bool,
    /// quotient Q(s, X) = Φ / s^m in this chart
    pub q: Poly<Rational>,
    /// principal part P(X) = Q(0, X) (polynomial in the X only; constant if n = 1)
    pub p: Poly<Rational>,
    /// remainder R = Q − P (terms of degree ≥ 1 in s)
    pub r: Poly<Rational>,
}

/// Multi-indices → `Poly` storage (last variable fastest).
fn multi(deg: &[usize], mut idx: usize) -> Vec<usize> {
    let mut e = vec![0; deg.len()];
    for i in (0..deg.len()).rev() {
        e[i] = idx % (deg[i] + 1);
        idx /= deg[i] + 1;
    }
    e
}
fn rank(deg: &[usize], e: &[usize]) -> usize {
    e.iter().zip(deg).fold(0, |a, (k, d)| a * (d + 1) + k)
}

/// Weighted order m = min Σ w_i α_i over the non-zero monomials; None if Φ = 0.
pub fn order(phi: &Poly<Rational>, w: &[usize]) -> Option<usize> {
    phi.c
        .iter()
        .enumerate()
        .filter(|(_, c)| c.cmp0() != std::cmp::Ordering::Equal)
        .map(|(i, _)| multi(&phi.deg, i).iter().zip(w).map(|(a, wi)| a * wi).sum())
        .min()
}

/// Build the chart (k, ±): exact substitution then division by s^m.
pub fn chart(phi: &Poly<Rational>, w: &[usize], k: usize, positive: bool, m: usize) -> Chart {
    let n = phi.nvars();
    let dmax: usize = phi
        .c
        .iter()
        .enumerate()
        .filter(|(_, c)| c.cmp0() != std::cmp::Ordering::Equal)
        .map(|(i, _)| multi(&phi.deg, i).iter().zip(w).map(|(a, wi)| a * wi).sum::<usize>())
        .max()
        .unwrap();
    let mut deg = vec![dmax - m];
    deg.extend((0..n).filter(|&i| i != k).map(|i| phi.deg[i]));
    let mut q = Poly::<Rational>::zeros(deg.clone());
    for (i, c) in phi.c.iter().enumerate() {
        if c.cmp0() == std::cmp::Ordering::Equal {
            continue;
        }
        let a = multi(&phi.deg, i);
        let ds: usize = a.iter().zip(w).map(|(ai, wi)| ai * wi).sum::<usize>() - m;
        let mut e = vec![ds];
        e.extend((0..n).filter(|&j| j != k).map(|j| a[j]));
        let sign = if !positive && a[k] % 2 == 1 { -1 } else { 1 };
        let j = rank(&deg, &e);
        q.c[j] += Rational::from(c * sign);
    }
    // P = Q(0, X): slice s⁰; R = Q − P
    let mut degp = deg.clone();
    degp[0] = 0;
    let mut p = Poly::<Rational>::zeros(degp.clone());
    let mut r = q.clone();
    for (i, c) in q.c.iter().enumerate() {
        let e = multi(&deg, i);
        if e[0] == 0 {
            p.c[rank(&degp, &e)] = c.clone();
            r.c[i] = Rational::new();
        }
    }
    Chart { k, positive, q, p, r }
}

fn neg(p: &Poly<Rational>) -> Poly<Rational> {
    Poly { deg: p.deg.clone(), c: p.c.iter().map(|x| Rational::from(-x)).collect() }
}

#[derive(Debug)]
pub struct ChartReport {
    pub name: String,
    pub outcome: Issue,
    /// certified lower bound of P on the divisor (X ∈ [−1, 1]^{n−1})
    pub principal_margin: Rational,
    /// certified upper bound of |Q − P| on [0, s0] × [−1, 1]^{n−1}
    pub max_remainder: Rational,
    /// principal_margin > max_remainder: Q > 0 proved by the principal part alone
    pub stop: bool,
}

#[derive(Debug)]
pub struct Report {
    pub order: usize,
    pub charts: Vec<ChartReport>,
    /// every chart proved
    pub proved: bool,
}

/// Relative certificate of Φ > 0 on the weighted neighbourhood {0 < ρ_w(x) ≤ s0} (THEORIE-RZ, REL-2).
pub fn certify(
    phi: &Poly<Rational>,
    w: &[usize],
    s0: &Rational,
    depth: usize,
    exact_depth: usize,
) -> Result<Report, String> {
    let n = phi.nvars();
    if w.len() != n || w.contains(&0) {
        return Err("weights: one integer ≥ 1 per variable".into());
    }
    if s0.cmp0() != std::cmp::Ordering::Greater {
        return Err("s0 > 0 expected".into());
    }
    let m = order(phi, w).ok_or("Φ = 0: nothing to certify")?;
    let mut charts = vec![];
    for k in 0..n {
        for positive in [true, false] {
            let c = chart(phi, w, k, positive, m);
            let mut b: BoxDomain = vec![(Rational::new(), s0.clone())];
            b.extend((1..n).map(|_| (Rational::from(-1), Rational::from(1))));
            let (ri, re) = positive_auto(&c.q, &b, depth, exact_depth);
            let outcome = re.map_or(ri.outcome, |r| r.outcome);
            // P has degree 0 in s: its lower bound on the whole box is the one on the divisor s = 0
            let margin = if n == 1 { c.p.c[0].clone() } else { lower_bound_inf(&Prepare::new(&c.p), &b, depth) };
            let rmin = lower_bound_inf(&Prepare::new(&c.r), &b, depth);
            let rmax = -lower_bound_inf(&Prepare::new(&neg(&c.r)), &b, depth);
            let remainder = if Rational::from(-&rmin) > rmax { -rmin } else { rmax };
            let stop = margin > remainder;
            charts.push(ChartReport {
                name: format!("x{}{}", k + 1, if positive { "+" } else { "-" }),
                outcome,
                principal_margin: margin,
                max_remainder: remainder,
                stop,
            });
        }
    }
    let proved = charts.iter().all(|c| c.outcome == Issue::Proved || c.stop);
    Ok(Report { order: m, charts, proved })
}

/// Dense polynomial as JSON: {"deg": [d1, …, dn], "monomials": [[[e1, …, en], "p/q"], …]}.
pub fn poly_json(v: &Value) -> Result<Poly<Rational>, String> {
    let deg: Vec<usize> = v["deg"]
        .as_array()
        .ok_or("deg missing")?
        .iter()
        .map(|d| d.as_u64().map(|d| d as usize).ok_or("unreadable degree"))
        .collect::<Result<_, _>>()?;
    let mut mon = vec![];
    for t in v["monomials"].as_array().ok_or("monomials missing")? {
        let e: Vec<usize> = t[0]
            .as_array()
            .ok_or("exponents")?
            .iter()
            .map(|k| k.as_u64().map(|k| k as usize).ok_or("unreadable exponent"))
            .collect::<Result<_, _>>()?;
        if e.len() != deg.len() || e.iter().zip(&deg).any(|(a, d)| a > d) {
            return Err("exponent outside the declared degree".into());
        }
        mon.push((e, crate::api::q(&t[1])?));
    }
    Ok(Poly::from_monomials(deg, &mon))
}

pub fn report_json(r: &Report) -> Value {
    let outcome = |i: &Issue| match i {
        Issue::Proved => json!("proved"),
        Issue::NotConcluded => json!("not_concluded"),
        Issue::False { witness } => json!({"false": witness.iter().map(|x| x.to_string()).collect::<Vec<_>>()}),
    };
    json!({
        "order": r.order,
        "proved": r.proved,
        "charts": r.charts.iter().map(|c| json!({"chart": c.name, "outcome": outcome(&c.outcome),
            "principal_margin": c.principal_margin.to_string(), "max_remainder": c.max_remainder.to_string(), "stop": c.stop})).collect::<Vec<_>>(),
        "conclusion": if r.proved { "Φ(x) > 0 for 0 < ρ_w(x) ≤ s0, and Φ ≥ (min of the quotients)·ρ_w^order (THEORIE-RZ, REL-2)" } else { "not concluded" },
    })
}
