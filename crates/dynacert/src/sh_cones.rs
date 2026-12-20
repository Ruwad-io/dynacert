//! Invariant cone field over a cell cover, time-τ version (THEORIE-SH §2 ter, Lemma SH-Kτ).
//!
//! Planes are read by their normal n in the chart n = (1, s, t). Over the time-τ graph of `sh_cells` (edge i → j when
//! φ_τ(C_i) meets C_j), each cell gets a box B_i of (s, t). Ψ(x) = Dφ_τ(x)^{−T} maps normals; it is enclosed once per
//! cell by integrating the adjoint system ẋ = X, Ψ̇ = −A(x)ᵀΨ, Ψ(0) = I (dimension 12, Lohner sets of `flow`).
//! Certificate (Lemma SH-Kτ′): for every edge i → j (loops included), the projective image of B_i by every
//! Ψ ∈ [Ψ_i] lies in the interior of B_j, and every box has a nonempty interior. Then the maximal invariant set has a
//! dominated splitting E^s ⊕ E^cu (dim E^s = 1) for φ_τ, flow invariant by uniqueness, and the normal of E^cu(y) lies
//! in B_j for every cell C_j ∋ y. Optional `exclude` boxes are removed first (the graph is then pruned to its
//! invariant part). The boxes are found by a heuristic (contracting rounds, then an increasing fixed point); the final
//! check is independent of the search.
use crate::algebra::{self as al, P};
use crate::arith::{Iv, Num};
use crate::flow::{integrate_, Issue as FIssue, Set};
use crate::sh_cells::{build_graph_tau, field_iv, parse_field, Cell, CellGraph, Grid};
use rayon::prelude::*;
use rug::Rational;
use serde_json::{json, Value};

/// Fixed settings (one value, one reason).
#[derive(Clone, Debug)]
pub struct Rules {
    /// subdivision of a box (k × k pieces) in the projective image: limits the interval wrapping
    pub split: usize,
    /// contracting rounds (replace B_j by the hull of its images) before the increasing fixed point: at most this many,
    /// stopped when no cell leaves the chart or after `patience` rounds without a new minimum of failures
    pub rounds: usize,
    pub patience: usize,
    /// cap on the increasing fixed point (passes over the worklist)
    pub max_passes: usize,
    /// a box wider than this has left any useful cone: failure
    pub max_width: f64,
    /// relative widening of an updated box, so that the increasing iteration ends in finitely many steps
    pub widen: f64,
}

impl Rules {
    pub fn standard() -> Self {
        Rules { split: 4, rounds: 400, patience: 25, max_passes: 200, max_width: 50.0, widen: 1e-3 }
    }
}

pub type Bx = [Iv; 2];

/// Lift a 3-variable polynomial to `n` variables (the first three).
fn lift(p: &P, n: usize) -> P {
    let mut r = al::constant(n, Rational::new());
    let d = &p.deg;
    let total: usize = d.iter().map(|k| k + 1).product();
    for k in 0..total {
        let c = &p.c[k];
        if c.cmp0() == std::cmp::Ordering::Equal {
            continue;
        }
        // multi-index of k in the dense layout (last variable fastest)
        let mut e = [0usize; 3];
        let mut q = k;
        for i in (0..3).rev() {
            e[i] = q % (d[i] + 1);
            q /= d[i] + 1;
        }
        let mut m = al::constant(n, c.clone());
        for (i, &ei) in e.iter().enumerate() {
            for _ in 0..ei {
                m = al::product_(&m, &al::variable(n, i));
            }
        }
        r = al::sum_(&r, &m);
    }
    al::compact(&r)
}

/// Adjoint system in 12 variables, read in the chart n = M n_c (rows of M⁻¹ given, exact): (x, Ψ_c) with
/// Ψ_c = M⁻¹ Dφ^{−T} M, Ψ̇_c = −(M⁻¹ A(x)ᵀ M) Ψ_c, variable 3 + 3m + l for Ψ_c[m][l]. Identity rows: the plain adjoint.
pub fn adjoint_field_chart(field: &[P], minv: &[[Rational; 3]; 3]) -> Option<Vec<P>> {
    let n = 12;
    let m = inverse3(minv)?;
    let x: Vec<P> = field.iter().map(|p| lift(p, n)).collect();
    // A[a][b] = ∂_b X_a ; Aᵀ[b][a] = A[a][b]
    let a: Vec<Vec<P>> = (0..3).map(|i| (0..3).map(|j| al::derivative(&x[i], j)).collect()).collect();
    // Bm = M⁻¹ Aᵀ M : Bm[k][m] = Σ_{p,q} minv[k][p] A[q][p] m[q][m]
    let zero = || al::constant(n, Rational::new());
    let mut bm: Vec<Vec<P>> =
        vec![vec![zero(), zero(), zero()], vec![zero(), zero(), zero()], vec![zero(), zero(), zero()]];
    for (k, row) in bm.iter_mut().enumerate() {
        for (mm, cell) in row.iter_mut().enumerate() {
            let mut acc = zero();
            for p in 0..3 {
                for q in 0..3 {
                    let c = Rational::from(&minv[k][p] * &m[q][mm]);
                    if c.cmp0() != std::cmp::Ordering::Equal {
                        acc = al::sum_(&acc, &al::scale(&a[q][p], &c));
                    }
                }
            }
            *cell = al::compact(&acc);
        }
    }
    let mut out = x.clone();
    for k in 0..3 {
        for l in 0..3 {
            let mut s = zero();
            for (mm, bkm) in bm[k].iter().enumerate() {
                s = al::sum_(&s, &al::product_(bkm, &al::variable(n, 3 + 3 * mm + l)));
            }
            out.push(al::compact(&al::scale(&s, &Rational::from(-1))));
        }
    }
    Some(out)
}

/// Plain adjoint (identity chart).
pub fn adjoint_field(field: &[P]) -> Vec<P> {
    let id: [[Rational; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| Rational::from((i == j) as i32)));
    adjoint_field_chart(field, &id).unwrap()
}

/// Exact inverse of a rational 3 × 3 matrix.
pub fn inverse3(a: &[[Rational; 3]; 3]) -> Option<[[Rational; 3]; 3]> {
    let cof = |i: usize, j: usize| {
        let (i1, i2, j1, j2) = ((i + 1) % 3, (i + 2) % 3, (j + 1) % 3, (j + 2) % 3);
        Rational::from(&a[i1][j1] * &a[i2][j2]) - Rational::from(&a[i1][j2] * &a[i2][j1])
    };
    let det: Rational = (0..3).map(|j| &a[0][j] * cof(0, j)).sum();
    if det.cmp0() == std::cmp::Ordering::Equal {
        return None;
    }
    Some(std::array::from_fn(|i| std::array::from_fn(|j| cof(j, i) / &det)))
}

fn hull_of(set: &Set) -> Vec<Iv> {
    match set {
        Set::BoxDomain(u) => u.clone(),
        Set::Doubleton { center, b, r } => (0..center.len())
            .map(|k| (0..r.len()).fold(center[k], |acc, j| acc.add(&Iv { lo: b[k][j], hi: b[k][j] }.mul(&r[j]))))
            .collect(),
    }
}

/// Per cell: enclosure of Ψ at time τ and of Ψ over [0, τ] (row-major 3 × 3); None if the integration fails.
pub struct CellPsi {
    pub end: [Iv; 9],
    pub tube: [Iv; 9],
    /// affine Lohner form of Ψ at time τ: Ψ_q = c_q + Σ_j b_q[j] r_j (q = 3k + l), keeps the correlations
    pub aff: Option<Aff>,
}

pub struct Aff {
    pub c: [Iv; 9],
    pub b: Vec<[f64; 12]>,
    pub r: [Iv; 12],
}

const Z: Iv = Iv { lo: 0.0, hi: 0.0 };

/// Affine form in r: value = cst + Σ coef_j r_j.
#[derive(Clone, Copy)]
struct Lin {
    cst: Iv,
    coef: [Iv; 12],
}

impl Lin {
    fn axpy(&self, a: &Iv, o: &Lin) -> Lin {
        let mut coef = self.coef;
        for j in 0..12 {
            coef[j] = coef[j].add(&a.mul(&o.coef[j]));
        }
        Lin { cst: self.cst.add(&a.mul(&o.cst)), coef }
    }
    fn eval(&self, r: &[Iv; 12]) -> Iv {
        (0..12).fold(self.cst, |acc, j| acc.add(&self.coef[j].mul(&r[j])))
    }
}

pub fn enclose_psi(adj: &crate::flow::Field, b: &[(Rational, Rational)], tau: &Iv) -> Option<CellPsi> {
    let x0: Vec<Iv> = b.iter().map(|(a, z)| Iv { lo: Iv::from_q(a).lo, hi: Iv::from_q(z).hi }).collect();
    let mut center: Vec<Iv> = x0.iter().map(|v| Iv { lo: 0.5 * (v.lo + v.hi), hi: 0.5 * (v.lo + v.hi) }).collect();
    let mut r: Vec<Iv> = x0.iter().zip(&center).map(|(v, c)| v.sub(c)).collect();
    for m in 0..3 {
        for l in 0..3 {
            let v = if m == l { 1.0 } else { 0.0 };
            center.push(Iv { lo: v, hi: v });
            r.push(Iv { lo: 0.0, hi: 0.0 });
        }
    }
    let eye: Vec<Vec<f64>> = (0..12).map(|i| (0..12).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect();
    match integrate_(adj, &Set::Doubleton { center, b: eye, r }, tau, false) {
        FIssue::Proved(e) => {
            let u = hull_of(&e.end_);
            let mut end = [Iv { lo: 0.0, hi: 0.0 }; 9];
            let mut tube = [Iv { lo: 0.0, hi: 0.0 }; 9];
            end.copy_from_slice(&u[3..12]);
            tube.copy_from_slice(&u[3..12]);
            for (bx, _) in &e.tubes {
                for k in 0..9 {
                    tube[k] = Iv { lo: tube[k].lo.min(bx[3 + k].lo), hi: tube[k].hi.max(bx[3 + k].hi) };
                }
            }
            // Ψ(0) = I is in every tube; make sure
            for k in [0, 4, 8] {
                tube[k] = Iv { lo: tube[k].lo.min(1.0), hi: tube[k].hi.max(1.0) };
            }
            let aff = match e.end_ {
                Set::Doubleton { center, b, r } => {
                    let mut c = [Z; 9];
                    let mut rr = [Z; 12];
                    let mut bb = vec![[0.0; 12]; 9];
                    for q in 0..9 {
                        c[q] = center[3 + q];
                        for j in 0..12 {
                            bb[q][j] = b[3 + q][j];
                        }
                    }
                    rr.copy_from_slice(&r[..12]);
                    Some(Aff { c, b: bb, r: rr })
                }
                Set::BoxDomain(_) => None,
            };
            Some(CellPsi { end, tube, aff })
        }
        FIssue::NotConcluded(_) => None,
    }
}

/// Chart n = M(1, s, t): given the rows of M⁻¹ (rational, exact), Ψ is read as M⁻¹ Ψ M (interval enclosure).
pub struct Chart {
    pub minv: [Iv; 9],
    pub m: [Iv; 9],
}

impl Chart {
    pub fn from_rows(rows: &[[Rational; 3]; 3]) -> Option<Chart> {
        let e = |i: usize, j: usize| rows[i][j].clone();
        let cof = |i: usize, j: usize| {
            let (i1, i2, j1, j2) = ((i + 1) % 3, (i + 2) % 3, (j + 1) % 3, (j + 2) % 3);
            e(i1, j1) * e(i2, j2) - e(i1, j2) * e(i2, j1)
        };
        let det: Rational = (0..3).map(|j| e(0, j) * cof(0, j)).sum();
        if det.cmp0() == std::cmp::Ordering::Equal {
            return None;
        }
        let mut minv = [Iv { lo: 0.0, hi: 0.0 }; 9];
        let mut m = [Iv { lo: 0.0, hi: 0.0 }; 9];
        for i in 0..3 {
            for j in 0..3 {
                minv[3 * i + j] = Iv::from_q(&e(i, j));
                m[3 * i + j] = Iv::from_q(&(cof(j, i) / &det));
            }
        }
        Some(Chart { minv, m })
    }
    fn mul(a: &[Iv; 9], b: &[Iv; 9]) -> [Iv; 9] {
        let mut c = [Iv { lo: 0.0, hi: 0.0 }; 9];
        for i in 0..3 {
            for j in 0..3 {
                c[3 * i + j] = (0..3).fold(Iv { lo: 0.0, hi: 0.0 }, |acc, k| acc.add(&a[3 * i + k].mul(&b[3 * k + j])));
            }
        }
        c
    }
    pub fn read(&self, psi: &[Iv; 9]) -> [Iv; 9] {
        Chart::mul(&Chart::mul(&self.minv, psi), &self.m)
    }
}

/// Search aid: Ψ enclosures saved as raw little-endian f64 (end, tube, affine form). The file must come from the same
/// cells, field, chart and τ (the caller's responsibility); a final certificate should recompute them.
fn save_psi(path: &str, psi: &[Option<CellPsi>]) {
    let mut out: Vec<u8> = vec![];
    let mut put = |v: f64| out.extend_from_slice(&v.to_le_bytes());
    put(psi.len() as f64);
    for p in psi.iter().flatten() {
        let a = p.aff.as_ref();
        for v in p.end.iter().chain(p.tube.iter()) {
            put(v.lo);
            put(v.hi);
        }
        put(if a.is_some() { 1.0 } else { 0.0 });
        if let Some(a) = a {
            for v in a.c.iter().chain(a.r.iter()) {
                put(v.lo);
                put(v.hi);
            }
            for row in &a.b {
                for &x in row {
                    put(x);
                }
            }
        }
    }
    let _ = std::fs::write(path, out);
}

fn load_psi(path: &str, n: usize) -> Option<Vec<CellPsi>> {
    let bytes = std::fs::read(path).ok()?;
    let mut it = bytes.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap()));
    if it.next()? as usize != n {
        return None;
    }
    let iv = |it: &mut dyn Iterator<Item = f64>| -> Option<Iv> { Some(Iv { lo: it.next()?, hi: it.next()? }) };
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        let mut end = [Z; 9];
        let mut tube = [Z; 9];
        for v in end.iter_mut() {
            *v = iv(&mut it)?;
        }
        for v in tube.iter_mut() {
            *v = iv(&mut it)?;
        }
        let aff = if it.next()? > 0.5 {
            let mut c = [Z; 9];
            let mut r = [Z; 12];
            for v in c.iter_mut() {
                *v = iv(&mut it)?;
            }
            for v in r.iter_mut() {
                *v = iv(&mut it)?;
            }
            let mut b = vec![[0.0; 12]; 9];
            for row in b.iter_mut() {
                for x in row.iter_mut() {
                    *x = it.next()?;
                }
            }
            Some(Aff { c, b, r })
        } else {
            None
        };
        out.push(CellPsi { end, tube, aff });
    }
    Some(out)
}

/// Rigorous interval quotient a / b with 0 ∉ b.
fn div(a: &Iv, b: &Iv) -> Option<Iv> {
    if !(b.lo > 0.0 || b.hi < 0.0) {
        return None;
    }
    let q = [a.lo / b.lo, a.lo / b.hi, a.hi / b.lo, a.hi / b.hi];
    let lo = q.iter().cloned().fold(f64::INFINITY, f64::min).next_down();
    let hi = q.iter().cloned().fold(f64::NEG_INFINITY, f64::max).next_up();
    if lo.is_finite() && hi.is_finite() {
        Some(Iv { lo, hi })
    } else {
        None
    }
}

fn hull2(a: &Bx, b: &Bx) -> Bx {
    [
        Iv { lo: a[0].lo.min(b[0].lo), hi: a[0].hi.max(b[0].hi) },
        Iv { lo: a[1].lo.min(b[1].lo), hi: a[1].hi.max(b[1].hi) },
    ]
}

fn inside(a: &Bx, b: &Bx) -> bool {
    (0..2).all(|k| b[k].lo <= a[k].lo && a[k].hi <= b[k].hi)
}

/// Strict inclusion (image in the interior): needed for Birkhoff's contraction (Lemma SH-Kτ′).
fn inside_strict(a: &Bx, b: &Bx) -> bool {
    (0..2).all(|k| b[k].lo < a[k].lo && a[k].hi < b[k].hi)
}

/// Pieces of a box (k × k).
fn pieces(b: &Bx, k: usize) -> Vec<Bx> {
    let cut = |v: &Iv, i: usize| {
        let w = (v.hi - v.lo) / k as f64;
        let lo = if i == 0 { v.lo } else { v.lo + w * i as f64 };
        let hi = if i + 1 == k { v.hi } else { v.lo + w * (i + 1) as f64 };
        Iv { lo: lo.next_down().max(v.lo), hi: hi.next_up().min(v.hi) }
    };
    let mut out = vec![];
    for i in 0..k {
        for j in 0..k {
            out.push([cut(&b[0], i), cut(&b[1], j)]);
        }
    }
    out
}

/// Minimum cycle mean of node weights w on a graph (successors `succ`, self loops `has_loop`), by Howard's policy
/// iteration. Returns the minimum mean over all cycles (a search value; the certificate is `potentials`).
pub fn min_cycle_mean(succ: &[Vec<usize>], has_loop: &[bool], w: &[f64]) -> (f64, Vec<usize>) {
    let n = w.len();
    let out = |i: usize| -> Vec<usize> {
        let mut v: Vec<usize> = succ[i].iter().copied().filter(|&j| j < n).collect();
        if has_loop[i] {
            v.push(i);
        }
        v
    };
    let mut pi: Vec<usize> =
        (0..n).map(|i| *out(i).iter().min_by(|&&a, &&b| w[a].total_cmp(&w[b])).unwrap_or(&i)).collect();
    let mut eta = vec![0.0; n];
    let mut val = vec![0.0; n];
    for _ in 0..10_000 {
        // evaluate the policy: cycles of the functional graph i ↦ π(i)
        let mut state = vec![0u8; n]; // 0 new, 1 on stack, 2 done
        for s0 in 0..n {
            if state[s0] != 0 {
                continue;
            }
            let mut path = vec![];
            let mut i = s0;
            while state[i] == 0 {
                state[i] = 1;
                path.push(i);
                i = pi[i];
            }
            if state[i] == 1 {
                // new cycle starting at i
                let k = path.iter().position(|&x| x == i).unwrap();
                let cyc = &path[k..];
                let mean = cyc.iter().map(|&x| w[x]).sum::<f64>() / cyc.len() as f64;
                eta[i] = mean;
                val[i] = 0.0;
                state[i] = 2;
                for &x in cyc.iter().rev() {
                    if x != i {
                        eta[x] = mean;
                        val[x] = w[x] - mean + val[pi[x]];
                        state[x] = 2;
                    }
                }
                path.truncate(k);
            }
            for &x in path.iter().rev() {
                eta[x] = eta[pi[x]];
                val[x] = w[x] - eta[x] + val[pi[x]];
                state[x] = 2;
            }
        }
        // improve
        let mut changed = false;
        for i in 0..n {
            let mut best = pi[i];
            for j in out(i) {
                let (eb, ej) = (eta[best], eta[j]);
                if ej < eb - 1e-12 || (ej <= eb + 1e-12 && w[i] - ej + val[j] < w[i] - eb + val[best] - 1e-9) {
                    best = j;
                }
            }
            if best != pi[i] {
                pi[i] = best;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    let Some(k) = (0..n).min_by(|&a, &b| eta[a].total_cmp(&eta[b])) else { return (f64::INFINITY, vec![]) };
    // walk the policy from k to its cycle
    let mut seen = vec![false; n];
    let mut i = k;
    while !seen[i] {
        seen[i] = true;
        i = pi[i];
    }
    let mut cyc = vec![i];
    let mut j = pi[i];
    while j != i {
        cyc.push(j);
        j = pi[j];
    }
    (eta[k], cyc)
}

/// Potentials h with w_i + h_j − h_i ≥ c on every edge i → j (and loop), by a label-correcting shortest path
/// (h_i = min(0, min_j (w_i − c + h_j))). None if it does not settle within `max_updates` (e.g. a cycle of mean < c).
pub fn potentials(succ: &[Vec<usize>], has_loop: &[bool], w: &[f64], c: f64, max_updates: usize) -> Option<Vec<f64>> {
    let n = w.len();
    if (0..n).any(|i| has_loop[i] && w[i] < c) {
        return None;
    }
    let mut pred: Vec<Vec<usize>> = vec![vec![]; n];
    for (i, s) in succ.iter().enumerate().take(n) {
        for &j in s {
            if j < n {
                pred[j].push(i);
            }
        }
    }
    let mut h = vec![0.0f64; n];
    let mut queue: std::collections::VecDeque<usize> = (0..n).collect();
    let mut inq = vec![true; n];
    let mut updates = 0usize;
    while let Some(j) = queue.pop_front() {
        inq[j] = false;
        for &i in &pred[j] {
            let cand = w[i] - c + h[j];
            if cand < h[i] - 1e-12 {
                h[i] = cand;
                updates += 1;
                if updates > max_updates {
                    return None;
                }
                if !inq[i] {
                    inq[i] = true;
                    queue.push_back(i);
                }
            }
        }
    }
    Some(h)
}

/// Lower bound of log J over the box, J = area factor of Dφ_τ on the plane of normal n = M(1, s, t):
/// J = |Ψn| / (|n| · |det Ψ|) with Ψ = Dφ_τ^{−T} (Liouville: det Dφ_τ = 1 / det Ψ). Ψ_c = M⁻¹ΨM is the enclosure in the
/// chart, so Ψn = M Ψ_c (1, s, t). Logarithms of f64 bounds are widened by 1e-12 (relative) for rounding.
pub fn log_area_lower(psi: &[Iv; 9], m: &[Iv; 9], b: &Bx, split: usize) -> Option<f64> {
    let det = {
        let e = |i: usize, j: usize| psi[3 * i + j];
        let c = |i: usize, j: usize| {
            let (i1, i2, j1, j2) = ((i + 1) % 3, (i + 2) % 3, (j + 1) % 3, (j + 2) % 3);
            e(i1, j1).mul(&e(i2, j2)).sub(&e(i1, j2).mul(&e(i2, j1)))
        };
        (0..3).fold(Z, |acc, j| acc.add(&e(0, j).mul(&c(0, j))))
    };
    let det_abs_hi = det.lo.abs().max(det.hi.abs());
    if det.lo <= 0.0 && det.hi >= 0.0 {
        return None;
    }
    let ln_lo = |x: f64| x.ln() - 1e-12 * (1.0 + x.ln().abs());
    let ln_hi = |x: f64| x.ln() + 1e-12 * (1.0 + x.ln().abs());
    let mut best = f64::INFINITY;
    let w = (b[0].hi - b[0].lo).max(b[1].hi - b[1].lo);
    let split = split.max(((w / 0.04).ceil() as usize).min(24));
    for p in pieces(b, split) {
        let v = [Iv { lo: 1.0, hi: 1.0 }, p[0], p[1]];
        let u: Vec<Iv> = (0..3).map(|k| (0..3).fold(Z, |acc, l| acc.add(&psi[3 * k + l].mul(&v[l])))).collect();
        let mv = |x: &[Iv]| -> Vec<Iv> {
            (0..3).map(|k| (0..3).fold(Z, |acc, l| acc.add(&m[3 * k + l].mul(&x[l])))).collect()
        };
        let sq = |x: &[Iv]| x.iter().fold(Z, |acc, c| acc.add(&c.mul(c)));
        let num = sq(&mv(&u));
        let den = sq(&mv(&v));
        let num_lo = num.lo.max(0.0);
        if num_lo <= 0.0 {
            return None;
        }
        best = best.min(0.5 * ln_lo(num_lo) - 0.5 * ln_hi(den.hi) - ln_hi(det_abs_hi));
    }
    Some(best)
}

/// Projective image in the chart, from the affine Lohner form when present (centred quotients: s' = s₀ + (n₁ − s₀n₀)/n₀,
/// the numerator kept affine in r so that its cancellations survive); otherwise from the interval matrix.
pub fn image_cell(cp: &CellPsi, chart: &Chart, b: &Bx, split: usize) -> Option<Bx> {
    // both enclosures are rigorous: keep their intersection (or the one that exists); a wide box is cut finer
    let w = (b[0].hi - b[0].lo).max(b[1].hi - b[1].lo);
    let split = split.max(((w / 0.04).ceil() as usize).min(24));
    let m = image(&cp.end, b, split);
    let a = image_affine(cp, chart, b, split);
    match (m, a) {
        (Some(x), Some(y)) => Some([
            Iv { lo: x[0].lo.max(y[0].lo), hi: x[0].hi.min(y[0].hi) },
            Iv { lo: x[1].lo.max(y[1].lo), hi: x[1].hi.min(y[1].hi) },
        ]),
        (x, y) => x.or(y),
    }
}

fn image_affine(cp: &CellPsi, chart: &Chart, b: &Bx, split: usize) -> Option<Bx> {
    let a = cp.aff.as_ref()?;
    let mut out: Option<Bx> = None;
    for p in pieces(b, split) {
        let v = [Iv { lo: 1.0, hi: 1.0 }, p[0], p[1]];
        // w = M v
        let w: Vec<Iv> = (0..3).map(|k| (0..3).fold(Z, |acc, l| acc.add(&chart.m[3 * k + l].mul(&v[l])))).collect();
        // n_k = Σ_l Ψ_{kl} w_l, affine in r
        let nk: Vec<Lin> = (0..3)
            .map(|k| {
                let mut lin = Lin { cst: Z, coef: [Z; 12] };
                for l in 0..3 {
                    let q = 3 * k + l;
                    lin.cst = lin.cst.add(&a.c[q].mul(&w[l]));
                    for j in 0..12 {
                        lin.coef[j] = lin.coef[j].add(&Iv { lo: a.b[q][j], hi: a.b[q][j] }.mul(&w[l]));
                    }
                }
                lin
            })
            .collect();
        // n' = M⁻¹ n
        let np: Vec<Lin> = (0..3)
            .map(|row| (0..3).fold(Lin { cst: Z, coef: [Z; 12] }, |acc, k| acc.axpy(&chart.minv[3 * row + k], &nk[k])))
            .collect();
        let n0 = np[0].eval(&a.r);
        let mid = |v: &Iv| 0.5 * (v.lo + v.hi);
        let mut q = [Z; 2];
        for c in 0..2 {
            let nc = np[c + 1].eval(&a.r);
            let s0 = mid(&nc) / mid(&n0);
            if !s0.is_finite() {
                return None;
            }
            let num = np[c + 1].axpy(&Iv { lo: -s0, hi: -s0 }, &np[0]).eval(&a.r);
            let d = div(&num, &n0)?;
            q[c] = Iv { lo: s0, hi: s0 }.add(&d);
        }
        out = Some(match out {
            None => q,
            Some(o) => hull2(&o, &q),
        });
    }
    out
}

/// Projective image of a box by every Ψ in the interval matrix; None if it leaves the chart.
pub fn image(psi: &[Iv; 9], b: &Bx, split: usize) -> Option<Bx> {
    let mut out: Option<Bx> = None;
    for p in pieces(b, split) {
        let n: Vec<Iv> =
            (0..3).map(|r| psi[3 * r].add(&psi[3 * r + 1].mul(&p[0])).add(&psi[3 * r + 2].mul(&p[1]))).collect();
        let s = div(&n[1], &n[0])?;
        let t = div(&n[2], &n[0])?;
        let q = [s, t];
        out = Some(match out {
            None => q,
            Some(o) => hull2(&o, &q),
        });
    }
    out
}

fn width(b: &Bx) -> f64 {
    (b[0].hi - b[0].lo).max(b[1].hi - b[1].lo)
}

fn widen(b: &Bx, rel: f64) -> Bx {
    let e = |v: &Iv| {
        let w = rel * (v.hi - v.lo).max(1e-9);
        Iv { lo: v.lo - w, hi: v.hi + w }
    };
    [e(&b[0]), e(&b[1])]
}

/// Search and check. Returns the boxes (None on failure) and a report.
/// Removes the cells that meet one of the `exclude` boxes (the removed region is the union of those closed cells, up
/// to one cell larger than the boxes), then repeatedly the cells with no successor or no predecessor among the kept
/// ones. A cell that meets Λ = Inv(union of the cells not meeting the boxes) is never removed, so the time-τ cone
/// lemma (SH-Kτ′) applied to the pruned graph covers Λ.
pub fn prune(
    grid: &Grid,
    g: CellGraph,
    psi: Vec<CellPsi>,
    exclude: &[Vec<(Rational, Rational)>],
) -> (CellGraph, Vec<CellPsi>, Vec<Value>) {
    let n = g.cells.len();
    let meets = |c: &Cell| {
        let bx = grid.cell_box(c);
        exclude.iter().any(|e| (0..3).all(|k| bx[k].0 <= e[k].1 && e[k].0 <= bx[k].1))
    };
    let mut keep: Vec<bool> = g.cells.iter().map(|c| !meets(c)).collect();
    // removed region, per exclude box: hull of the closed cells that meet it
    let removed: Vec<Value> = exclude
        .iter()
        .map(|e| {
            let mut hull = [(f64::INFINITY, f64::NEG_INFINITY); 3];
            for c in &g.cells {
                let bx = grid.cell_box(c);
                if (0..3).all(|k| bx[k].0 <= e[k].1 && e[k].0 <= bx[k].1) {
                    for k in 0..3 {
                        hull[k].0 = hull[k].0.min(bx[k].0.to_f64());
                        hull[k].1 = hull[k].1.max(bx[k].1.to_f64());
                    }
                }
            }
            json!(hull)
        })
        .collect();
    let mut pred: Vec<Vec<usize>> = vec![vec![]; n];
    for (i, s) in g.succ.iter().enumerate().take(n) {
        for &j in s {
            if j < n {
                pred[j].push(i);
            }
        }
    }
    let self_ok = |i: usize| g.has_loop[i];
    loop {
        let drop: Vec<usize> = (0..n)
            .filter(|&i| keep[i])
            .filter(|&i| {
                let has_s = self_ok(i) || g.succ[i].iter().any(|&j| j < n && keep[j]);
                let has_p = self_ok(i) || pred[i].iter().any(|&j| keep[j]);
                !(has_s && has_p)
            })
            .collect();
        if drop.is_empty() {
            break;
        }
        for i in drop {
            keep[i] = false;
        }
    }
    let mut new_index = vec![usize::MAX; n];
    let mut cells = vec![];
    for i in 0..n {
        if keep[i] {
            new_index[i] = cells.len();
            cells.push(g.cells[i]);
        }
    }
    let succ = (0..n)
        .filter(|&i| keep[i])
        .map(|i| g.succ[i].iter().filter(|&&j| j < n && keep[j]).map(|&j| new_index[j]).collect())
        .collect();
    let has_loop = (0..n).filter(|&i| keep[i]).map(|i| g.has_loop[i]).collect();
    let psi = psi.into_iter().zip(keep.iter()).filter(|(_, &k)| k).map(|(p, _)| p).collect();
    (CellGraph { cells, succ, has_loop }, psi, removed)
}

pub fn cones(
    field: &[P],
    grid: &Grid,
    cells: Vec<Cell>,
    tau: &Rational,
    start: &Bx,
    minv: &[[Rational; 3]; 3],
    cache: Option<&str>,
    exclude: &[Vec<(Rational, Rational)>],
    r: &Rules,
) -> (Option<Vec<Bx>>, Value) {
    let id: [[Rational; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| Rational::from((i == j) as i32)));
    let chart = &Chart::from_rows(&id).unwrap();
    let t0 = std::time::Instant::now();
    let (g, failed_graph) = build_graph_tau(grid, cells, field, tau);
    let n = g.cells.len();
    if failed_graph > 0 {
        return (None, json!({"verdict": "graph enclosure failed", "failed": failed_graph}));
    }
    let Some(adjp) = adjoint_field_chart(field, minv) else {
        return (None, json!({"verdict": "chart matrix singular"}));
    };
    let adj = field_iv(&adjp);
    let dur = Iv::from_q(tau);
    let cached = cache.and_then(|path| load_psi(path, n));
    let from_cache = cached.is_some();
    let psi: Vec<Option<CellPsi>> = match cached {
        Some(v) => v.into_iter().map(Some).collect(),
        None => g.cells.par_iter().map(|c| enclose_psi(&adj, &grid.cell_box(c), &dur)).collect(),
    };
    if let (Some(path), false) = (cache, from_cache) {
        if psi.iter().all(|p| p.is_some()) {
            save_psi(path, &psi);
        }
    }
    let failed_psi = psi.iter().filter(|p| p.is_none()).count();
    let t_psi = t0.elapsed().as_secs_f64();
    if failed_psi > 0 {
        return (None, json!({"verdict": "adjoint enclosure failed", "failed": failed_psi, "cells": n}));
    }
    let psi: Vec<CellPsi> = psi.into_iter().map(|p| p.unwrap()).collect();
    let n_cover = n;
    let (g, psi, removed) = if exclude.is_empty() { (g, psi, vec![]) } else { prune(grid, g, psi, exclude) };
    let n = g.cells.len();
    if n == 0 {
        return (
            Some(vec![]),
            json!({"verdict": "empty after pruning", "cells_cover": n_cover, "cells_kept": 0, "removed_hulls": removed}),
        );
    }
    let mut pred: Vec<Vec<usize>> = vec![vec![]; n];
    for (i, s) in g.succ.iter().enumerate() {
        for &j in s {
            pred[j].push(i);
        }
        if g.has_loop[i] {
            pred[i].push(i);
        }
    }
    // contracting rounds: B_j ← hull of the images of the predecessors (start box if none or out of chart)
    let mut b: Vec<Bx> = vec![*start; n];
    let mut round_fail = vec![];
    let mut best = (usize::MAX, 0usize);
    for k in 0..r.rounds {
        let img: Vec<Option<Bx>> = (0..n).into_par_iter().map(|i| image_cell(&psi[i], chart, &b[i], r.split)).collect();
        let f = img.iter().filter(|q| q.is_none()).count();
        round_fail.push(f);
        if f < best.0 {
            best = (f, k);
        }
        if f == 0 || k >= best.1 + r.patience {
            break;
        }
        // search only: a cell whose box fails is replaced, as a source, by the image of its box centre
        let img: Vec<Option<Bx>> = (0..n)
            .into_par_iter()
            .map(|i| {
                img[i].filter(|q| width(q) <= width(start)).or_else(|| {
                    let c = [0usize, 1].map(|k| {
                        let m = 0.5 * (b[i][k].lo + b[i][k].hi);
                        Iv { lo: m, hi: m }
                    });
                    image_cell(&psi[i], chart, &c, 1).map(|q| q.map(|v| Iv { lo: v.lo - 1e-2, hi: v.hi + 1e-2 }))
                })
            })
            .collect();
        b = (0..n)
            .into_par_iter()
            .map(|j| {
                let mut h: Option<Bx> = None;
                for &i in &pred[j] {
                    if let Some(q) = &img[i] {
                        h = Some(h.map_or(*q, |o| hull2(&o, q)));
                    }
                }
                h.unwrap_or(*start)
            })
            .collect();
    }
    // increasing fixed point (Jacobi passes)
    let mut passes = 0;
    let verdict;
    let mut out_of_chart = 0;
    let mut bad_cells: Vec<Cell> = vec![];
    let mut bad_info: Vec<Value> = vec![];
    loop {
        passes += 1;
        let img: Vec<Option<Bx>> = (0..n).into_par_iter().map(|i| image_cell(&psi[i], chart, &b[i], r.split)).collect();
        if img.iter().any(|q| q.is_none()) {
            verdict = "a cone left the chart";
            out_of_chart = img.iter().filter(|q| q.is_none()).count();
            bad_cells = (0..n).filter(|&i| img[i].is_none()).take(3000).map(|i| g.cells[i]).collect();
            bad_info = (0..n)
                .filter(|&i| img[i].is_none())
                .take(3000)
                .map(|i| {
                    let pw = psi[i].end.iter().map(|v| v.hi - v.lo).fold(0.0, f64::max);
                    json!([
                        width(&b[i]),
                        pw,
                        0.5 * (b[i][0].lo + b[i][0].hi),
                        0.5 * (b[i][1].lo + b[i][1].hi),
                        pred[i].len()
                    ])
                })
                .collect();
            break;
        }
        let changed: Vec<Option<Bx>> = (0..n)
            .into_par_iter()
            .map(|j| {
                let mut h = b[j];
                let mut grow = false;
                for &i in &pred[j] {
                    let q = img[i].as_ref().unwrap();
                    if !inside(q, &h) {
                        h = hull2(&h, q);
                        grow = true;
                    }
                }
                if grow {
                    Some(widen(&h, r.widen))
                } else {
                    None
                }
            })
            .collect();
        let mut any = false;
        for (j, c) in changed.into_iter().enumerate() {
            if let Some(h) = c {
                b[j] = h;
                any = true;
            }
        }
        if b.iter().any(|x| width(x) > r.max_width) {
            verdict = "cone too wide";
            break;
        }
        if !any {
            verdict = "fixed point";
            break;
        }
        if passes >= r.max_passes {
            verdict = "no fixed point within the pass cap";
            break;
        }
    }
    // independent final check: (Kτ1) on every edge and loop, with the image in the interior of the target box.
    // (Kτ2) is not needed (Lemma SH-Kτ′: the time-τ dominated splitting is unique, hence flow invariant).
    let ok1 = (0..n).into_par_iter().all(|i| {
        let Some(q) = image_cell(&psi[i], chart, &b[i], r.split) else { return false };
        g.succ[i].iter().all(|&j| inside_strict(&q, &b[j])) && (!g.has_loop[i] || inside_strict(&q, &b[i]))
    });
    // area weights (C2 at time τ): lower bound of log J per cell, read with the real chart matrix M
    let m_iv: [Iv; 9] = {
        let mm = inverse3(minv).unwrap();
        std::array::from_fn(|k| Iv::from_q(&mm[k / 3][k % 3]))
    };
    let area_w: Vec<Option<f64>> =
        (0..n).into_par_iter().map(|i| log_area_lower(&psi[i].end, &m_iv, &b[i], r.split)).collect();
    let area_none = area_w.iter().filter(|w| w.is_none()).count();
    let mut aw: Vec<f64> = area_w.iter().flatten().copied().collect();
    aw.sort_by(|a, c| a.partial_cmp(c).unwrap());
    let q = |f: f64| if aw.is_empty() { f64::NAN } else { aw[((aw.len() - 1) as f64 * f) as usize] };
    let area_neg = aw.iter().filter(|&&w| w <= 0.0).count();
    let loop_neg = (0..n).filter(|&i| g.has_loop[i] && area_w[i].is_none_or(|w| w <= 0.0)).count();
    let loop_min = (0..n).filter(|&i| g.has_loop[i]).filter_map(|i| area_w[i]).fold(f64::INFINITY, f64::min);
    let area_stats = json!({"loops": g.has_loop.iter().filter(|&&l| l).count(), "loops_nonpositive": loop_neg, "loop_min": loop_min, "failed": area_none, "nonpositive": area_neg, "min": q(0.0), "q01": q(0.01), "q10": q(0.1), "median": q(0.5), "max": q(1.0)});
    // (C2) at time τ: a cycle-mean bound and explicit potentials, checked edge by edge
    let area_cert = if area_none == 0 {
        let w: Vec<f64> = area_w.iter().map(|x| x.unwrap()).collect();
        let (cstar, cyc) = min_cycle_mean(&g.succ, &g.has_loop, &w);
        let cyc_info: Vec<Value> = cyc.iter().take(500).map(|&i| json!([g.cells[i], w[i]])).collect();
        let c = if cstar > 0.0 { 0.5 * cstar } else { cstar - 1e-3 };
        match potentials(&g.succ, &g.has_loop, &w, c, 2_000_000_000) {
            Some(h) => {
                let ok = (0..n).all(|i| {
                    g.succ[i].iter().filter(|&&j| j < n).all(|&j| w[i] + h[j] - h[i] >= c - 1e-9)
                        && (!g.has_loop[i] || w[i] >= c)
                });
                let (hmin, hmax) = h.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |m, &x| (m.0.min(x), m.1.max(x)));
                json!({"min_cycle_mean": cstar, "worst_cycle": cyc_info, "c": c, "potentials_checked": ok, "h_min": hmin, "h_max": hmax, "proved": ok && c > 0.0})
            }
            None => json!({"min_cycle_mean": cstar, "worst_cycle": cyc_info, "c": c, "potentials": "not found"}),
        }
    } else {
        json!({"verdict": "area enclosure failed"})
    };
    let neg_cells: Vec<Value> = (0..n)
        .filter(|&i| area_w[i].is_none_or(|w| w <= 0.0))
        .take(3000)
        .map(|i| json!([g.cells[i], area_w[i]]))
        .collect();
    let min_width = b.iter().map(|x| (x[0].hi - x[0].lo).min(x[1].hi - x[1].lo)).fold(f64::INFINITY, f64::min);
    // a certificate recomputes Ψ: enclosures read from the search cache are not trusted
    let proved = verdict == "fixed point" && ok1 && min_width > 0.0 && !from_cache;
    let mut psi_w: Vec<f64> = psi.iter().map(|p| p.end.iter().map(|v| v.hi - v.lo).fold(0.0, f64::max)).collect();
    psi_w.sort_by(|a, c| a.partial_cmp(c).unwrap());
    let wmax = b.iter().map(width).fold(0.0, f64::max);
    let mut ws: Vec<f64> = b.iter().map(width).collect();
    ws.sort_by(|a, c| a.partial_cmp(c).unwrap());
    let range = b.iter().fold([f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY], |m, x| {
        [m[0].min(x[0].lo), m[1].max(x[0].hi), m[2].min(x[1].lo), m[3].max(x[1].hi)]
    });
    let rep = json!({
        "verdict": if proved { "proved" } else { verdict }, "search": verdict, "check_edges": ok1, "min_box_side": min_width, "area_log_tau": area_stats, "area_certificate": area_cert, "area_nonpositive_cells": neg_cells,
        "cells": n, "passes": passes, "round_failures": round_fail, "out_of_chart": out_of_chart, "out_of_chart_cells": bad_cells, "out_of_chart_info": bad_info,
        "psi_width_median": psi_w[n / 2], "psi_width_max": psi_w[n - 1], "width_max": wmax, "width_median": ws[n / 2],
        "s_range": [range[0], range[1]], "t_range": [range[2], range[3]],
        "seconds_psi": t_psi, "cells_cover": n_cover, "cells_kept": n, "removed_hulls": removed, "psi_from_cache": from_cache, "seconds": t0.elapsed().as_secs_f64(),
        "rules": {"split": r.split, "rounds": r.rounds, "patience": r.patience, "max_passes": r.max_passes, "max_width": r.max_width, "widen": r.widen}
    });
    (if proved { Some(b) } else { None }, rep)
}

fn rational(v: &Value) -> Result<Rational, String> {
    let s = v.as_str().ok_or("rational as a string expected")?;
    s.parse::<Rational>().map_err(|e| format!("{s}: {e}"))
}

/// JSON: {field, tau, grid: {lo: [q; 3], h: q}, cells: [[i, j, k], ...], start: [[s_lo, s_hi], [t_lo, t_hi]]}.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let r = Rules::standard();
    let field = parse_field(&d["field"])?;
    if field.len() != 3 {
        return Err("three components expected".into());
    }
    let tau = rational(&d["tau"])?;
    if tau <= 0 {
        return Err("tau must be positive".into());
    }
    let lo: Vec<Rational> =
        d["grid"]["lo"].as_array().ok_or("grid.lo missing")?.iter().map(rational).collect::<Result<_, _>>()?;
    if lo.len() != 3 {
        return Err("grid.lo of length 3 expected".into());
    }
    let h = rational(&d["grid"]["h"])?;
    if h <= 0 {
        return Err("grid.h must be positive".into());
    }
    let grid = Grid { lo: [lo[0].clone(), lo[1].clone(), lo[2].clone()], h };
    let cells: Vec<Cell> = d["cells"]
        .as_array()
        .ok_or("cells missing")?
        .iter()
        .map(|c| {
            let v: Vec<i64> = c.as_array().ok_or("cell")?.iter().filter_map(|x| x.as_i64()).collect();
            if v.len() == 3 {
                Ok([v[0], v[1], v[2]])
            } else {
                Err("cell of three integers expected".to_string())
            }
        })
        .collect::<Result<_, String>>()?;
    if cells.is_empty() {
        return Err("no cell".into());
    }
    let st = d["start"].as_array().ok_or("start box missing")?;
    let iv = |v: &Value| -> Result<Iv, String> {
        let a = v[0].as_f64().ok_or("start bound")?;
        let b = v[1].as_f64().ok_or("start bound")?;
        if a <= b {
            Ok(Iv { lo: a, hi: b })
        } else {
            Err("start box with lo ≤ hi expected".into())
        }
    };
    if st.len() != 2 {
        return Err("start box of dimension 2 expected".into());
    }
    let start = [iv(&st[0])?, iv(&st[1])?];
    let minv: [[Rational; 3]; 3] = match d.get("chart") {
        Some(c) if !c.is_null() => {
            let rows: Vec<Vec<Rational>> = c
                .as_array()
                .ok_or("chart: three rows of M⁻¹ expected")?
                .iter()
                .map(|row| row.as_array().ok_or("chart row")?.iter().map(rational).collect::<Result<Vec<_>, _>>())
                .collect::<Result<_, _>>()?;
            if rows.len() != 3 || rows.iter().any(|r| r.len() != 3) {
                return Err("chart: 3 × 3 expected".into());
            }
            std::array::from_fn(|i| std::array::from_fn(|j| rows[i][j].clone()))
        }
        _ => std::array::from_fn(|i| std::array::from_fn(|j| Rational::from((i == j) as i32))),
    };
    let exclude: Vec<Vec<(Rational, Rational)>> = match d.get("exclude") {
        Some(e) if !e.is_null() => e
            .as_array()
            .ok_or("exclude: list of boxes")?
            .iter()
            .map(|bx| {
                bx.as_array()
                    .filter(|a| a.len() == 3)
                    .ok_or("exclude box: three intervals")?
                    .iter()
                    .map(|iv| {
                        let a = iv.as_array().filter(|a| a.len() == 2).ok_or("interval [lo, hi]")?;
                        Ok((rational(&a[0])?, rational(&a[1])?))
                    })
                    .collect::<Result<Vec<_>, String>>()
            })
            .collect::<Result<_, _>>()?,
        _ => vec![],
    };
    if inverse3(&minv).is_none() {
        return Err("chart matrix singular".into());
    }
    let (boxes, mut rep) = cones(&field, &grid, cells, &tau, &start, &minv, d["psi_cache"].as_str(), &exclude, &r);
    if let (Some(b), Some(true)) = (boxes, d["return_boxes"].as_bool()) {
        rep["boxes"] = json!(b.iter().map(|x| [[x[0].lo, x[0].hi], [x[1].lo, x[1].hi]]).collect::<Vec<_>>());
    }
    Ok(rep)
}
