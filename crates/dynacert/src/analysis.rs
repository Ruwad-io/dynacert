//! Reading of the checked tube graph (THEORIE-G §6 (b)–(c), §13), all in integers or exact rationals:
//! - homological Conley index of the abstract block: H₂ ≅ ker(I − M±), H₁ ≅ coker(I − M±) (exact Smith form);
//! - entropy: exact enclosure of ρ(A_𝒢) by Collatz–Wielandt (min and max of (A x)_i / x_i, x > 0 rational),
//!   h_top(F) ≥ log ρ(A_𝒢) (theorem G (c));
//! - periodic orbits: tr(A^p) closed paths of length p; at least one orbit per cycle, reversed junctions
//!   included (UNION C1, Dold index, without Pireddu–Zanolin); short simple cycles;
//! - Lefschetz index of F^p: L(F^p) = −tr(M±^p) (UNION C2); per cycle ζ: index −s_ζ, unstable
//!   multiplier of sign s_ζ (C3);
//! - exact polynomials det(I − tA) and det(I − tM±) (Newton identities on the traces); ρ(M±) ≤ ρ(A) can be read on the
//!   second one (U-D).
//! Status: formulas of THEORIE-G and UNION (AI-written proofs, not yet reviewed); this module only computes them.
use rug::{Integer, Rational};
use serde_json::{json, Value};

#[derive(Debug)]
pub struct Analysis {
    pub rank_i_minus_m: usize,
    /// H₂ = Z^{kernel_dim}
    pub kernel_dim: usize,
    /// H₁ = Z^{free rank} ⊕ ⊕ Z/d_i (invariant factors d_i > 1)
    pub h1_free: usize,
    pub h1_torsion: Vec<Integer>,
    pub rho_min: Rational,
    pub rho_max: Rational,
    pub min_entropy: f64,
    pub traces_a: Vec<Integer>,
    pub traces_m: Vec<Integer>,
    pub cycles: Vec<Vec<usize>>,
    /// coefficients of det(I − tA) and det(I − tM±), degrees 0..n
    pub det_i_minus_ta: Vec<Integer>,
    pub det_i_minus_tm: Vec<Integer>,
}

/// det(I − tX) from tr(X^p), p = 1..n (Newton identities: k c_k = −Σ_{j=1..k} tr(X^j) c_{k−j}).
pub fn det_i_minus_t(traces: &[Integer], n: usize) -> Vec<Integer> {
    let mut c = vec![Integer::from(1)];
    for k in 1..=n {
        let s = (1..=k).fold(Integer::new(), |s, j| s + Integer::from(&traces[j - 1] * &c[k - j]));
        let (q, r) = (-s).div_rem(Integer::from(k));
        assert!(r == 0, "Newton: inexact division");
        c.push(q);
    }
    while c.len() > 1 && *c.last().unwrap() == 0 {
        c.pop();
    }
    c
}

impl Analysis {
    pub fn json(&self) -> Value {
        json!({
            "conley": {"H2_rank": self.kernel_dim, "H1_free_rank": self.h1_free,
                       "H1_torsion": self.h1_torsion.iter().map(|d| d.to_string()).collect::<Vec<_>>(),
                       "rank_I_minus_Mpm": self.rank_i_minus_m},
            "spectral_radius": {"min": self.rho_min.to_string(), "max": self.rho_max.to_string(), "min_f64": self.rho_min.to_f64()},
            "min_entropy": self.min_entropy,
            "traces_A": self.traces_a.iter().map(|t| t.to_string()).collect::<Vec<_>>(),
            "traces_Mpm": self.traces_m.iter().map(|t| t.to_string()).collect::<Vec<_>>(),
            "lefschetz_Fp": self.traces_m.iter().map(|t| Integer::from(-t).to_string()).collect::<Vec<_>>(),
            "det_I_minus_tA": self.det_i_minus_ta.iter().map(|t| t.to_string()).collect::<Vec<_>>(),
            "det_I_minus_tMpm": self.det_i_minus_tm.iter().map(|t| t.to_string()).collect::<Vec<_>>(),
            "simple_cycles": self.cycles,
        })
    }
}

/// Invariant factors (Smith form) of an integer matrix: returns (rank, non-zero factors d_1 | d_2 | …).
pub fn smith(m: &[Vec<Integer>]) -> (usize, Vec<Integer>) {
    let mut a: Vec<Vec<Integer>> = m.to_vec();
    let (nr, nc) = (a.len(), a.first().map_or(0, |r| r.len()));
    let mut diag = vec![];
    let mut t = 0;
    while t < nr.min(nc) {
        // pivot: smallest non-zero |a_ij| in the submatrix
        let mut piv = None;
        for i in t..nr {
            for j in t..nc {
                if a[i][j] != 0
                    && piv.is_none_or(|(pi, pj): (usize, usize)| a[i][j].clone().abs() < a[pi][pj].clone().abs())
                {
                    piv = Some((i, j));
                }
            }
        }
        let Some((pi, pj)) = piv else { break };
        a.swap(t, pi);
        for r in a.iter_mut() {
            r.swap(t, pj);
        }
        loop {
            let mut finite = true;
            for i in t + 1..nr {
                if a[i][t] != 0 {
                    let q = Integer::from(&a[i][t] / &a[t][t]);
                    for j in t..nc {
                        let x = Integer::from(&q * &a[t][j]);
                        a[i][j] -= x;
                    }
                    if a[i][t] != 0 {
                        finite = false;
                        a.swap(t, i);
                    }
                }
            }
            for j in t + 1..nc {
                if a[t][j] != 0 {
                    let q = Integer::from(&a[t][j] / &a[t][t]);
                    for i in t..nr {
                        let x = Integer::from(&q * &a[i][t]);
                        a[i][j] -= x;
                    }
                    if a[t][j] != 0 {
                        finite = false;
                        for r in a.iter_mut() {
                            r.swap(t, j);
                        }
                    }
                }
            }
            if finite {
                // divisibility: a_tt must divide all the rest
                let mut bad_ = None;
                for i in t + 1..nr {
                    for j in t + 1..nc {
                        if Integer::from(&a[i][j] % &a[t][t]) != 0 {
                            bad_ = Some(i);
                        }
                    }
                }
                match bad_ {
                    None => break,
                    Some(i) => {
                        for j in t..nc {
                            let x = a[i][j].clone();
                            a[t][j] += x;
                        }
                    }
                }
            }
        }
        diag.push(a[t][t].clone().abs());
        t += 1;
    }
    (diag.len(), diag)
}

fn matpow_traces(m: &[Vec<Integer>], pmax: usize) -> Vec<Integer> {
    let n = m.len();
    let mut p = m.to_vec();
    let mut out = vec![];
    for _ in 0..pmax {
        out.push((0..n).fold(Integer::new(), |s, i| s + &p[i][i]));
        p = (0..n)
            .map(|i| {
                (0..n).map(|j| (0..n).fold(Integer::new(), |s, k| s + Integer::from(&p[i][k] * &m[k][j]))).collect()
            })
            .collect();
    }
    out
}

/// Strongly connected components (transitive closure, modest n).
pub fn components(a: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let n = a.len();
    let mut r: Vec<Vec<bool>> = (0..n).map(|i| (0..n).map(|j| i == j || a[i][j] > 0).collect()).collect();
    for k in 0..n {
        for i in 0..n {
            if r[i][k] {
                for j in 0..n {
                    if r[k][j] {
                        r[i][j] = true;
                    }
                }
            }
        }
    }
    let mut vu = vec![false; n];
    let mut out = vec![];
    for i in 0..n {
        if vu[i] {
            continue;
        }
        let c: Vec<usize> = (0..n).filter(|&j| r[i][j] && r[j][i]).collect();
        for &j in &c {
            vu[j] = true;
        }
        out.push(c);
    }
    out
}

/// Exact enclosure of ρ(A) for A ≥ 0, reducible graph allowed: ρ(A) = max_C ρ(A_C) over the strongly connected
/// components. On each non-trivial C, x > 0 obtained by powers of A_C + I (floating point, outside the proof; also converges
/// for a periodic component), then min_i (A_C x)_i/x_i ≤ ρ(A_C) ≤ max_i (A_C x)_i/x_i in exact rationals
/// (Collatz–Wielandt). Fix reported by an independent checker (rho_cw.py): without splitting, the lower bound
/// was 0 on a reducible graph.
pub fn collatz_wielandt(a: &[Vec<usize>]) -> (Rational, Rational) {
    let (mut lo, mut hi) = (Rational::new(), Rational::new());
    for c in components(a) {
        let m = c.len();
        let ac: Vec<Vec<u64>> = c.iter().map(|&i| c.iter().map(|&j| a[i][j] as u64).collect()).collect();
        if ac.iter().all(|r| r.iter().all(|&x| x == 0)) {
            continue;
        }
        let mut x = vec![1.0f64; m];
        for _ in 0..2000 {
            let y: Vec<f64> = (0..m).map(|i| x[i] + (0..m).map(|j| ac[i][j] as f64 * x[j]).sum::<f64>()).collect();
            let s = y.iter().cloned().fold(0.0, f64::max);
            x = y.iter().map(|v| (v / s).max(1e-300)).collect();
        }
        let xq: Vec<Rational> = x.iter().map(|v| Rational::from_f64(*v).unwrap()).collect();
        let r: Vec<Rational> = (0..m)
            .map(|i| {
                let ax = (0..m).fold(Rational::new(), |s, j| s + Rational::from(&xq[j] * ac[i][j]));
                ax / &xq[i]
            })
            .collect();
        let (l, h) = (r.iter().min().unwrap().clone(), r.iter().max().unwrap().clone());
        if l > lo {
            lo = l;
        }
        if h > hi {
            hi = h;
        }
    }
    (lo, hi)
}

/// Exact certificate of ρ(A) < 1 for a matrix A ≥ 0 with rational weights (weighted graph matrix): the smallest
/// K ≤ kmax such that all row sums of A^K are < 1 (then ‖A^K‖_∞ < 1, hence ρ(A) < 1). `None` if no
/// K ≤ kmax works (does not prove ρ ≥ 1). Used for the escape conditions (E1), (E2) of FLOT §3
/// (weights 1/m_ε and κ_ε per edge). Added on 2026-12-19.
pub fn weighted_radius_below_one(a: &[Vec<Rational>], kmax: usize) -> Option<usize> {
    let n = a.len();
    assert!(a.iter().all(|r| r.len() == n && r.iter().all(|x| *x >= 0)));
    let un = Rational::from(1);
    let mut v = vec![un.clone(); n]; // v = A^K · 1: row sums of A^K
    for k in 1..=kmax {
        v = (0..n).map(|i| (0..n).fold(Rational::new(), |s, j| s + Rational::from(&a[i][j] * &v[j]))).collect();
        if v.iter().all(|x| *x < un) {
            return Some(k);
        }
    }
    None
}

fn simple_cycles(a: &[Vec<usize>], lmax: usize) -> Vec<Vec<usize>> {
    let n = a.len();
    let mut out = vec![];
    fn dfs(a: &[Vec<usize>], debut: usize, v: usize, ch: &mut Vec<usize>, lmax: usize, out: &mut Vec<Vec<usize>>) {
        for w in 0..a.len() {
            if a[v][w] == 0 {
                continue;
            }
            if w == debut {
                out.push(ch.clone());
            } else if w > debut && !ch.contains(&w) && ch.len() < lmax {
                ch.push(w);
                dfs(a, debut, w, ch, lmax, out);
                ch.pop();
            }
        }
    }
    for s in 0..n {
        let mut ch = vec![s];
        dfs(a, s, s, &mut ch, lmax, &mut out);
        if out.len() > 1000 {
            break;
        }
    }
    out
}

/// Graph entropy. Transfer this number to dynamics only after proving the covering.
pub(crate) fn graph_entropy_lower(rho: &Rational) -> f64 {
    use rug::float::Round;
    if rho <= &1 {
        return 0.0;
    }
    let (mut h, _) = rug::Float::with_val_round(128, rho, Round::Down);
    h.ln_round(Round::Down);
    h.to_f64_round(Round::Down)
}

/// `adj[v][w]` = number of edges v → w; `signed[w][v]` = (M±)_{wv}.
pub fn analyze(adj: &[Vec<usize>], signed: &[Vec<i64>], pmax: usize) -> Analysis {
    let n = adj.len();
    let i_m: Vec<Vec<Integer>> =
        (0..n).map(|i| (0..n).map(|j| Integer::from((i == j) as i64 - signed[i][j])).collect()).collect();
    let (rank, factors) = smith(&i_m);
    let a_int: Vec<Vec<Integer>> = adj.iter().map(|r| r.iter().map(|&x| Integer::from(x)).collect()).collect();
    let m_int: Vec<Vec<Integer>> = signed.iter().map(|r| r.iter().map(|&x| Integer::from(x)).collect()).collect();
    let (rho_min, rho_max) = collatz_wielandt(adj);
    let all_a = matpow_traces(&a_int, pmax.max(n));
    let all_m = matpow_traces(&m_int, pmax.max(n));
    let min_entropy = graph_entropy_lower(&rho_min);
    Analysis {
        rank_i_minus_m: rank,
        kernel_dim: n - rank,
        h1_free: n - rank,
        h1_torsion: factors.into_iter().filter(|d| *d > 1).collect(),
        rho_min,
        rho_max,
        min_entropy,
        det_i_minus_ta: det_i_minus_t(&all_a, n),
        det_i_minus_tm: det_i_minus_t(&all_m, n),
        traces_a: all_a[..pmax].to_vec(),
        traces_m: all_m[..pmax].to_vec(),
        cycles: simple_cycles(adj, 6),
    }
}
