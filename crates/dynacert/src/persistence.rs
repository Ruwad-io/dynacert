//! Persistence and quantitative reading of a G graph (PLUS-LOIN), in exact arithmetic:
//! - `dold`: Dold coefficients a_n = Σ_{d | n} μ(n/d) i_d of a sequence of indices i_p = ind(F^p); test of the
//!   Dold congruences (a_n ≡ 0 mod n), which must hold for every index sequence of an isolated set;
//! - `d_n`: the quantity D_n of theorem D (index of F^{2n} minus index of F^n, carried by the points of period n),
//!   read on the graph under theorem HC (one saddle per closed path, flip saddle ⟺ s_ζ = −1):
//!   D_n = Σ_{closed paths of length n} (s_ζ − 1) = tr(M±^n) − tr(A^n);
//! - `max_cycle_mean` / `min_cycle_mean`: extremal cycle mean (Karp's algorithm), in exact rationals:
//!   the upper bound of theorem S is max_ζ (1/|ζ|) Σ_{ε ∈ ζ} ℓ_ε = max_{f ∈ Circ₁} ⟨f, ℓ⟩.
//! Status: statements of PLUS-LOIN (AI-written proofs, AI review in progress, no human review); this module computes.
use rug::{Integer, Rational};

pub mod action_cover;
pub mod active_price;
pub mod affine_roundtrip;
pub mod allen_cahn;
pub mod automatic_balance;
pub mod automaton_tableau;
pub mod belief_library;
mod binary;
pub mod box_power;
pub mod branch_pressure;
pub mod bus_guard;
pub mod causal_cover;
pub mod chain_gain;
mod dyadic_product;
pub mod entropy_probe;
pub mod fluid_tail;
pub mod forecast_balance;
pub mod gram_tail;
pub mod gate_span;
pub mod grid_contact;
pub mod knowledge;
pub mod ks_modes;
pub mod lemma_cover;
pub mod local_ports;
pub mod local_repair;
mod matrix_game;
mod mechanical;
pub mod memory_rate;
pub mod metric_rate;
pub mod majority_trace;
pub mod mixed_obstruction;
pub mod mixing_radius;
pub mod modal_floor;
pub mod mode_probe;
pub mod moment_contact;
pub mod orbit_budget;
pub mod orbit_envelope;
pub mod orbit_horizon;
pub mod posterior_reach;
pub mod power_invariant;
pub mod power_probe;
pub mod prefix_energy;
pub mod priority_capacity;
mod probability;
pub mod profile_chain;
pub mod profile_cuts;
pub mod profile_parity;
pub mod profile_roles;
pub mod profile_vote;
pub mod profile_width;
pub mod proof_balance;
pub mod quadratic_return;
pub mod query_exposure;
pub mod query_memory;
mod quotient;
pub mod record_tail;
pub mod retry_word;
pub mod rule_escape;
pub mod safe_load;
pub mod sector_response;
pub mod shattered_columns;
pub mod sign_rank;
pub mod sofic_entropy;
pub mod sparse_clock;
pub mod squeeze;
pub mod stack;
pub mod switch_rate;
pub mod test_cover;
pub mod trace_cuts;
pub(crate) mod transfer;
pub mod transition;
pub mod tree_ports;
pub mod word_factors;

fn mobius(mut n: u64) -> i64 {
    let mut r = 1i64;
    let mut p = 2u64;
    while p * p <= n {
        if n % p == 0 {
            n /= p;
            if n % p == 0 {
                return 0;
            }
            r = -r;
        }
        p += 1;
    }
    if n > 1 {
        r = -r;
    }
    r
}

/// Dold coefficients a_1, …, a_N of the sequence i_1, …, i_N, and the boolean "a_n ≡ 0 mod n for every n".
pub fn dold(i: &[Integer]) -> (Vec<Integer>, bool) {
    let n = i.len();
    let mut a = vec![];
    let mut ok = true;
    for k in 1..=n {
        let mut s = Integer::new();
        for d in 1..=k {
            if k % d == 0 {
                let m = mobius((k / d) as u64);
                if m != 0 {
                    s += Integer::from(&i[d - 1] * m);
                }
            }
        }
        if Integer::from(s.mod_u(k as u32)) != 0 {
            ok = false;
        }
        a.push(s);
    }
    (a, ok)
}

fn traces(m: &[Vec<i64>], pmax: usize) -> Vec<Integer> {
    let n = m.len();
    let mi: Vec<Vec<Integer>> = m.iter().map(|r| r.iter().map(|&x| Integer::from(x)).collect()).collect();
    let mut p = mi.clone();
    let mut out = vec![];
    for _ in 0..pmax {
        out.push((0..n).fold(Integer::new(), |s, i| s + &p[i][i]));
        p = (0..n)
            .map(|i| {
                (0..n).map(|j| (0..n).fold(Integer::new(), |s, k| s + Integer::from(&p[i][k] * &mi[k][j]))).collect()
            })
            .collect();
    }
    out
}

/// D_n = tr(M±^n) − tr(A^n), n = 1, …, pmax (theorem D, under HC: −2 × number of flip saddle points).
pub fn d_n(adj: &[Vec<i64>], signed: &[Vec<i64>], pmax: usize) -> Vec<Integer> {
    let ta = traces(adj, pmax);
    let ts = traces(signed, pmax);
    ts.iter().zip(ta.iter()).map(|(s, a)| Integer::from(s - a)).collect()
}

/// Maximum cycle mean (Karp 1978), exact. `edges`: (source, target, weight). None if the graph has no cycle.
/// Karp: μ* = max_v min_{0 ≤ k < n} (D_n(v) − D_k(v)) / (n − k), D_k(v) = maximum weight of a path of length
/// exactly k ending at v (any start: D_0 = 0 everywhere).
pub fn max_cycle_mean(n: usize, edges: &[(usize, usize, Rational)]) -> Option<Rational> {
    karp(n, edges).map(|(value, _)| value)
}

/// Keep the path values for extracting primal and dual certificates without solving again.
fn karp(n: usize, edges: &[(usize, usize, Rational)]) -> Option<(Rational, Vec<Vec<Option<Rational>>>)> {
    let mut d: Vec<Vec<Option<Rational>>> = vec![vec![Some(Rational::new()); n]];
    for k in 1..=n {
        let mut row: Vec<Option<Rational>> = vec![None; n];
        for (u, w, p) in edges {
            if let Some(x) = &d[k - 1][*u] {
                let val = Rational::from(x + p);
                if row[*w].as_ref().is_none_or(|y| val > *y) {
                    row[*w] = Some(val);
                }
            }
        }
        d.push(row);
    }
    let mut best: Option<Rational> = None;
    for v in 0..n {
        let dn = match &d[n][v] {
            Some(x) => x.clone(),
            None => continue,
        };
        let mut worst: Option<Rational> = None;
        for k in 0..n {
            if let Some(dk) = &d[k][v] {
                let q = Rational::from(&dn - dk) / Rational::from((n - k) as u64);
                if worst.as_ref().is_none_or(|y| q < *y) {
                    worst = Some(q);
                }
            }
        }
        if let Some(q) = worst {
            if best.as_ref().is_none_or(|y| q > *y) {
                best = Some(q);
            }
        }
    }
    best.map(|value| (value, d))
}

/// Minimum cycle mean: −max over the opposite weights.
pub fn min_cycle_mean(n: usize, edges: &[(usize, usize, Rational)]) -> Option<Rational> {
    let neg: Vec<(usize, usize, Rational)> = edges.iter().map(|(u, w, p)| (*u, *w, Rational::from(-p))).collect();
    max_cycle_mean(n, &neg).map(|x| -x)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Hénon graph (UNION §8): N0 = 0, B_k = k + 1; N0→N0, N0→B0, B_k→B_{k+1}, B17→N0; signs −1 on three edges.
    fn henon() -> (Vec<Vec<i64>>, Vec<Vec<i64>>, Vec<(usize, usize, i64)>) {
        let n = 19;
        let mut ar = vec![(0, 0, -1), (0, 1, -1)];
        for k in 0..17 {
            ar.push((k + 1, k + 2, 1));
        }
        ar.push((18, 0, -1));
        let mut a = vec![vec![0i64; n]; n];
        let mut s = vec![vec![0i64; n]; n];
        for &(u, w, sg) in &ar {
            a[w][u] += 1;
            s[w][u] += sg;
        }
        (a, s, ar)
    }

    #[test]
    fn dold_henon() {
        let (_, s, _) = henon();
        let t = traces(&s, 40);
        let ind: Vec<Integer> = t.iter().map(|x| Integer::from(-x)).collect();
        let (a, ok) = dold(&ind);
        assert!(ok, "Dold congruences");
        // det(I − tM±) = 1 + t − t^19: tr(M±^p) = (−1)^p for p < 19, hence ind = −(−1)^p
        for p in 1..19 {
            assert_eq!(ind[p - 1], if p % 2 == 1 { 1 } else { -1 });
        }
        // a_1 = 1 (the fixed point, a flip saddle: index +1), a_2 = ind_2 − ind_1 = −2, a_n = 0 afterwards (n < 19)
        assert_eq!(a[0], 1);
        assert_eq!(a[1], -2);
        for k in 3..19 {
            assert_eq!(a[k - 1], 0, "a_{}", k);
        }
    }

    #[test]
    fn d_n_henon() {
        let (a, s, _) = henon();
        let d = d_n(&a, &s, 20);
        // n = 1: one closed path (the loop), s = −1: D_1 = −2 (the fixed point is a flip saddle)
        assert_eq!(d[0], -2);
        // n = 2: path N0N0N0, s = +1: D_2 = 0
        assert_eq!(d[1], 0);
        // n = 19: tr(A^19) = 1 (loop^19) + 19 (big cycle, 19 bases); signs: (−1)^19 = −1 and big cycle
        // (−1)(−1) = +1 → tr(M±^19) = −1 + 19 = 18, tr(A^19) = 20; D_19 = −2
        assert_eq!(d[18], -2);
    }

    #[test]
    fn karp_small() {
        // two cycles: 0→0 with weight 3 (mean 3); 0→1→0 with weights 10 and −2 (mean 4)
        let ar = vec![(0, 0, Rational::from(3)), (0, 1, Rational::from(10)), (1, 0, Rational::from(-2))];
        assert_eq!(max_cycle_mean(2, &ar), Some(Rational::from(4)));
        assert_eq!(min_cycle_mean(2, &ar), Some(Rational::from(3)));
        // no cycle
        assert_eq!(max_cycle_mean(2, &[(0, 1, Rational::from(1))]), None);
    }

    #[test]
    fn karp_henon_polytope_vertices() {
        // arbitrary rational weights: the max mean equals max(loop, big cycle), the two vertices of Circ₁
        let (_, _, ar) = henon();
        let w: Vec<(usize, usize, Rational)> = ar
            .iter()
            .enumerate()
            .map(|(i, &(u, v, _))| (u, v, Rational::from(((i * 7) % 11) as i64 - 3) / Rational::from(5)))
            .collect();
        let loop_ = w[0].2.clone();
        let large: Rational = w[1..].iter().fold(Rational::new(), |s, x| s + &x.2) / Rational::from(19);
        let expected = if loop_ > large { loop_.clone() } else { large.clone() };
        assert_eq!(max_cycle_mean(19, &w), Some(expected));
        let expected_min = if loop_ < large { loop_ } else { large };
        assert_eq!(min_cycle_mean(19, &w), Some(expected_min));
    }
}
