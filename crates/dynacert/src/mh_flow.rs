//! LP of theorem MH-F (THEORIE-MH §I.4 bis): infinitesimal alternative for the area of
//! planes of a flow on ℝ³, read as the direction of the normal under the adjoint flow.
//!
//! On test points (x, n) (|n| = 1), with A = DX(x):
//!   ψ_a(x, n) = tr A − ⟨Aᵀn, n⟩;   X̂(x, n) = (X(x), −Aᵀn + ⟨Aᵀn, n⟩ n);
//!   row: ψ_a + Σ_k a_k (X̂ m_k)(x, n) ≥ c + t,  m_k(x, n) = x^α n^β (|β| even: function of [n]).
//! The module only **builds** the LP (one row per point); dynacert::lp solves it; nothing is proved here. The
//! test points are provided by the caller (Python orchestration).
use crate::lp::{Form, LpProblem};

/// Polynomial field: for each component, list of (exponents, coefficient).
pub type Field = Vec<Vec<(Vec<u32>, f64)>>;

fn monomial(e: &[u32], x: &[f64]) -> f64 {
    e.iter().zip(x).map(|(&k, &v)| v.powi(k as i32)).product()
}

fn eval(c: &[(Vec<u32>, f64)], x: &[f64]) -> f64 {
    c.iter().map(|(e, a)| a * monomial(e, x)).sum()
}

/// ∂/∂x_j of a polynomial.
fn derive(c: &[(Vec<u32>, f64)], j: usize, x: &[f64]) -> f64 {
    c.iter()
        .filter(|(e, _)| e[j] > 0)
        .map(|(e, a)| {
            let mut f = e.clone();
            f[j] -= 1;
            a * e[j] as f64 * monomial(&f, x)
        })
        .sum()
}

/// Exponents (α, β): |α| ≤ dx, |β| ∈ {0, 2, …, dn} even.
pub fn base(dx: u32, dn: u32) -> Vec<(Vec<u32>, Vec<u32>)> {
    let mut v = vec![];
    for a0 in 0..=dx {
        for a1 in 0..=dx - a0 {
            for a2 in 0..=dx - a0 - a1 {
                for b0 in 0..=dn {
                    for b1 in 0..=dn - b0 {
                        for b2 in 0..=dn - b0 - b1 {
                            if (b0 + b1 + b2) % 2 == 0 {
                                v.push((vec![a0, a1, a2], vec![b0, b1, b2]));
                            }
                        }
                    }
                }
            }
        }
    }
    v
}

/// Build the LP (margin form); `points`: (x, n) with |n| = 1; `scale`: x is replaced by x / scale in the basis
/// (conditioning), without changing the field.
pub fn build_lp(
    field: &Field,
    points: &[([f64; 3], [f64; 3])],
    b: &[(Vec<u32>, Vec<u32>)],
    c: f64,
    scale: f64,
) -> LpProblem {
    let mut l = vec![];
    let mut psi = vec![];
    for (i, (x, n)) in points.iter().enumerate() {
        let a: Vec<Vec<f64>> = (0..3).map(|r| (0..3).map(|j| derive(&field[r], j, x)).collect()).collect();
        let atn: Vec<f64> = (0..3).map(|j| (0..3).map(|r| a[r][j] * n[r]).sum()).collect();
        let q: f64 = (0..3).map(|j| atn[j] * n[j]).sum();
        let tr = a[0][0] + a[1][1] + a[2][2];
        psi.push(tr - q);
        let xd: Vec<f64> = (0..3).map(|r| eval(&field[r], x)).collect();
        let nd: Vec<f64> = (0..3).map(|j| -atn[j] + q * n[j]).collect();
        let xs: Vec<f64> = x.iter().map(|v| v / scale).collect();
        for (k, (al, be)) in b.iter().enumerate() {
            let mn = monomial(be, n);
            let mx = monomial(al, &xs);
            // X̂ m = Σ_j ∂_{x_j} m · Ẋ_j + Σ_j ∂_{n_j} m · ṅ_j
            let mut v = 0.0;
            for j in 0..3 {
                if al[j] > 0 {
                    let mut f = al.clone();
                    f[j] -= 1;
                    v += al[j] as f64 * monomial(&f, &xs) / scale * mn * xd[j];
                }
                if be[j] > 0 {
                    let mut f = be.clone();
                    f[j] -= 1;
                    v += be[j] as f64 * monomial(&f, n) * mx * nd[j];
                }
            }
            if v != 0.0 {
                l.push((i, k, v));
            }
        }
    }
    LpProblem { n_rows: points.len(), n_base: b.len(), l, psi, c, form: Form::Margin }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Diagonal linear field X = diag(−1, 2, 3) x: at the point x = 0, the area of the plane n^⊥ grows at rate tr A − ⟨Aᵀn, n⟩;
    /// for n = e₁, plane (y, z): 2 + 3 = 5.
    #[test]
    fn diagonal_area_rate() {
        let ch: Field = vec![vec![(vec![1, 0, 0], -1.0)], vec![(vec![0, 1, 0], 2.0)], vec![(vec![0, 0, 1], 3.0)]];
        let p = build_lp(&ch, &[([0.0; 3], [1.0, 0.0, 0.0])], &base(1, 2), 0.0, 1.0);
        assert!((p.psi[0] - 5.0).abs() < 1e-12);
    }
}
