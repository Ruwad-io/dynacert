//! LP du théorème MH-F (mesure-hyperbolicite-g/THEORIE-MH.md §I.4 bis) : alternative infinitésimale pour l'aire des
//! plans d'un flot de ℝ³, lue comme direction de la normale sous le flot adjoint.
//!
//! Sur des points de test (x, n) (|n| = 1), avec A = DX(x) :
//!   ψ_a(x, n) = tr A − ⟨Aᵀn, n⟩ ;   X̂(x, n) = (X(x), −Aᵀn + ⟨Aᵀn, n⟩ n) ;
//!   ligne : ψ_a + Σ_k a_k (X̂ m_k)(x, n) ≥ c + t,  m_k(x, n) = x^α n^β (|β| pair : fonction de [n]).
//! Le module ne fait que **monter** le LP (une ligne par point) ; gnoyau::lp le résout ; rien n'est prouvé ici. Les
//! points de test sont fournis par l'appelant (orchestration Python).
use crate::lp::{Forme, ProblemeLp};

/// Champ polynomial : pour chaque composante, liste (exposants, coefficient).
pub type Champ = Vec<Vec<(Vec<u32>, f64)>>;

fn monome(e: &[u32], x: &[f64]) -> f64 {
    e.iter().zip(x).map(|(&k, &v)| v.powi(k as i32)).product()
}

fn eval(c: &[(Vec<u32>, f64)], x: &[f64]) -> f64 {
    c.iter().map(|(e, a)| a * monome(e, x)).sum()
}

/// ∂/∂x_j d'un polynôme.
fn derive(c: &[(Vec<u32>, f64)], j: usize, x: &[f64]) -> f64 {
    c.iter()
        .filter(|(e, _)| e[j] > 0)
        .map(|(e, a)| {
            let mut f = e.clone();
            f[j] -= 1;
            a * e[j] as f64 * monome(&f, x)
        })
        .sum()
}

/// Exposants (α, β) : |α| ≤ dx, |β| ∈ {0, 2, …, dn} pair.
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

/// Monte le LP (forme marge) ; `points` : (x, n) avec |n| = 1 ; `echelle` : x est remplacé par x / echelle dans la base
/// (conditionnement), sans changer le champ.
pub fn monter(
    champ: &Champ,
    points: &[([f64; 3], [f64; 3])],
    b: &[(Vec<u32>, Vec<u32>)],
    c: f64,
    echelle: f64,
) -> ProblemeLp {
    let mut l = vec![];
    let mut psi = vec![];
    for (i, (x, n)) in points.iter().enumerate() {
        let a: Vec<Vec<f64>> = (0..3).map(|r| (0..3).map(|j| derive(&champ[r], j, x)).collect()).collect();
        let atn: Vec<f64> = (0..3).map(|j| (0..3).map(|r| a[r][j] * n[r]).sum()).collect();
        let q: f64 = (0..3).map(|j| atn[j] * n[j]).sum();
        let tr = a[0][0] + a[1][1] + a[2][2];
        psi.push(tr - q);
        let xd: Vec<f64> = (0..3).map(|r| eval(&champ[r], x)).collect();
        let nd: Vec<f64> = (0..3).map(|j| -atn[j] + q * n[j]).collect();
        let xs: Vec<f64> = x.iter().map(|v| v / echelle).collect();
        for (k, (al, be)) in b.iter().enumerate() {
            let mn = monome(be, n);
            let mx = monome(al, &xs);
            // X̂ m = Σ_j ∂_{x_j} m · Ẋ_j + Σ_j ∂_{n_j} m · ṅ_j
            let mut v = 0.0;
            for j in 0..3 {
                if al[j] > 0 {
                    let mut f = al.clone();
                    f[j] -= 1;
                    v += al[j] as f64 * monome(&f, &xs) / echelle * mn * xd[j];
                }
                if be[j] > 0 {
                    let mut f = be.clone();
                    f[j] -= 1;
                    v += be[j] as f64 * monome(&f, n) * mx * nd[j];
                }
            }
            if v != 0.0 {
                l.push((i, k, v));
            }
        }
    }
    ProblemeLp { n_lignes: points.len(), n_base: b.len(), l, psi, c, forme: Forme::Marge }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Champ linéaire diagonal X = diag(−1, 2, 3) x : au point x = 0, l'aire du plan n^⊥ croît au taux tr A − ⟨Aᵀn, n⟩ ;
    /// pour n = e₁, plan (y, z) : 2 + 3 = 5.
    #[test]
    fn taux_aire_diagonal() {
        let ch: Champ = vec![vec![(vec![1, 0, 0], -1.0)], vec![(vec![0, 1, 0], 2.0)], vec![(vec![0, 0, 1], 3.0)]];
        let p = monter(&ch, &[([0.0; 3], [1.0, 0.0, 0.0])], &base(1, 2), 0.0, 1.0);
        assert!((p.psi[0] - 5.0).abs() < 1e-12);
    }
}
