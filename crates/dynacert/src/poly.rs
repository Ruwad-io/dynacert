//! Tensor polynomials in m variables (own degree per variable), coefficients in a `Num` arithmetic.
//! Storage: multi-index (k_0, …, k_{m-1}), the last variable varies fastest.
use crate::arith::{binom, Num};
use rug::Rational;

/// Closed box ∏ [lo_i, hi_i], exact rational bounds.
pub type BoxDomain = Vec<(Rational, Rational)>;

#[derive(Clone, Debug)]
pub struct Poly<N> {
    pub deg: Vec<usize>,
    pub c: Vec<N>,
}

impl<N: Num> Poly<N> {
    pub fn nvars(&self) -> usize {
        self.deg.len()
    }
    pub fn size(deg: &[usize]) -> usize {
        deg.iter().map(|d| d + 1).product()
    }
    pub fn zeros(deg: Vec<usize>) -> Self {
        let n = Self::size(&deg);
        Poly { deg, c: vec![N::zero(); n] }
    }
    /// stride of variable `axis`
    pub fn step(&self, axis: usize) -> usize {
        self.deg[axis + 1..].iter().map(|d| d + 1).product()
    }
    /// Build from monomials (exponents, rational coefficient).
    pub fn from_monomials(deg: Vec<usize>, mon: &[(Vec<usize>, Rational)]) -> Self {
        let mut p = Self::zeros(deg);
        for (e, q) in mon {
            assert_eq!(e.len(), p.nvars(), "number of variables");
            let mut idx = 0;
            for (i, &k) in e.iter().enumerate() {
                assert!(k <= p.deg[i], "exponent beyond the declared degree");
                idx = idx * (p.deg[i] + 1) + k;
            }
            p.c[idx] = p.c[idx].add(&N::from_q(q));
        }
        p
    }
    /// Apply `f` to each 1D fibre along axis `axis` (coefficients a_0..a_d of that variable).
    pub fn per_axis(&mut self, axis: usize, f: &dyn Fn(&[N]) -> Vec<N>) {
        let d = self.deg[axis];
        let s = self.step(axis);
        let block = s * (d + 1);
        let mut fibre = Vec::with_capacity(d + 1);
        for base in (0..self.c.len()).step_by(block) {
            for r in 0..s {
                fibre.clear();
                for k in 0..=d {
                    fibre.push(self.c[base + r + k * s].clone());
                }
                let g = f(&fibre);
                for k in 0..=d {
                    self.c[base + r + k * s] = g[k].clone();
                }
            }
        }
    }
    /// Evaluation (Horner, variable by variable) at the point `x`.
    pub fn eval(&self, x: &[N]) -> N {
        let mut p = self.clone();
        let mut deg = p.deg.clone();
        // reduce the last variable, then the previous one, etc.
        for axis in (0..deg.len()).rev() {
            let d = deg[axis];
            let n_ext = p.c.len() / (d + 1);
            let mut out = Vec::with_capacity(n_ext);
            for e in 0..n_ext {
                let mut acc = N::zero();
                for k in (0..=d).rev() {
                    acc = acc.mul(&x[axis]).add(&p.c[e * (d + 1) + k]);
                }
                out.push(acc);
            }
            p.c = out;
            deg.pop();
        }
        p.c[0].clone()
    }
}

/// Fibre a(x) ↦ coefficients of a(lo + w t) in t (Taylor shift, then scaling).
pub fn substitute_affine<N: Num>(a: &[N], lo: &N, w: &N) -> Vec<N> {
    let d = a.len() - 1;
    // shifted Horner: b = a(lo + s), coefficients in s
    let mut b = a.to_vec();
    for i in 0..d {
        for j in (i..d).rev() {
            b[j] = b[j].add(&lo.mul(&b[j + 1]));
        }
    }
    // s = w t
    let mut wk = N::from_i64(1);
    for k in 0..=d {
        b[k] = b[k].mul(&wk);
        wk = wk.mul(w);
    }
    b
}

/// Exact monomial → Bernstein change-of-basis matrix on [0, 1], degree d: B[k][j] = C(k, j) / C(d, j) for j ≤ k.
pub fn bernstein_matrix(d: usize) -> Vec<Vec<Rational>> {
    (0..=d)
        .map(|k| {
            (0..=d).map(|j| if j <= k { Rational::from((binom(k, j), binom(d, j))) } else { Rational::new() }).collect()
        })
        .collect()
}
