//! Polynômes tensoriels à m variables (degré propre à chaque variable), coefficients dans une arithmétique `Num`.
//! Rangement : multi-indice (k_0, …, k_{m-1}), la dernière variable varie le plus vite.
use crate::arith::{binom, Num};
use rug::Rational;

/// Boîte fermée ∏ [lo_i, hi_i], bornes rationnelles exactes.
pub type Boite = Vec<(Rational, Rational)>;

#[derive(Clone, Debug)]
pub struct Poly<N> {
    pub deg: Vec<usize>,
    pub c: Vec<N>,
}

impl<N: Num> Poly<N> {
    pub fn nvars(&self) -> usize {
        self.deg.len()
    }
    pub fn taille(deg: &[usize]) -> usize {
        deg.iter().map(|d| d + 1).product()
    }
    pub fn zeros(deg: Vec<usize>) -> Self {
        let n = Self::taille(&deg);
        Poly { deg, c: vec![N::zero(); n] }
    }
    /// pas (stride) de la variable `axe`
    pub fn pas(&self, axe: usize) -> usize {
        self.deg[axe + 1..].iter().map(|d| d + 1).product()
    }
    /// Construit à partir de monômes (exposants, coefficient rationnel).
    pub fn depuis_monomes(deg: Vec<usize>, mon: &[(Vec<usize>, Rational)]) -> Self {
        let mut p = Self::zeros(deg);
        for (e, q) in mon {
            assert_eq!(e.len(), p.nvars(), "nombre de variables");
            let mut idx = 0;
            for (i, &k) in e.iter().enumerate() {
                assert!(k <= p.deg[i], "exposant au-delà du degré déclaré");
                idx = idx * (p.deg[i] + 1) + k;
            }
            p.c[idx] = p.c[idx].add(&N::from_q(q));
        }
        p
    }
    /// Applique `f` à chaque fibre 1D le long de l'axe `axe` (coefficients a_0..a_d de cette variable).
    pub fn par_axe(&mut self, axe: usize, f: &dyn Fn(&[N]) -> Vec<N>) {
        let d = self.deg[axe];
        let s = self.pas(axe);
        let bloc = s * (d + 1);
        let mut fibre = Vec::with_capacity(d + 1);
        for base in (0..self.c.len()).step_by(bloc) {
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
    /// Évaluation (Horner variable par variable) en un point de coordonnées `x`.
    pub fn eval(&self, x: &[N]) -> N {
        let mut p = self.clone();
        let mut deg = p.deg.clone();
        // réduit la dernière variable, puis la précédente, etc.
        for axe in (0..deg.len()).rev() {
            let d = deg[axe];
            let n_ext = p.c.len() / (d + 1);
            let mut out = Vec::with_capacity(n_ext);
            for e in 0..n_ext {
                let mut acc = N::zero();
                for k in (0..=d).rev() {
                    acc = acc.mul(&x[axe]).add(&p.c[e * (d + 1) + k]);
                }
                out.push(acc);
            }
            p.c = out;
            deg.pop();
        }
        p.c[0].clone()
    }
}

/// Fibre a(x) ↦ coefficients de a(lo + w t) en t (décalage de Taylor puis mise à l'échelle).
pub fn substitue_affine<N: Num>(a: &[N], lo: &N, w: &N) -> Vec<N> {
    let d = a.len() - 1;
    // Horner décalé : b = a(lo + s), coefficients en s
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

/// Matrice exacte de passage monômes → Bernstein sur [0, 1], degré d : B[k][j] = C(k, j) / C(d, j) pour j ≤ k.
pub fn matrice_bernstein(d: usize) -> Vec<Vec<Rational>> {
    (0..=d)
        .map(|k| {
            (0..=d)
                .map(|j| if j <= k { Rational::from((binom(k, j), binom(d, j))) } else { Rational::new() })
                .collect()
        })
        .collect()
}
