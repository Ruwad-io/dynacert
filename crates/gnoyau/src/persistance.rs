//! Persistance et lecture quantitative d'un graphe G (pistes/g-plus-loin/PLUS-LOIN.md), en arithmétique exacte :
//! - `dold` : coefficients de Dold a_n = Σ_{d | n} μ(n/d) i_d d'une suite d'indices i_p = ind(F^p) ; test des
//!   congruences de Dold (a_n ≡ 0 mod n), qui doivent tenir pour toute suite d'indices d'un ensemble isolé ;
//! - `d_n` : la quantité D_n du théorème D (indice de F^{2n} moins indice de F^n, portés par les points de période n),
//!   lue sur le graphe sous le théorème HC (une selle par chemin fermé, à retournement ⟺ s_ζ = −1) :
//!   D_n = Σ_{chemins fermés de longueur n} (s_ζ − 1) = tr(M±^n) − tr(A^n) ;
//! - `moyenne_cycle_max` / `moyenne_cycle_min` : moyenne de cycle extrémale (algorithme de Karp), en rationnels exacts :
//!   la borne haute du théorème S est max_ζ (1/|ζ|) Σ_{ε ∈ ζ} ℓ_ε = max_{f ∈ Circ₁} ⟨f, ℓ⟩.
//! Statut : énoncés de PLUS-LOIN.md (preuves IA, relecture IA en cours, aucune relecture humaine) ; ce module calcule.
use rug::{Integer, Rational};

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

/// Coefficients de Dold a_1, …, a_N de la suite i_1, …, i_N, et le booléen « a_n ≡ 0 mod n pour tout n ».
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

/// D_n = tr(M±^n) − tr(A^n), n = 1, …, pmax (théorème D, sous HC : −2 × nombre de points de selles à retournement).
pub fn d_n(adj: &[Vec<i64>], signee: &[Vec<i64>], pmax: usize) -> Vec<Integer> {
    let ta = traces(adj, pmax);
    let ts = traces(signee, pmax);
    ts.iter().zip(ta.iter()).map(|(s, a)| Integer::from(s - a)).collect()
}

/// Moyenne de cycle maximale (Karp 1978), exacte. `aretes` : (source, but, poids). None si le graphe n'a pas de cycle.
/// Karp : μ* = max_v min_{0 ≤ k < n} (D_n(v) − D_k(v)) / (n − k), D_k(v) = poids maximal d'un chemin de longueur
/// exactement k finissant en v (départ quelconque : D_0 = 0 partout).
pub fn moyenne_cycle_max(n: usize, aretes: &[(usize, usize, Rational)]) -> Option<Rational> {
    let mut d: Vec<Vec<Option<Rational>>> = vec![vec![Some(Rational::new()); n]];
    for k in 1..=n {
        let mut row: Vec<Option<Rational>> = vec![None; n];
        for (u, w, p) in aretes {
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
        let mut pire: Option<Rational> = None;
        for k in 0..n {
            if let Some(dk) = &d[k][v] {
                let q = Rational::from(&dn - dk) / Rational::from((n - k) as u64);
                if pire.as_ref().is_none_or(|y| q < *y) {
                    pire = Some(q);
                }
            }
        }
        if let Some(q) = pire {
            if best.as_ref().is_none_or(|y| q > *y) {
                best = Some(q);
            }
        }
    }
    best
}

/// Moyenne de cycle minimale : −max sur les poids opposés.
pub fn moyenne_cycle_min(n: usize, aretes: &[(usize, usize, Rational)]) -> Option<Rational> {
    let neg: Vec<(usize, usize, Rational)> = aretes.iter().map(|(u, w, p)| (*u, *w, Rational::from(-p))).collect();
    moyenne_cycle_max(n, &neg).map(|x| -x)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Graphe de Hénon (UNION §8) : N0 = 0, B_k = k + 1 ; N0→N0, N0→B0, B_k→B_{k+1}, B17→N0 ; signes −1 sur trois arêtes.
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
        assert!(ok, "congruences de Dold");
        // det(I − tM±) = 1 + t − t^19 : tr(M±^p) = (−1)^p pour p < 19, d'où ind = −(−1)^p
        for p in 1..19 {
            assert_eq!(ind[p - 1], if p % 2 == 1 { 1 } else { -1 });
        }
        // a_1 = 1 (le point fixe, selle à retournement : indice +1), a_2 = ind_2 − ind_1 = −2, a_n = 0 ensuite (n < 19)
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
        // n = 1 : un chemin fermé (la boucle), s = −1 : D_1 = −2 (le point fixe est une selle à retournement)
        assert_eq!(d[0], -2);
        // n = 2 : chemin N0N0N0, s = +1 : D_2 = 0
        assert_eq!(d[1], 0);
        // n = 19 : tr(A^19) = 1 (boucle^19) + 19 (grand cycle, 19 bases) ; signes : (−1)^19 = −1 et grand cycle
        // (−1)(−1) = +1 → tr(M±^19) = −1 + 19 = 18, tr(A^19) = 20 ; D_19 = −2
        assert_eq!(d[18], -2);
    }

    #[test]
    fn karp_petit() {
        // deux cycles : 0→0 de poids 3 (moyenne 3) ; 0→1→0 de poids 10 et −2 (moyenne 4)
        let ar = vec![(0, 0, Rational::from(3)), (0, 1, Rational::from(10)), (1, 0, Rational::from(-2))];
        assert_eq!(moyenne_cycle_max(2, &ar), Some(Rational::from(4)));
        assert_eq!(moyenne_cycle_min(2, &ar), Some(Rational::from(3)));
        // sans cycle
        assert_eq!(moyenne_cycle_max(2, &[(0, 1, Rational::from(1))]), None);
    }

    #[test]
    fn karp_henon_sommets_du_polytope() {
        // poids rationnels quelconques : la moyenne max vaut max(boucle, grand cycle), les deux sommets de Circ₁
        let (_, _, ar) = henon();
        let w: Vec<(usize, usize, Rational)> = ar
            .iter()
            .enumerate()
            .map(|(i, &(u, v, _))| (u, v, Rational::from(((i * 7) % 11) as i64 - 3) / Rational::from(5)))
            .collect();
        let boucle = w[0].2.clone();
        let grand: Rational = w[1..].iter().fold(Rational::new(), |s, x| s + &x.2) / Rational::from(19);
        let attendu = if boucle > grand { boucle.clone() } else { grand.clone() };
        assert_eq!(moyenne_cycle_max(19, &w), Some(attendu));
        let attendu_min = if boucle < grand { boucle } else { grand };
        assert_eq!(moyenne_cycle_min(19, &w), Some(attendu_min));
    }
}
