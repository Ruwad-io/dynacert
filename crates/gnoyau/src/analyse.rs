//! Lecture du graphe de tubes vérifié (THEORIE-G §6 (b)–(c), §13), tout en entiers ou rationnels exacts :
//! - indice de Conley homologique du bloc abstrait : H₂ ≅ ker(I − M±), H₁ ≅ coker(I − M±) (forme de Smith exacte) ;
//! - entropie : encadrement exact de ρ(A_𝒢) par Collatz–Wielandt (min et max de (A x)_i / x_i, x > 0 rationnel),
//!   h_top(F) ≥ log ρ(A_𝒢) (théorème G (c)) ;
//! - orbites périodiques : tr(A^p) chemins fermés de longueur p ; au moins une orbite par cycle, jonctions renversées
//!   comprises (union-g/UNION.md C1, indice de Dold, sans Pireddu–Zanolin) ; cycles simples courts ;
//! - indice de Lefschetz de F^p : L(F^p) = −tr(M±^p) (UNION.md C2) ; par cycle ζ : indice −s_ζ, multiplicateur
//!   instable de signe s_ζ (C3) ;
//! - polynômes exacts det(I − tA) et det(I − tM±) (identités de Newton sur les traces) ; ρ(M±) ≤ ρ(A) se lit sur le
//!   second (U-D).
//! Statut : formules de THEORIE-G et UNION.md (preuves de l'IA, non relues) ; ce module ne fait que les calculer.
use rug::{Integer, Rational};
use serde_json::{json, Value};

#[derive(Debug)]
pub struct Analyse {
    pub rang_i_moins_m: usize,
    /// H₂ = Z^{dim_noyau}
    pub dim_noyau: usize,
    /// H₁ = Z^{rang libre} ⊕ ⊕ Z/d_i (facteurs invariants d_i > 1)
    pub h1_libre: usize,
    pub h1_torsion: Vec<Integer>,
    pub rho_min: Rational,
    pub rho_max: Rational,
    pub entropie_min: f64,
    pub traces_a: Vec<Integer>,
    pub traces_m: Vec<Integer>,
    pub cycles: Vec<Vec<usize>>,
    /// coefficients de det(I − tA) et det(I − tM±), degrés 0..n
    pub det_i_moins_ta: Vec<Integer>,
    pub det_i_moins_tm: Vec<Integer>,
}

/// det(I − tX) à partir de tr(X^p), p = 1..n (identités de Newton : k c_k = −Σ_{j=1..k} tr(X^j) c_{k−j}).
pub fn det_i_moins_t(traces: &[Integer], n: usize) -> Vec<Integer> {
    let mut c = vec![Integer::from(1)];
    for k in 1..=n {
        let s = (1..=k).fold(Integer::new(), |s, j| s + Integer::from(&traces[j - 1] * &c[k - j]));
        let (q, r) = (-s).div_rem(Integer::from(k));
        assert!(r == 0, "Newton : division non exacte");
        c.push(q);
    }
    while c.len() > 1 && *c.last().unwrap() == 0 {
        c.pop();
    }
    c
}

impl Analyse {
    pub fn json(&self) -> Value {
        json!({
            "conley": {"H2_rang": self.dim_noyau, "H1_rang_libre": self.h1_libre,
                       "H1_torsion": self.h1_torsion.iter().map(|d| d.to_string()).collect::<Vec<_>>(),
                       "rang_I_moins_Mpm": self.rang_i_moins_m},
            "rayon_spectral": {"min": self.rho_min.to_string(), "max": self.rho_max.to_string(), "min_f64": self.rho_min.to_f64()},
            "entropie_min": self.entropie_min,
            "traces_A": self.traces_a.iter().map(|t| t.to_string()).collect::<Vec<_>>(),
            "traces_Mpm": self.traces_m.iter().map(|t| t.to_string()).collect::<Vec<_>>(),
            "lefschetz_Fp": self.traces_m.iter().map(|t| Integer::from(-t).to_string()).collect::<Vec<_>>(),
            "det_I_moins_tA": self.det_i_moins_ta.iter().map(|t| t.to_string()).collect::<Vec<_>>(),
            "det_I_moins_tMpm": self.det_i_moins_tm.iter().map(|t| t.to_string()).collect::<Vec<_>>(),
            "cycles_simples": self.cycles,
        })
    }
}

/// Facteurs invariants (forme de Smith) d'une matrice entière : rend (rang, facteurs non nuls d_1 | d_2 | …).
pub fn smith(m: &[Vec<Integer>]) -> (usize, Vec<Integer>) {
    let mut a: Vec<Vec<Integer>> = m.to_vec();
    let (nr, nc) = (a.len(), a.first().map_or(0, |r| r.len()));
    let mut diag = vec![];
    let mut t = 0;
    while t < nr.min(nc) {
        // pivot : plus petit |a_ij| non nul dans la sous-matrice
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
            let mut fini = true;
            for i in t + 1..nr {
                if a[i][t] != 0 {
                    let q = Integer::from(&a[i][t] / &a[t][t]);
                    for j in t..nc {
                        let x = Integer::from(&q * &a[t][j]);
                        a[i][j] -= x;
                    }
                    if a[i][t] != 0 {
                        fini = false;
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
                        fini = false;
                        for r in a.iter_mut() {
                            r.swap(t, j);
                        }
                    }
                }
            }
            if fini {
                // divisibilité : a_tt doit diviser tout le reste
                let mut mauvais = None;
                for i in t + 1..nr {
                    for j in t + 1..nc {
                        if Integer::from(&a[i][j] % &a[t][t]) != 0 {
                            mauvais = Some(i);
                        }
                    }
                }
                match mauvais {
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

/// Composantes fortement connexes (fermeture transitive, n modeste).
pub fn composantes(a: &[Vec<usize>]) -> Vec<Vec<usize>> {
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

/// Encadrement exact de ρ(A) pour A ≥ 0, graphe réductible permis : ρ(A) = max_C ρ(A_C) sur les composantes fortement
/// connexes. Sur chaque C non triviale, x > 0 obtenu par puissances de A_C + I (flottant, hors preuve ; converge aussi
/// pour une composante périodique), puis min_i (A_C x)_i/x_i ≤ ρ(A_C) ≤ max_i (A_C x)_i/x_i en rationnels exacts
/// (Collatz–Wielandt). Correction signalée par le fil cœur G (outils/rho_cw.py, e69c033) : sans découpage, le minorant
/// valait 0 sur un graphe réductible.
pub fn collatz_wielandt(a: &[Vec<usize>]) -> (Rational, Rational) {
    let (mut lo, mut hi) = (Rational::new(), Rational::new());
    for c in composantes(a) {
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

/// Certificat exact de ρ(A) < 1 pour une matrice A ≥ 0 à poids rationnels (matrice de graphe pondérée) : le plus petit
/// K ≤ kmax tel que toutes les sommes de lignes de A^K soient < 1 (alors ‖A^K‖_∞ < 1, donc ρ(A) < 1). `None` si aucun
/// K ≤ kmax ne convient (ne prouve pas ρ ≥ 1). Sert aux conditions de fuite (E1), (E2) de pistes/union-g/FLOT.md §3
/// (poids 1/m_ε et κ_ε par arête). Fil union de G, 19 déc. 2026.
pub fn rayon_pondere_sous_un(a: &[Vec<Rational>], kmax: usize) -> Option<usize> {
    let n = a.len();
    assert!(a.iter().all(|r| r.len() == n && r.iter().all(|x| *x >= 0)));
    let un = Rational::from(1);
    let mut v = vec![un.clone(); n]; // v = A^K · 1 : sommes de lignes de A^K
    for k in 1..=kmax {
        v = (0..n).map(|i| (0..n).fold(Rational::new(), |s, j| s + Rational::from(&a[i][j] * &v[j]))).collect();
        if v.iter().all(|x| *x < un) {
            return Some(k);
        }
    }
    None
}

fn cycles_simples(a: &[Vec<usize>], lmax: usize) -> Vec<Vec<usize>> {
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

/// `adj[v][w]` = nombre d'arêtes v → w ; `signee[w][v]` = (M±)_{wv}.
pub fn analyser(adj: &[Vec<usize>], signee: &[Vec<i64>], pmax: usize) -> Analyse {
    let n = adj.len();
    let i_m: Vec<Vec<Integer>> =
        (0..n).map(|i| (0..n).map(|j| Integer::from((i == j) as i64 - signee[i][j])).collect()).collect();
    let (rang, facteurs) = smith(&i_m);
    let a_int: Vec<Vec<Integer>> = adj.iter().map(|r| r.iter().map(|&x| Integer::from(x)).collect()).collect();
    let m_int: Vec<Vec<Integer>> = signee.iter().map(|r| r.iter().map(|&x| Integer::from(x)).collect()).collect();
    let (rho_min, rho_max) = collatz_wielandt(adj);
    let tous_a = matpow_traces(&a_int, pmax.max(n));
    let tous_m = matpow_traces(&m_int, pmax.max(n));
    let lm = rho_min.to_f64();
    let entropie_min = if rho_min > 1 { lm.ln().next_down().next_down() } else { 0.0 };
    Analyse {
        rang_i_moins_m: rang,
        dim_noyau: n - rang,
        h1_libre: n - rang,
        h1_torsion: facteurs.into_iter().filter(|d| *d > 1).collect(),
        rho_min,
        rho_max,
        entropie_min,
        det_i_moins_ta: det_i_moins_t(&tous_a, n),
        det_i_moins_tm: det_i_moins_t(&tous_m, n),
        traces_a: tous_a[..pmax].to_vec(),
        traces_m: tous_m[..pmax].to_vec(),
        cycles: cycles_simples(adj, 6),
    }
}
