//! Reading of the tube graph through the statements of UNION, in integers or exact rationals:
//! - Lefschetz indices: ind(F^p) = −tr(M±^p), and Lefschetz zeta function exp(Σ ind(F^p) t^p / p) = det(I − t M±)
//!   (corollary C2); the same computation on A_𝒢 gives det(I − t A_𝒢) (Artin–Mazur zeta of the shift);
//! - balanced or anti-balanced signed graph: for primitive A_𝒢, ρ(M±) = ρ(A_𝒢) if and only if one of the two
//!   (proposition U-D (iii)); otherwise the entropy bound from homology is strictly weaker than G (c);
//! - regime of a cycle (flux per vertex) and certified range of the time average of an observable along the
//!   orbits of this regime (theorem U-L (c)), from the flight times τ⁻ ≤ τ ≤ τ⁺ and the bounds h⁻ ≤ h ≤ h⁺ per tube.
//! Status: statements of UNION (proved by AI, no human review); this module only computes them.
use rug::{Integer, Rational};

/// Coefficients c_0, …, c_n of det(I − t M) = Σ c_k t^k (Newton identities, exact divisions in ℤ).
pub fn zeta(m: &[Vec<i64>]) -> Vec<Integer> {
    let n = m.len();
    let mi: Vec<Vec<Integer>> = m.iter().map(|r| r.iter().map(|&x| Integer::from(x)).collect()).collect();
    let mut p = mi.clone();
    let mut tr = vec![];
    for _ in 0..n {
        tr.push((0..n).fold(Integer::new(), |s, i| s + &p[i][i]));
        p = (0..n)
            .map(|i| {
                (0..n).map(|j| (0..n).fold(Integer::new(), |s, k| s + Integer::from(&p[i][k] * &mi[k][j]))).collect()
            })
            .collect();
    }
    let mut c = vec![Integer::from(1)];
    for k in 1..=n {
        let s = (1..=k).fold(Integer::new(), |s, j| s + Integer::from(&tr[j - 1] * &c[k - j]));
        let (q, r) = (-s).div_rem(Integer::from(k as u64));
        assert!(r == 0, "identité de Newton : division non exacte");
        c.push(q);
    }
    while c.len() > 1 && *c.last().unwrap() == 0 {
        c.pop();
    }
    c
}

/// ind(F^p) = −tr(M±^p) for p = 1, …, pmax (`signee` = M±, convention irrelevant: the trace ignores transposition).
pub fn indices_lefschetz(signee: &[Vec<i64>], pmax: usize) -> Vec<Integer> {
    let n = signee.len();
    let mi: Vec<Vec<Integer>> = signee.iter().map(|r| r.iter().map(|&x| Integer::from(x)).collect()).collect();
    let mut p = mi.clone();
    let mut out = vec![];
    for _ in 0..pmax {
        out.push(-(0..n).fold(Integer::new(), |s, i| s + &p[i][i]));
        p = (0..n)
            .map(|i| {
                (0..n).map(|j| (0..n).fold(Integer::new(), |s, k| s + Integer::from(&p[i][k] * &mi[k][j]))).collect()
            })
            .collect();
    }
    out
}

#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub enum Equilibre {
    /// every cycle has sign +1: M± is conjugate to A_𝒢 by a diagonal sign matrix
    Equilibre,
    /// every cycle has sign (−1)^length: −M± is conjugate to A_𝒢
    AntiEquilibre,
    /// neither: ρ(M±) < ρ(A_𝒢) if A_𝒢 is primitive
    Ni,
}

/// Existence of a potential σ: vertices → ±1 with s_ε = σ(v) σ(w) on every edge (v, w, s_ε).
/// On a strongly connected graph, this is equivalent to "every directed cycle has sign +1".
fn a_un_potentiel(n: usize, aretes: &[(usize, usize, i32)]) -> bool {
    let mut sigma = vec![0i32; n];
    for depart in 0..n {
        if sigma[depart] != 0 {
            continue;
        }
        sigma[depart] = 1;
        let mut pile = vec![depart];
        while let Some(v) = pile.pop() {
            for &(a, b, s) in aretes {
                let (x, y) = if a == v {
                    (a, b)
                } else if b == v {
                    (b, a)
                } else {
                    continue;
                };
                let attendu = sigma[x] * s;
                if sigma[y] == 0 {
                    sigma[y] = attendu;
                    pile.push(y);
                } else if sigma[y] != attendu {
                    return false;
                }
            }
        }
    }
    true
}

/// Balance class of the signed graph (use on a strongly connected graph).
pub fn equilibre(n: usize, aretes: &[(usize, usize, i32)]) -> Equilibre {
    if a_un_potentiel(n, aretes) {
        return Equilibre::Equilibre;
    }
    let opp: Vec<(usize, usize, i32)> = aretes.iter().map(|&(a, b, s)| (a, b, -s)).collect();
    if a_un_potentiel(n, &opp) {
        Equilibre::AntiEquilibre
    } else {
        Equilibre::Ni
    }
}

/// Regime of a cycle: flux per vertex f_v = (number of visits to v) / length. `cycle` lists the visited vertices,
/// without repeating the first one at the end.
pub fn regime_du_cycle(n: usize, cycle: &[usize]) -> Vec<Rational> {
    let mut f = vec![Rational::new(); n];
    for &v in cycle {
        f[v] += Rational::from((1, cycle.len() as u64));
    }
    f
}

/// Certified range of the time average of h along an orbit with regime f (U-L (c)):
/// average = (Σ_k ∫_0^{τ_k} h) / (Σ_k τ_k), with τ_k ∈ [τ⁻_v, τ⁺_v] and h ∈ [h⁻_v, h⁺_v] in tube v, frequency f_v.
/// Valid for h of any sign. Returns None if some data is inconsistent (τ⁻ ≤ 0, reversed bounds, zero flux).
pub fn fourchette_moyenne(
    f: &[Rational],
    tau_min: &[Rational],
    tau_max: &[Rational],
    h_min: &[Rational],
    h_max: &[Rational],
) -> Option<(Rational, Rational)> {
    let n = f.len();
    if [tau_min.len(), tau_max.len(), h_min.len(), h_max.len()].iter().any(|&l| l != n) {
        return None;
    }
    let (mut n_lo, mut n_hi, mut d_lo, mut d_hi) = (Rational::new(), Rational::new(), Rational::new(), Rational::new());
    for v in 0..n {
        if f[v] < 0 || tau_min[v] > tau_max[v] || h_min[v] > h_max[v] {
            return None;
        }
        if f[v] == 0 {
            continue;
        }
        if tau_min[v] <= 0 {
            return None;
        }
        let (a, b) = (Rational::from(&tau_min[v] * &h_min[v]), Rational::from(&tau_max[v] * &h_min[v]));
        let (c, d) = (Rational::from(&tau_min[v] * &h_max[v]), Rational::from(&tau_max[v] * &h_max[v]));
        n_lo += &f[v] * a.min(b);
        n_hi += &f[v] * c.max(d);
        d_lo += Rational::from(&f[v] * &tau_min[v]);
        d_hi += Rational::from(&f[v] * &tau_max[v]);
    }
    if d_lo <= 0 {
        return None;
    }
    let bas = if n_lo >= 0 { Rational::from(&n_lo / &d_hi) } else { Rational::from(&n_lo / &d_lo) };
    let haut = if n_hi >= 0 { Rational::from(&n_hi / &d_lo) } else { Rational::from(&n_hi / &d_hi) };
    Some((bas, haut))
}

/// Torsion polynomial Δ(x) = det(I − M(x)), M(x)[w][v] = Σ_{ε : v → w} s_ε x_ε, one indeterminate per edge
/// (POLYNOME, theorem U-T). Returns the list of its terms: (sorted edges of the collection, coefficient),
/// a collection being a set of pairwise disjoint simple cycles; the coefficient equals ∏ (−s_ζ) = ±1.
/// The first term is the empty collection (coefficient 1). The single-cycle terms give the simple cycles
/// with their fixed-point index −s_ζ. Exponential in general: for small or sparsely branched graphs.
pub fn polynome_torsion(n: usize, aretes: &[(usize, usize, i32)]) -> Vec<(Vec<usize>, i32)> {
    let mut sortantes = vec![Vec::new(); n];
    for (i, &(v, _, _)) in aretes.iter().enumerate() {
        sortantes[v].push(i);
    }
    // simple cycles: (sorted edges, vertices, sign), each found once from its smallest vertex
    let mut cycles: Vec<(Vec<usize>, Vec<bool>, i32)> = Vec::new();
    fn dfs(
        d: usize,
        v: usize,
        vus: &mut Vec<bool>,
        chemin: &mut Vec<usize>,
        sortantes: &[Vec<usize>],
        aretes: &[(usize, usize, i32)],
        cycles: &mut Vec<(Vec<usize>, Vec<bool>, i32)>,
    ) {
        for &i in &sortantes[v] {
            let w = aretes[i].1;
            if w == d {
                let mut c = chemin.clone();
                c.push(i);
                let s = c.iter().map(|&j| aretes[j].2).product();
                c.sort_unstable();
                cycles.push((c, vus.clone(), s));
            } else if w > d && !vus[w] {
                vus[w] = true;
                chemin.push(i);
                dfs(d, w, vus, chemin, sortantes, aretes, cycles);
                chemin.pop();
                vus[w] = false;
            }
        }
    }
    for d in 0..n {
        let mut vus = vec![false; n];
        vus[d] = true;
        dfs(d, d, &mut vus, &mut Vec::new(), &sortantes, aretes, &mut cycles);
    }
    let mut termes = vec![(Vec::new(), 1)];
    fn rec(
        k: usize,
        ar: &[usize],
        occ: &[bool],
        coeff: i32,
        cycles: &[(Vec<usize>, Vec<bool>, i32)],
        termes: &mut Vec<(Vec<usize>, i32)>,
    ) {
        for j in k..cycles.len() {
            let (c, vs, s) = &cycles[j];
            if vs.iter().zip(occ).any(|(a, b)| *a && *b) {
                continue;
            }
            let mut a2 = ar.to_vec();
            a2.extend_from_slice(c);
            a2.sort_unstable();
            let occ2: Vec<bool> = vs.iter().zip(occ).map(|(a, b)| *a || *b).collect();
            let co = -s * coeff;
            termes.push((a2.clone(), co));
            rec(j + 1, &a2, &occ2, co, cycles, termes);
        }
    }
    rec(0, &[], &vec![false; n], 1, &cycles, &mut termes);
    termes
}
