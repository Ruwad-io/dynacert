//! Lecture du graphe de tubes par les énoncés de l'union (pistes/union-g/UNION.md), en entiers ou rationnels exacts :
//! - indices de Lefschetz : ind(F^p) = −tr(M±^p), et fonction zêta de Lefschetz exp(Σ ind(F^p) t^p / p) = det(I − t M±)
//!   (corollaire C2) ; le même calcul sur A_𝒢 donne det(I − t A_𝒢) (zêta d'Artin–Mazur du décalage) ;
//! - graphe signé équilibré ou anti-équilibré : pour A_𝒢 primitive, ρ(M±) = ρ(A_𝒢) si et seulement si l'un des deux
//!   (proposition U-D (iii)) ; sinon la borne d'entropie par l'homologie est strictement plus faible que G (c) ;
//! - régime d'un cycle (flux par sommet) et fourchette certifiée de la moyenne en temps d'une observable le long des
//!   orbites de ce régime (théorème U-L (c)), à partir des temps de vol τ⁻ ≤ τ ≤ τ⁺ et des bornes h⁻ ≤ h ≤ h⁺ par tube.
//! Statut : énoncés de UNION.md (prouvés par l'IA, pas de relecture humaine) ; ce module ne fait que les calculer.
use rug::{Integer, Rational};

/// Coefficients c_0, …, c_n de det(I − t M) = Σ c_k t^k (identités de Newton, divisions exactes dans ℤ).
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

/// ind(F^p) = −tr(M±^p) pour p = 1, …, pmax (`signee` = M±, convention indifférente : la trace ignore la transposition).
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
    /// tout cycle a le signe +1 : M± est conjuguée à A_𝒢 par une matrice diagonale de signes
    Equilibre,
    /// tout cycle a le signe (−1)^longueur : −M± est conjuguée à A_𝒢
    AntiEquilibre,
    /// ni l'un ni l'autre : ρ(M±) < ρ(A_𝒢) si A_𝒢 est primitive
    Ni,
}

/// Existence d'un potentiel σ : sommets → ±1 avec s_ε = σ(v) σ(w) sur toute arête (v, w, s_ε).
/// Sur un graphe fortement connexe, c'est équivalent à « tout cycle orienté a le signe +1 ».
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

/// Classe d'équilibre du graphe signé (à utiliser sur un graphe fortement connexe).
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

/// Régime d'un cycle : flux par sommet f_v = (nombre de passages par v) / longueur. `cycle` liste les sommets visités,
/// sans répéter le premier à la fin.
pub fn regime_du_cycle(n: usize, cycle: &[usize]) -> Vec<Rational> {
    let mut f = vec![Rational::new(); n];
    for &v in cycle {
        f[v] += Rational::from((1, cycle.len() as u64));
    }
    f
}

/// Fourchette certifiée de la moyenne en temps de h le long d'une orbite de régime f (U-L (c)) :
/// moyenne = (Σ_k ∫_0^{τ_k} h) / (Σ_k τ_k), avec τ_k ∈ [τ⁻_v, τ⁺_v] et h ∈ [h⁻_v, h⁺_v] dans le tube v, fréquence f_v.
/// Valable pour h de signe quelconque. Rend None si une donnée est incohérente (τ⁻ ≤ 0, bornes renversées, flux nul).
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

/// Polynôme de torsion Δ(x) = det(I − M(x)), M(x)[w][v] = Σ_{ε : v → w} s_ε x_ε, une indéterminée par arête
/// (union-g/POLYNOME.md, théorème U-T). Rend la liste de ses termes : (arêtes triées de la collection, coefficient),
/// une collection étant un ensemble de cycles simples deux à deux disjoints ; le coefficient vaut ∏ (−s_ζ) = ±1.
/// Le premier terme est la collection vide (coefficient 1). Les termes d'un seul cycle donnent les cycles simples
/// avec leur indice de point fixe −s_ζ. Exponentiel en général : pour de petits graphes ou des graphes peu branchés.
pub fn polynome_torsion(n: usize, aretes: &[(usize, usize, i32)]) -> Vec<(Vec<usize>, i32)> {
    let mut sortantes = vec![Vec::new(); n];
    for (i, &(v, _, _)) in aretes.iter().enumerate() {
        sortantes[v].push(i);
    }
    // cycles simples : (arêtes triées, sommets, signe), chacun trouvé une fois depuis son plus petit sommet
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
