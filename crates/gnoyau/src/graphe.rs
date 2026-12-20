//! Graphe de tubes de la théorie G (THEORIE-G §5–6, contrat §8, tests 7 à 13). Tout est exact (rationnels GMP).
//!
//! - Recollement (test 7) : g(Φ_v(1, z)) = Φ_w(0, A z) pour tout z, avec A affine, calculé puis vérifié exactement.
//! - (J1) (test 9) : extrema exacts de A(z)_1 sur les faces z_1 = ±1 du cube (fonction affine : sommes de |c_j|).
//! - (J2) (test 10) : inclusion de {z ∈ cube : |A(z)_1| ≤ 1} dans {|A(z)_j| ≤ 1}, par énumération exacte des sommets.
//! - (Disj) (test 11) : K_ε deux à deux disjoints, par énumération exacte des sommets de K_ε ∩ K_ε′ (vide ⇔ aucun).
//! - Symétrie (test 8) : Dg · V = V∘g, identité polynomiale exacte ; groupe (test 12) : det ≠ 0 et fermeture finie ;
//!   orientation (test 13) : signe(det DA_ε) = signe(det Dg_ε).
//! L'énumération des sommets coûte C(nombre de contraintes, m) systèmes m × m : prévue pour m ≤ 6 environ.
use crate::algebre::{self as al, P};
use crate::tranche::{PolyT, Tranche};
use rug::Rational;
use std::cmp::Ordering;
use std::collections::HashMap;

pub type Mat = Vec<Vec<Rational>>;
pub type Vecq = Vec<Rational>;

fn z() -> Rational {
    Rational::new()
}

fn ev(p: &PolyT, t: &Rational) -> Rational {
    p.iter().rev().fold(z(), |a, c| a * t + c)
}

/// Face de bout d'une tranche : Φ(t_bout, z) = point + matrice · z (matrice n × m = E(t) diag(a(t))).
pub fn bout(tr: &Tranche, t: &Rational) -> (Vecq, Mat) {
    let p = tr.gamma.iter().map(|g| ev(g, t)).collect();
    let m = tr.e.iter().map(|r| r.iter().zip(&tr.a).map(|(e, a)| ev(e, t) * ev(a, t)).collect()).collect();
    (p, m)
}

pub fn matmul(a: &Mat, b: &Mat) -> Mat {
    (0..a.len())
        .map(|i| {
            (0..b[0].len()).map(|j| (0..b.len()).fold(z(), |s, k| s + Rational::from(&a[i][k] * &b[k][j]))).collect()
        })
        .collect()
}

fn matvec(a: &Mat, v: &Vecq) -> Vecq {
    a.iter().map(|r| r.iter().zip(v).fold(z(), |s, (x, y)| s + Rational::from(x * y))).collect()
}

fn transpose(a: &Mat) -> Mat {
    (0..a[0].len()).map(|j| a.iter().map(|r| r[j].clone()).collect()).collect()
}

/// Résout A x = b (A carrée) en exact ; None si A est singulière.
pub fn resout(a: &Mat, b: &Mat) -> Option<Mat> {
    let n = a.len();
    let k = b[0].len();
    let mut m: Mat = a.iter().zip(b).map(|(r, s)| r.iter().chain(s.iter()).cloned().collect()).collect();
    for c in 0..n {
        let p = (c..n).find(|&r| m[r][c].cmp0() != Ordering::Equal)?;
        m.swap(c, p);
        let piv = m[c][c].clone();
        for x in m[c].iter_mut() {
            *x /= &piv;
        }
        let ligne = m[c].clone();
        for r in 0..n {
            if r != c && m[r][c].cmp0() != Ordering::Equal {
                let f = m[r][c].clone();
                for (x, y) in m[r].iter_mut().zip(&ligne) {
                    *x -= Rational::from(&f * y);
                }
            }
        }
    }
    Some(m.into_iter().map(|r| r[n..n + k].to_vec()).collect())
}

pub fn det(a: &Mat) -> Rational {
    let n = a.len();
    let mut m = a.clone();
    let mut d = Rational::from(1);
    for c in 0..n {
        let Some(p) = (c..n).find(|&r| m[r][c].cmp0() != Ordering::Equal) else { return z() };
        if p != c {
            m.swap(p, c);
            d = -d;
        }
        let piv = m[c][c].clone();
        d *= &piv;
        for r in c + 1..n {
            let f = Rational::from(&m[r][c] / &piv);
            for k in c..n {
                let t = Rational::from(&f * &m[c][k]);
                m[r][k] -= t;
            }
        }
    }
    d
}

/// Symétrie affine g(x) = M x + b.
#[derive(Clone, Debug, PartialEq)]
pub struct Affine {
    pub m: Mat,
    pub b: Vecq,
}

impl Affine {
    pub fn identite(n: usize) -> Self {
        Affine {
            m: (0..n).map(|i| (0..n).map(|j| Rational::from((i == j) as i32)).collect()).collect(),
            b: vec![z(); n],
        }
    }
    pub fn compose(&self, o: &Affine) -> Affine {
        // self ∘ o
        let b = matvec(&self.m, &o.b).into_iter().zip(&self.b).map(|(x, y)| x + y).collect();
        Affine { m: matmul(&self.m, &o.m), b }
    }
}

/// Changement de coordonnées A (z ↦ lin z + cst) tel que g(p_v + M_v z) = p_w + M_w A(z) pour tout z.
/// None si les deux faces ne sont pas dans le même hyperplan (recollement faux) ou si M_w n'est pas de rang m.
pub fn recollement(g: &Affine, (pv, mv): &(Vecq, Mat), (pw, mw): &(Vecq, Mat)) -> Option<(Mat, Vecq)> {
    let gmv = matmul(&g.m, mv);
    let d: Vecq = matvec(&g.m, pv).into_iter().zip(&g.b).zip(pw).map(|((x, y), w)| x + y - w).collect();
    let mwt = transpose(mw);
    let nm = matmul(&mwt, mw);
    let mut rhs = matmul(&mwt, &gmv);
    let dd = matvec(&mwt, &d);
    for (r, x) in rhs.iter_mut().zip(dd) {
        r.push(x);
    }
    let sol = resout(&nm, &rhs)?;
    let m = mv[0].len();
    let lin: Mat = sol.iter().map(|r| r[..m].to_vec()).collect();
    let cst: Vecq = sol.iter().map(|r| r[m].clone()).collect();
    // vérification exacte (les colonnes doivent être dans l'image de M_w)
    if matmul(mw, &lin) != gmv || matvec(mw, &cst) != d {
        return None;
    }
    Some((lin, cst))
}

/// (J1) avec son orientation : Some(+1) si A(z)_1 ≤ −1 sur {z_1 = −1} et ≥ 1 sur {z_1 = 1} (directe), Some(−1) si
/// renversée, None si (J1) est faux. Le signe s_ε sert à la matrice M± (THEORIE-G §13).
pub fn j1_signe(lin: &Mat, cst: &Vecq) -> Option<i32> {
    let c1 = &lin[0][0];
    let reste = lin[0][1..].iter().fold(z(), |s, c| s + c.clone().abs());
    let un = Rational::from(1);
    let max_moins = (cst[0].clone() - c1) + &reste;
    let min_moins = (cst[0].clone() - c1) - &reste;
    let max_plus = (cst[0].clone() + c1) + &reste;
    let min_plus = (cst[0].clone() + c1) - &reste;
    if max_moins <= -un.clone() && min_plus >= un {
        Some(1)
    } else if min_moins >= un && max_plus <= -un.clone() {
        Some(-1)
    } else {
        None
    }
}

/// (J1) : vrai si A(z)_1 ≤ −1 sur {z_1 = −1} et ≥ 1 sur {z_1 = 1}, ou l'inverse.
pub fn j1(lin: &Mat, cst: &Vecq) -> bool {
    j1_signe(lin, cst).is_some()
}

/// Contraintes a·z ≤ b.
type Contraintes = Vec<(Vecq, Rational)>;

fn cube(m: usize) -> Contraintes {
    let mut c = vec![];
    for j in 0..m {
        for s in [1i32, -1] {
            let mut a = vec![z(); m];
            a[j] = Rational::from(s);
            c.push((a, Rational::from(1)));
        }
    }
    c
}

/// |A(z)_i| ≤ 1 pour les lignes i de `lignes`
fn dans_cube(lin: &Mat, cst: &Vecq, lignes: &[usize]) -> Contraintes {
    let mut c = vec![];
    for &i in lignes {
        for s in [1i32, -1] {
            let a: Vecq = lin[i].iter().map(|x| Rational::from(x * s)).collect();
            c.push((a, (1 - Rational::from(&cst[i] * s))));
        }
    }
    c
}

/// Sommets exacts du polytope {a·z ≤ b} (borné supposé) : énumération des systèmes m × m.
pub fn sommets(c: &Contraintes, m: usize) -> Vec<Vecq> {
    let k = c.len();
    let mut out: Vec<Vecq> = vec![];
    let mut idx: Vec<usize> = (0..m).collect();
    if k < m {
        return out;
    }
    loop {
        let a: Mat = idx.iter().map(|&i| c[i].0.clone()).collect();
        let b: Mat = idx.iter().map(|&i| vec![c[i].1.clone()]).collect();
        if let Some(x) = resout(&a, &b) {
            let x: Vecq = x.into_iter().map(|r| r[0].clone()).collect();
            if c.iter().all(|(a, b)| a.iter().zip(&x).fold(z(), |s, (p, q)| s + Rational::from(p * q)) <= *b)
                && !out.contains(&x)
            {
                out.push(x);
            }
        }
        // combinaison suivante
        let mut i = m;
        loop {
            if i == 0 {
                return out;
            }
            i -= 1;
            if idx[i] < k - m + i {
                idx[i] += 1;
                for j in i + 1..m {
                    idx[j] = idx[j - 1] + 1;
                }
                break;
            }
        }
    }
}

/// (J2) : sur {z ∈ cube : |A(z)_1| ≤ 1}, |A(z)_j| ≤ 1 pour j ≥ 2. Le maximum d'une forme affine sur un polytope borné
/// est atteint en un sommet ; si le polytope est vide, (J2) est vrai.
pub fn j2(lin: &Mat, cst: &Vecq) -> bool {
    let m = lin.len();
    let mut c = cube(m);
    c.extend(dans_cube(lin, cst, &[0]));
    let un = Rational::from(1);
    sommets(&c, m).iter().all(|x| {
        let ax = matvec(lin, x).into_iter().zip(cst).map(|(a, b)| a + b).collect::<Vecq>();
        ax[1..].iter().all(|v| v.clone().abs() <= un)
    })
}

/// (Disj) : les compacts K_ε = {z ∈ cube : A_ε(z) ∈ cube} sont deux à deux disjoints.
pub fn disjoints(a: &[(Mat, Vecq)]) -> bool {
    let m = a.first().map_or(0, |x| x.0.len());
    let tout: Vec<usize> = (0..m).collect();
    for i in 0..a.len() {
        for j in i + 1..a.len() {
            let mut c = cube(m);
            c.extend(dans_cube(&a[i].0, &a[i].1, &tout));
            c.extend(dans_cube(&a[j].0, &a[j].1, &tout));
            if !sommets(&c, m).is_empty() {
                return false;
            }
        }
    }
    true
}

/// Test 8 : Dg · V = V∘g (identité polynomiale exacte), V donné par composantes de monômes.
pub fn symetrie_du_champ(g: &Affine, champ: &[Vec<(Vec<usize>, Rational)>]) -> bool {
    let n = champ.len();
    let x: Vec<P> = (0..n).map(|i| al::variable(n, i)).collect();
    let gx: Vec<P> = (0..n)
        .map(|i| {
            let mut s = al::constante(n, g.b[i].clone());
            for j in 0..n {
                s = al::somme(&s, &al::echelle(&x[j], &g.m[i][j]));
            }
            s
        })
        .collect();
    let mut c1 = HashMap::new();
    let mut c2 = HashMap::new();
    let v: Vec<P> = champ.iter().map(|c| al::compose(c, &x, &mut c1)).collect();
    let vg: Vec<P> = champ.iter().map(|c| al::compose(c, &gx, &mut c2)).collect();
    (0..n).all(|i| {
        let mut s = al::constante(n, z());
        for j in 0..n {
            s = al::somme(&s, &al::echelle(&v[j], &g.m[i][j]));
        }
        al::compacte(&al::difference(&s, &vg[i])).c.iter().all(|c| c.cmp0() == Ordering::Equal)
    })
}

/// Test 12 : det ≠ 0 pour chaque générateur et fermeture finie du groupe engendré (au plus `limite` éléments).
pub fn groupe_fini(gen: &[Affine], limite: usize) -> Option<usize> {
    if gen.iter().any(|g| det(&g.m).cmp0() == Ordering::Equal) {
        return None;
    }
    let n = gen.first().map_or(0, |g| g.b.len());
    let mut elts = vec![Affine::identite(n)];
    let mut i = 0;
    while i < elts.len() {
        for g in gen {
            let h = g.compose(&elts[i]);
            if !elts.contains(&h) {
                elts.push(h);
                if elts.len() > limite {
                    return None;
                }
            }
        }
        i += 1;
    }
    Some(elts.len())
}

/// Graphe de tubes complet : sommets = tubes (suites de tranches), arêtes (v, w, g).
pub struct Graphe {
    pub sommets: Vec<Vec<Tranche>>,
    pub aretes: Vec<(usize, usize, Affine)>,
}

#[derive(Debug, Default)]
pub struct Rapport {
    /// (sommet, tranche, nom du test, issue) pour les tests 1–4 et 6 qui ne sont pas prouvés
    pub tranches_en_defaut: Vec<(usize, usize, String, String)>,
    pub tranches_testees: usize,
    /// défauts de jonction interne (sommet, k, raison)
    pub jonctions_en_defaut: Vec<(usize, usize, String)>,
    /// défauts d'arête (indice, raison)
    pub aretes_en_defaut: Vec<(usize, String)>,
    pub disj_en_defaut: Vec<usize>,
    pub ordre_du_groupe: Option<usize>,
    pub adjacence: Vec<Vec<usize>>,
    /// M± : (M±)_{wv} = Σ_{ε : v → w} s_ε (arêtes vérifiées seulement)
    pub signee: Vec<Vec<i64>>,
}

impl Rapport {
    pub fn ok(&self) -> bool {
        self.tranches_en_defaut.is_empty()
            && self.jonctions_en_defaut.is_empty()
            && self.aretes_en_defaut.is_empty()
            && self.disj_en_defaut.is_empty()
            && self.ordre_du_groupe.is_some()
    }
}

fn jonction(g: &Affine, sortie: &Tranche, entree: &Tranche) -> Result<(Mat, Vecq, i32), String> {
    let (lin, cst) = recollement(g, &bout(sortie, &Rational::from(1)), &bout(entree, &Rational::new()))
        .ok_or("recollement (test 7)")?;
    let signe = j1_signe(&lin, &cst).ok_or("J1 (test 9)")?;
    if !j2(&lin, &cst) {
        return Err("J2 (test 10)".into());
    }
    let sg = det(&g.m).cmp0();
    if det(&lin).cmp0() != sg {
        return Err("orientation (test 13)".into());
    }
    Ok((lin, cst, signe))
}

/// Vérifie tout le contrat §8 (tests 1–4, 6, 7–13 ; pas les intégrales, test 5, ni les extensions 14–19).
pub fn verifier_graphe(gr: &Graphe, prof: usize, prof_exact: usize) -> Rapport {
    use rayon::prelude::*;
    let mut r = Rapport::default();
    let toutes: Vec<(usize, usize, &Tranche)> =
        gr.sommets.iter().enumerate().flat_map(|(v, ts)| ts.iter().enumerate().map(move |(k, t)| (v, k, t))).collect();
    r.tranches_testees = toutes.len();
    let res: Vec<_> =
        toutes.par_iter().map(|(v, k, t)| (*v, *k, crate::tranche::verifier(t, prof, prof_exact))).collect();
    for (v, k, rs) in res {
        for x in rs {
            if x.issue != crate::verdict::Issue::Prouve {
                r.tranches_en_defaut.push((v, k, x.nom, format!("{:?}", x.issue)));
            }
        }
    }
    let n = gr.sommets.iter().flatten().next().map_or(0, |t| t.n);
    // signe interne du tube v : produit des signes des jonctions internes (une jonction interne renversée, permise par
    // le test 9, renverse l'orientation de z_1 le long du tube). s_ε = s(A_ε) · ∏ s(jonctions internes du tube source)
    // (défaut signalé par le fil union, 19 déc. 15 h : le signe interne était jeté).
    let mut signe_interne = vec![1i64; gr.sommets.len()];
    for (v, ts) in gr.sommets.iter().enumerate() {
        for k in 0..ts.len().saturating_sub(1) {
            match jonction(&Affine::identite(n), &ts[k], &ts[k + 1]) {
                Ok((_, _, s)) => signe_interne[v] *= s as i64,
                Err(e) => r.jonctions_en_defaut.push((v, k, e)),
            }
        }
    }
    let mut par_sommet: Vec<Vec<(Mat, Vecq)>> = vec![vec![]; gr.sommets.len()];
    r.adjacence = vec![vec![0; gr.sommets.len()]; gr.sommets.len()];
    r.signee = vec![vec![0; gr.sommets.len()]; gr.sommets.len()];
    let champ = &gr.sommets.iter().flatten().next().expect("graphe vide").champ;
    for (i, (v, w, g)) in gr.aretes.iter().enumerate() {
        if !symetrie_du_champ(g, champ) {
            r.aretes_en_defaut.push((i, "g n'est pas une symétrie du champ (test 8)".into()));
            continue;
        }
        match jonction(g, gr.sommets[*v].last().unwrap(), &gr.sommets[*w][0]) {
            Ok((lin, cst, signe)) => {
                par_sommet[*v].push((lin, cst));
                r.adjacence[*v][*w] += 1;
                r.signee[*w][*v] += signe as i64 * signe_interne[*v];
            }
            Err(e) => r.aretes_en_defaut.push((i, e)),
        }
    }
    for (v, a) in par_sommet.iter().enumerate() {
        if !disjoints(a) {
            r.disj_en_defaut.push(v);
        }
    }
    let gens: Vec<Affine> = gr.aretes.iter().map(|e| e.2.clone()).collect();
    r.ordre_du_groupe = groupe_fini(&gens, 10_000);
    r
}

/// Rapport au format JSON (binaire ggraphe et module Python).
pub fn rapport_json(r: &Rapport) -> serde_json::Value {
    serde_json::json!({"ok": r.ok(), "tranches_testees": r.tranches_testees, "tranches_en_defaut": r.tranches_en_defaut,
        "jonctions_en_defaut": r.jonctions_en_defaut, "aretes_en_defaut": r.aretes_en_defaut, "disj_en_defaut": r.disj_en_defaut,
        "ordre_du_groupe": r.ordre_du_groupe, "adjacence": r.adjacence, "Mpm": r.signee,
        "analyse": crate::analyse::analyser(&r.adjacence, &r.signee, 8).json()})
}
