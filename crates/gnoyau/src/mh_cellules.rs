//! Theorem MH-F on cells (mesure-hyperbolicite-g/THEORIE-MH.md §I.4 bis, Prop. MH-F2): area expansion of planes for a
//! polynomial flow in R³, read as the direction of the normal under the adjoint flow, in the affine chart n = (1, s, t).
//!
//! Variables (x, y, z, s, t). With A = DX(x) and w = Aᵀ(1, s, t):
//!   ψ'(x, s, t) = tr A − w_0  (area rate, up to the coboundary of log |(1, s, t)|, which leaves c* unchanged),
//!   ṡ = −w_1 + s w_0,  ṫ = −w_2 + t w_0  (projective adjoint flow in the chart: polynomial, Riccati form).
//! Certificate: φ = Σ a_k m_k, m_k = (x/E)^α s^β t^γ, with F = ψ' + Σ a_k X̂m_k > c on every cell.
//! The LP (gnoyau::lp) only proposes a: one row per Bernstein coefficient per cell (Bernstein is linear in the
//! polynomial, so "all coefficients > c" is linear in a). The judge then proves F − c > 0 on each cell with
//! `verdict::positif_auto`, for a rounded to dyadic rationals. Cells and their (s, t) ranges come from the caller.
//! What this does NOT check: forward invariance of the union of cells and of the cone (needed to read the result
//! as area expansion along true orbits); that is a separate test.
use crate::algebre::{self as al, P};
use crate::arith::Iv;
use crate::bernstein::Prepare;
use crate::lp::{self, Forme, Moteur, ProblemeLp, Statut};
use crate::poly::Boite;
use crate::verdict::{positif_auto, Issue};
use rayon::prelude::*;
use rug::Rational;
use serde_json::{json, Value};

const NV: usize = 5;

/// Fixed internal settings (REGLES-CODE §2); the report returns them.
#[derive(Clone, Debug)]
pub struct Regles {
    /// dyadic rounding of the LP coefficients before the exact judge: a_k ∈ 2^-bits Z
    pub bits_arrondi: u32,
    /// interval subdivision depth of the judge, then exact depth on unresolved cells
    pub prof: usize,
    pub prof_exact: usize,
}

impl Regles {
    pub fn defaut() -> Self {
        Regles { bits_arrondi: 30, prof: 6, prof_exact: 2 }
    }
}

/// Polynomial field in (x, y, z): one list of (exponents, coefficient) per component.
pub type Champ3 = Vec<Vec<(Vec<usize>, Rational)>>;

fn plonge3(mon: &[(Vec<usize>, Rational)]) -> P {
    let mut r = al::constante(NV, Rational::new());
    for (e, c) in mon {
        let mut m = al::constante(NV, c.clone());
        for (i, &k) in e.iter().enumerate() {
            for _ in 0..k {
                m = al::produit(&m, &al::variable(NV, i));
            }
        }
        r = al::somme(&r, &m);
    }
    al::compacte(&r)
}

/// Exponents (α, β, γ) with |α| ≤ dx and β + γ ≤ dn.
pub fn base(dx: usize, dn: usize) -> Vec<[usize; 5]> {
    let mut v = vec![];
    for a0 in 0..=dx {
        for a1 in 0..=dx - a0 {
            for a2 in 0..=dx - a0 - a1 {
                for b in 0..=dn {
                    for g in 0..=dn - b {
                        v.push([a0, a1, a2, b, g]);
                    }
                }
            }
        }
    }
    v
}

/// ψ' and the polynomials g_k = X̂ m_k, exact.
pub fn polynomes(champ: &Champ3, b: &[[usize; 5]], echelle: &Rational) -> (P, Vec<P>) {
    let x: Vec<P> = champ.iter().map(|c| plonge3(c)).collect();
    let a: Vec<Vec<P>> = (0..3).map(|i| (0..3).map(|j| al::derivee(&x[i], j)).collect()).collect();
    let n = [al::constante(NV, Rational::from(1)), al::variable(NV, 3), al::variable(NV, 4)];
    let w: Vec<P> = (0..3)
        .map(|j| {
            (0..3).fold(al::constante(NV, Rational::new()), |acc, i| al::somme(&acc, &al::produit(&a[i][j], &n[i])))
        })
        .collect();
    let tr = al::somme(&al::somme(&a[0][0], &a[1][1]), &a[2][2]);
    let psi = al::compacte(&al::difference(&tr, &w[0]));
    let sd = al::difference(&al::produit(&n[1], &w[0]), &w[1]);
    let td = al::difference(&al::produit(&n[2], &w[0]), &w[2]);
    let vit = [x[0].clone(), x[1].clone(), x[2].clone(), sd, td];
    let inv = Rational::from(1) / echelle;
    let gs = b
        .par_iter()
        .map(|e| {
            let mut m = al::constante(NV, Rational::from(1));
            for (i, &k) in e.iter().enumerate() {
                let v = if i < 3 { al::echelle(&al::variable(NV, i), &inv) } else { al::variable(NV, i) };
                for _ in 0..k {
                    m = al::produit(&m, &v);
                }
            }
            let g = (0..NV).fold(al::constante(NV, Rational::new()), |acc, i| {
                al::somme(&acc, &al::produit(&al::derivee(&m, i), &vit[i]))
            });
            al::compacte(&g)
        })
        .collect();
    (psi, gs)
}

fn degre_commun(ps: &[&P]) -> Vec<usize> {
    (0..NV).map(|i| ps.iter().map(|p| p.deg[i]).max().unwrap_or(0)).collect()
}

/// LP rows: one per Bernstein coefficient per cell (interval midpoints; the LP only proposes).
pub fn monter(psi: &P, gs: &[P], cellules: &[Boite], c: f64) -> ProblemeLp {
    let mut tous: Vec<&P> = gs.iter().collect();
    tous.push(psi);
    let deg = degre_commun(&tous);
    let pp: Prepare<Iv> = Prepare::new(&al::plonge(psi, &deg));
    let pg: Vec<Prepare<Iv>> = gs.iter().map(|g| Prepare::new(&al::plonge(g, &deg))).collect();
    let mid = |v: &Iv| 0.5 * (v.lo + v.hi);
    let blocs: Vec<(Vec<f64>, Vec<Vec<f64>>)> = cellules
        .par_iter()
        .map(|b| {
            let cp: Vec<f64> = pp.coefficients(b).c.iter().map(mid).collect();
            let cg: Vec<Vec<f64>> = pg.iter().map(|p| p.coefficients(b).c.iter().map(mid).collect()).collect();
            (cp, cg)
        })
        .collect();
    let (mut l, mut psiv) = (vec![], vec![]);
    for (cp, cg) in blocs {
        let base = psiv.len();
        psiv.extend(cp);
        for (k, col) in cg.iter().enumerate() {
            for (j, &v) in col.iter().enumerate() {
                if v != 0.0 {
                    l.push((base + j, k, v));
                }
            }
        }
    }
    ProblemeLp { n_lignes: psiv.len(), n_base: gs.len(), l, psi: psiv, c, forme: Forme::Marge }
}

/// Exact judge: F − c > 0 on each cell, F = ψ' + Σ a_k g_k with rational a.
pub fn juger(psi: &P, gs: &[P], a: &[Rational], c: &Rational, cellules: &[Boite], r: &Regles) -> Vec<Issue> {
    let mut f = al::difference(psi, &al::constante(NV, c.clone()));
    for (g, ak) in gs.iter().zip(a) {
        f = al::somme(&f, &al::echelle(g, ak));
    }
    let f = al::compacte(&f);
    cellules
        .iter()
        .map(|b| {
            let (ri, rx) = positif_auto(&f, b, r.prof, r.prof_exact);
            match rx {
                Some(x) => x.issue,
                None => ri.issue,
            }
        })
        .collect()
}

fn rationnel(v: &Value) -> Result<Rational, String> {
    match v {
        Value::String(s) => s.parse::<Rational>().map_err(|_| format!("unreadable rational: {s}")),
        Value::Number(n) => n.as_f64().and_then(Rational::from_f64).ok_or_else(|| format!("unreadable number: {n}")),
        _ => Err("number or rational string expected".into()),
    }
}

/// JSON entry: {"champ": [[[[i,j,k], "q"], …] ×3], "cellules": [[[lo, hi] ×5], …], "dx", "dn", "echelle", "c"}.
pub fn appeler_json(d: &Value) -> Result<Value, String> {
    let r = Regles::defaut();
    let champ: Champ3 = d["champ"]
        .as_array()
        .ok_or("champ missing")?
        .iter()
        .map(|comp| {
            comp.as_array()
                .ok_or("component expected")?
                .iter()
                .map(|t| {
                    let e = t[0].as_array().ok_or("exponents expected")?;
                    let e: Vec<usize> =
                        e.iter().map(|x| x.as_u64().map(|y| y as usize).ok_or("exponent")).collect::<Result<_, _>>()?;
                    if e.len() != 3 {
                        return Err("three exponents expected".to_string());
                    }
                    Ok((e, rationnel(&t[1])?))
                })
                .collect::<Result<Vec<_>, String>>()
        })
        .collect::<Result<_, _>>()?;
    if champ.len() != 3 {
        return Err("three components expected".into());
    }
    let cellules: Vec<Boite> = d["cellules"]
        .as_array()
        .ok_or("cellules missing")?
        .iter()
        .map(|b| {
            let b = b.as_array().ok_or("box expected")?;
            if b.len() != NV {
                return Err("box of dimension 5 expected".to_string());
            }
            b.iter()
                .map(|iv| {
                    let lo = rationnel(&iv[0])?;
                    let hi = rationnel(&iv[1])?;
                    if lo >= hi {
                        return Err("empty interval".to_string());
                    }
                    Ok((lo, hi))
                })
                .collect()
        })
        .collect::<Result<_, _>>()?;
    let u = |k: &str| d[k].as_u64().map(|x| x as usize).ok_or(format!("{k} missing"));
    let b = base(u("dx")?, u("dn")?);
    let echelle = rationnel(&d["echelle"])?;
    let c = rationnel(&d["c"])?;
    let (psi, gs) = polynomes(&champ, &b, &echelle);
    let pb = monter(&psi, &gs, &cellules, c.to_f64());
    let s = lp::resoudre(&pb, Moteur::Defaut);
    let mut sortie = json!({"lp": {"statut": format!("{:?}", s.statut), "marge": s.marge, "lignes": pb.n_lignes,
                                   "base": pb.n_base, "defaut": s.defaut, "borne_retenue": s.borne_retenue,
                                   "moteur": s.moteur, "secondes": s.secondes},
                           "regles": {"bits_arrondi": r.bits_arrondi, "prof": r.prof, "prof_exact": r.prof_exact}});
    if s.statut != Statut::Optimal || !(s.marge > 0.0) {
        sortie["verdict"] = json!("no certificate proposed (LP margin ≤ 0)");
        return Ok(sortie);
    }
    let echelle_bits = Rational::from(1u64 << r.bits_arrondi);
    let a: Vec<Rational> = s
        .primal
        .iter()
        .map(|&v| Rational::from_f64((v * (1u64 << r.bits_arrondi) as f64).round()).unwrap() / &echelle_bits)
        .collect();
    let issues = juger(&psi, &gs, &a, &c, &cellules, &r);
    let prouve = issues.iter().filter(|i| **i == Issue::Prouve).count();
    let faux = issues.iter().filter(|i| matches!(i, Issue::Faux { .. })).count();
    sortie["cellules"] = json!({"total": cellules.len(), "prouvees": prouve, "fausses": faux,
                                "non_conclues": cellules.len() - prouve - faux,
                                "indices_non_prouves": issues.iter().enumerate().filter(|(_, i)| **i != Issue::Prouve).map(|(k, _)| k).collect::<Vec<_>>()});
    sortie["coefficients"] = json!(a.iter().map(|q| q.to_string()).collect::<Vec<_>>());
    sortie["verdict"] =
        json!(if prouve == cellules.len() { "F > c proved on every cell" } else { "not proved on every cell" });
    Ok(sortie)
}
