//! Constructeur de LP unique de G (HARMONISATION §5.2, interface : harmonisation-g/INTERFACE-LP.md).
//!
//! Le module appelant (étage 0, MH-F, faces de auto/, Dulac…) fournit seulement une instance discrétisée du schéma A :
//! la matrice creuse L (ligne = (cellule, point de test), colonne = fonction de base), le vecteur ψ, le seuil c et la
//! forme de la question. Il ne parle jamais au moteur. Aucun solveur maison : le moteur est Clarabel (points
//! intérieurs, dual intérieur) en second ; HiGHS (simplexe dual) par défaut, d'après outils/lp_banc/BANC.md. Le LP **ne prouve rien** : il propose ; le juge exact (Bernstein, rationnels) prouve.
//!
//! Formes :
//! - `Marge`     : max t  s.c.  ψ_i + (L a)_i ≥ c + t pour chaque ligne,  |a_k| ≤ borne ;
//! - `Elastique` : min Σ_cellules s  s.c.  ψ_i + (L a)_i + s_{cellule(i)} ≥ c + δ,  s ≥ 0,  |a_k| ≤ borne.
//! Le dual (un poids ≥ 0 par ligne, de somme 1 pour la marge) est toujours rendu : c'est la mesure duale discrète.
mod clarabel_lien;
mod highs_lien;

/// Réglages internes à échelle fixe (REGLES-CODE §2) ; le rapport rend la valeur retenue.
#[derive(Clone, Debug)]
pub struct Regles {
    /// borne des coefficients |a_k| (normalisation du cône du primal, INTERFACE-LP §1)
    pub borne_a: f64,
    /// tolérances de Clarabel (gap et faisabilité) ; 1e-9 : valeur par défaut de Clarabel resserrée d'un facteur 10
    pub tolerance: f64,
    /// itérations maximales du moteur (Clarabel : 200 par défaut ; les LP de G sont mal conditionnés)
    pub iterations_max: u32,
    /// seuil du défaut ‖Lᵀy‖₁ au-delà duquel la boîte est jugée active (INTERFACE-LP §2)
    pub seuil_defaut: f64,
    /// nombre maximal de doublements du rayon de la boîte (budget de la règle fixe de INTERFACE-LP §2)
    pub doublements_max: u32,
}

impl Regles {
    pub fn defaut() -> Self {
        Regles { borne_a: 1.0, tolerance: 1e-9, iterations_max: 500, seuil_defaut: 1e-8, doublements_max: 30 }
    }
}

#[derive(Clone, Debug)]
pub enum Forme {
    Marge,
    /// `cellule[i]` : cellule de la ligne i (0..n_cellules) ; `delta` : marge visée
    Elastique {
        delta: f64,
        cellule: Vec<usize>,
        n_cellules: usize,
    },
}

/// Instance discrétisée du schéma A : L creuse en triplets (ligne, colonne, valeur).
#[derive(Clone, Debug)]
pub struct ProblemeLp {
    pub n_lignes: usize,
    pub n_base: usize,
    pub l: Vec<(usize, usize, f64)>,
    pub psi: Vec<f64>,
    pub c: f64,
    pub forme: Forme,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Statut {
    Optimal,
    Infaisable,
    NonBorne,
    Echec(String),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Moteur {
    /// moteur fixé par le banc (outils/lp_banc/BANC.md) : HiGHS, simplexe dual
    Defaut,
    Highs,
    Clarabel,
}

#[derive(Clone, Debug)]
pub struct SolutionLp {
    pub statut: Statut,
    /// coefficients a (proposition de mur, en flottant)
    pub primal: Vec<f64>,
    /// t pour la marge ; Σ s pour la forme élastique
    pub marge: f64,
    /// poids ≥ 0 par ligne : la mesure duale discrète
    pub dual: Vec<f64>,
    /// z : multiplicateurs de la boîte |a_k| ≤ borne ; Lᵀy + z = 0
    pub dual_boite: Vec<f64>,
    /// ‖Lᵀy‖₁ : 0 si la boîte est inactive ; sinon y est une mesure « à défaut »
    pub defaut: f64,
    /// rayon de boîte retenu par la règle des doublements
    pub borne_retenue: f64,
    pub dual_interieur: bool,
    pub moteur: &'static str,
    pub secondes: f64,
    pub regles: Regles,
}

/// Contrôle de cohérence du dual (pas une preuve) : max_k |(Lᵀ y)_k| et min_i y_i.
pub fn residu_dual(p: &ProblemeLp, y: &[f64]) -> (f64, f64) {
    let mut lt = vec![0.0; p.n_base];
    for &(i, j, v) in &p.l {
        lt[j] += v * y[i];
    }
    let r = lt.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    let mn = y.iter().cloned().fold(f64::INFINITY, f64::min);
    (r, mn)
}

fn valider(p: &ProblemeLp) -> Result<(), String> {
    if p.psi.len() != p.n_lignes {
        return Err(format!("ψ a {} entrées pour {} lignes", p.psi.len(), p.n_lignes));
    }
    if let Some(&(i, j, _)) = p.l.iter().find(|&&(i, j, _)| i >= p.n_lignes || j >= p.n_base) {
        return Err(format!("entrée de L hors bornes : ({}, {})", i, j));
    }
    if p.l.iter().chain(std::iter::empty()).any(|t| !t.2.is_finite())
        || p.psi.iter().any(|x| !x.is_finite())
        || !p.c.is_finite()
    {
        return Err("valeur non finie dans L, ψ ou c".into());
    }
    if let Forme::Elastique { cellule, n_cellules, delta } = &p.forme {
        if cellule.len() != p.n_lignes || cellule.iter().any(|&k| k >= *n_cellules) || !delta.is_finite() {
            return Err("forme élastique : carte ligne → cellule invalide".into());
        }
    }
    Ok(())
}

pub fn resoudre(p: &ProblemeLp, moteur: Moteur) -> SolutionLp {
    resoudre_avec(p, moteur, &Regles::defaut())
}

pub fn resoudre_avec(p: &ProblemeLp, moteur: Moteur, r: &Regles) -> SolutionLp {
    if let Err(e) = valider(p) {
        return SolutionLp {
            statut: Statut::Echec(e),
            primal: vec![],
            marge: f64::NAN,
            dual: vec![],
            dual_boite: vec![],
            defaut: f64::NAN,
            borne_retenue: r.borne_a,
            dual_interieur: false,
            moteur: "aucun",
            secondes: 0.0,
            regles: r.clone(),
        };
    }
    // règle fixe (INTERFACE-LP §2) : tant que le défaut dépasse le seuil, on double le rayon de la boîte
    let mut rr = r.clone();
    let mut s;
    let mut k = 0;
    loop {
        s = match moteur {
            Moteur::Defaut | Moteur::Highs => highs_lien::resoudre(p, &rr),
            Moteur::Clarabel => clarabel_lien::resoudre(p, &rr),
        };
        completer(p, &mut s);
        s.borne_retenue = rr.borne_a;
        if s.statut != Statut::Optimal || !(s.defaut > rr.seuil_defaut) || k >= rr.doublements_max {
            break;
        }
        rr.borne_a *= 2.0;
        k += 1;
    }
    s.regles = r.clone();
    s
}

/// Calcule le défaut ‖Lᵀy‖₁.
fn completer(p: &ProblemeLp, s: &mut SolutionLp) {
    if s.dual.len() != p.n_lignes {
        return;
    }
    let mut lt = vec![0.0; p.n_base];
    for &(i, j, v) in &p.l {
        lt[j] += v * s.dual[i];
    }
    s.defaut = lt.iter().map(|x| x.abs()).sum();
}

/// Façade JSON (gnoyau_py) : {"n_lignes", "n_base", "l": [[i, j, v], …], "psi": […], "c", "forme": "marge" |
/// {"elastique": {"delta", "cellule": […], "n_cellules"}}} → SolutionLp en JSON.
pub fn depuis_json(v: &serde_json::Value) -> Result<ProblemeLp, String> {
    let u = |k: &str| v[k].as_u64().map(|x| x as usize).ok_or(format!("champ {} manquant", k));
    let f = |x: &serde_json::Value| x.as_f64().ok_or("nombre attendu".to_string());
    let l = v["l"]
        .as_array()
        .ok_or("champ l manquant")?
        .iter()
        .map(|t| {
            let a = t.as_array().ok_or("triplet attendu")?;
            if a.len() != 3 {
                return Err("triplet attendu".to_string());
            }
            Ok((a[0].as_u64().ok_or("indice")? as usize, a[1].as_u64().ok_or("indice")? as usize, f(&a[2])?))
        })
        .collect::<Result<Vec<_>, String>>()?;
    let psi = v["psi"].as_array().ok_or("champ psi manquant")?.iter().map(f).collect::<Result<Vec<_>, _>>()?;
    let forme = match &v["forme"] {
        serde_json::Value::String(s) if s == "marge" => Forme::Marge,
        e if e.get("elastique").is_some() => {
            let e = &e["elastique"];
            Forme::Elastique {
                delta: f(&e["delta"])?,
                cellule: e["cellule"]
                    .as_array()
                    .ok_or("cellule")?
                    .iter()
                    .map(|x| x.as_u64().map(|y| y as usize).ok_or("indice".to_string()))
                    .collect::<Result<_, _>>()?,
                n_cellules: e["n_cellules"].as_u64().ok_or("n_cellules")? as usize,
            }
        }
        _ => return Err("forme : \"marge\" ou {\"elastique\": …}".into()),
    };
    Ok(ProblemeLp { n_lignes: u("n_lignes")?, n_base: u("n_base")?, l, psi, c: f(&v["c"])?, forme })
}

pub fn vers_json(s: &SolutionLp) -> serde_json::Value {
    serde_json::json!({
        "statut": match &s.statut { Statut::Optimal => "optimal".to_string(), Statut::Infaisable => "infaisable".into(),
                                     Statut::NonBorne => "non borne".into(), Statut::Echec(e) => format!("échec : {}", e) },
        "primal": s.primal, "marge": s.marge, "dual": s.dual, "dual_boite": s.dual_boite, "defaut": s.defaut,
        "borne_retenue": s.borne_retenue, "dual_interieur": s.dual_interieur,
        "moteur": s.moteur, "secondes": s.secondes,
        "regles": {"borne_a": s.regles.borne_a, "tolerance": s.regles.tolerance, "iterations_max": s.regles.iterations_max,
                   "seuil_defaut": s.regles.seuil_defaut, "doublements_max": s.regles.doublements_max},
    })
}

/// Porte JSON complète, pour `api::appeler("lp", …)` : lecture, résolution par le moteur par défaut, sortie.
pub fn appeler_json(d: &serde_json::Value) -> Result<serde_json::Value, String> {
    let p = depuis_json(d)?;
    Ok(vers_json(&resoudre(&p, Moteur::Defaut)))
}

/// Écrit un ProblemeLp au format d'entrée de `depuis_json` (bancs, échanges avec la façade).
pub fn probleme_vers_json(p: &ProblemeLp) -> serde_json::Value {
    let forme = match &p.forme {
        Forme::Marge => serde_json::json!("marge"),
        Forme::Elastique { delta, cellule, n_cellules } => {
            serde_json::json!({"elastique": {"delta": delta, "cellule": cellule, "n_cellules": n_cellules}})
        }
    };
    serde_json::json!({"n_lignes": p.n_lignes, "n_base": p.n_base,
        "l": p.l.iter().map(|&(i, j, v)| serde_json::json!([i, j, v])).collect::<Vec<_>>(),
        "psi": p.psi, "c": p.c, "forme": forme})
}
