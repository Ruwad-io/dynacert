//! API unique de gnoyau : JSON en entrée, JSON en sortie (pistes/harmonisation-g/REGLES-CODE.md §3).
//!
//! Une seule porte pour les binaires (g*) et pour la façade Python (`gnoyau_py.appeler`). Chaque binaire n'est plus
//! qu'une lecture de fichier suivie de `appeler(nom, entrée)`. La lecture des rationnels et des polynômes vit ici une
//! seule fois (avant : recopiée dans quatre binaires). Une entrée illisible rend `Err` (refus), jamais une acceptation.
//!
//! Commandes (le nom du binaire sans le « g ») : verif (simplexes, champ « mode » : exact | intervalle), tranche,
//! graphe, plage, dulac, escalier, degenere, lp (constructeur de LP unique, src/lp/). Les profondeurs `prof`, `prof_exact` se lisent dans l'entrée avec les
//! mêmes valeurs par défaut que les anciens binaires (réglages à remplacer par des règles fixes : HARMONISATION §4).
//!
//! Créé le 20 déc. 2026 par le fil « Harmoniser la théorie G » : déplacement du code des binaires, sans changement de
//! calcul (sorties comparées avant et après, voir tests/api.rs).
use crate::degenere::{self, Champ as ChampDeg, Mur, PolQ};
use crate::dulac::{cartes_plan, cherkas, descartes_uniforme, verifier_m, PolyXQ};
use crate::plage::{self, Tache, Verdict};
use crate::Issue;
use rayon::prelude::*;
use rug::Rational;
use serde_json::{json, Value};
use std::collections::BTreeMap;

/// Liste des commandes, pour la façade et les messages d'erreur.
pub const COMMANDES: &[&str] = &[
    "min",
    "verif",
    "tranche",
    "graphe",
    "plage",
    "dulac",
    "escalier",
    "degenere",
    "lp",
    "echelle",
    "recollement",
    "temoin",
    "retour",
    "lean_emul",
    "cones_torsion",
];

/// Point d'entrée unique.
pub fn appeler(nom: &str, d: &Value) -> Result<Value, String> {
    match nom {
        "verif" => {
            let mode = d["mode"].as_str().ok_or("verif : champ « mode » (exact | intervalle) absent")?;
            crate::simplexe::executer(d, mode)
        }
        "tranche" => tranche(d),
        "graphe" => graphe(d),
        "plage" => plage(d),
        "dulac" => dulac(d),
        "escalier" => escalier(d),
        "degenere" => degenere(d),
        "lp" => crate::lp::appeler_json(d),
        // minimum exact des bornes de Bernstein subdivisées (boîte à théorèmes, juge de l'étage 0)
        "min" => crate::bernstein::min_json(d),
        // certificats relatifs, graphe de Morse hétérogène, témoin → juge (pistes/certificats-relatifs-g/THEORIE-RZ.md)
        "echelle" => echelle(d),
        "recollement" => crate::recollement::appeler_json(d, u(d, "prof", 30), u(d, "prof_exact", 6)),
        "temoin" => crate::temoin::appeler_json(d, &crate::temoin::Regles::defaut()),
        // premier retour certifié autour d'un foyer (gnoyau::flot::polaire)
        "retour" => retour(d),
        "lean_emul" => crate::lean_emul::appeler_json(d, &crate::lean_emul::Regles::defaut()),
        // cônes certifiés d'une application de torsion (g-conservatif, critère C-K)
        "cones_torsion" => crate::cones_torsion::appeler_json(d),
        _ => Err(format!("commande inconnue « {nom} » ; commandes : {}", COMMANDES.join(", "))),
    }
}

// ---------- lecture commune ----------

/// Rationnel : chaîne "p/q" (ou décimale acceptée par rug) ou entier JSON.
pub fn q(v: &Value) -> Result<Rational, String> {
    match v {
        Value::String(s) => s.parse::<Rational>().map_err(|_| format!("rationnel illisible : {s}")),
        Value::Number(n) => n.as_i64().map(Rational::from).ok_or_else(|| format!("entier attendu : {n}")),
        _ => Err(format!("coefficient illisible : {v}")),
    }
}
fn qs(v: &Value) -> Result<Vec<Rational>, String> {
    v.as_array().ok_or_else(|| format!("liste attendue : {v}"))?.iter().map(q).collect()
}
fn u(d: &Value, cle: &str, defaut: usize) -> usize {
    d[cle].as_u64().map_or(defaut, |x| x as usize)
}
fn issue_json(i: &Issue) -> Value {
    match i {
        Issue::Prouve => json!("prouve"),
        Issue::NonConclu => json!("non_conclu"),
        Issue::Faux { temoin } => json!({"faux": temoin.iter().map(|x| x.to_string()).collect::<Vec<_>>()}),
    }
}
/// Polynôme en (x, y) à coefficients affines en m paramètres : [[[i, j], [c0, c1, …, cm]], …].
fn poly_affine(m: usize, v: &Value) -> Result<PolyXQ, String> {
    let mut mon = vec![];
    for t in v.as_array().ok_or("polynôme : liste attendue")? {
        let e = t[0].as_array().ok_or("polynôme : exposants attendus")?;
        let (i, j) = (e[0].as_u64().ok_or("exposant")? as usize, e[1].as_u64().ok_or("exposant")? as usize);
        mon.push(((i, j), qs(&t[1])?));
    }
    Ok(PolyXQ::depuis_affine(m, &mon))
}
fn pave(d: &Value) -> Result<Vec<(Rational, Rational)>, String> {
    d["pave"].as_array().ok_or("pavé absent")?.iter().map(|b| Ok((q(&b[0])?, q(&b[1])?))).collect()
}

// ---------- tranches et graphe de tubes (THEORIE-G §1, §5–6, contrat §8) ----------

pub fn tranche(d: &Value) -> Result<Value, String> {
    let (prof, prof_exact) = (u(d, "prof", 10), u(d, "prof_exact", 4));
    let n = d["n"].as_u64().ok_or("n absent")? as usize;
    let ch = crate::entree::champ(d, n)?;
    let trs = d["tranches"]
        .as_array()
        .ok_or("tranches")?
        .iter()
        .map(|t| crate::entree::tranche(t, n, &ch))
        .collect::<Result<Vec<_>, String>>()?;
    let t0 = std::time::Instant::now();
    let res: Vec<Value> = trs
        .par_iter()
        .map(|t| {
            let mut tests = serde_json::Map::new();
            for x in crate::tranche::verifier(t, prof, prof_exact) {
                let (issue, temoin) = match &x.issue {
                    Issue::Prouve => ("prouve", Value::Null),
                    Issue::NonConclu => ("non_conclu", Value::Null),
                    Issue::Faux { temoin } => ("faux", json!(temoin.iter().map(|c| c.to_string()).collect::<Vec<_>>())),
                };
                tests.insert(
                    x.nom,
                    json!({"issue": issue, "cellules_intervalles": x.cellules_intervalles,
                                       "cellules_exactes": x.cellules_exactes, "temoin": temoin}),
                );
            }
            json!({"tests": tests})
        })
        .collect();
    let ok = res.iter().all(|r| r["tests"].as_object().unwrap().values().all(|t| t["issue"] == "prouve"));
    Ok(json!({"ok": ok, "tranches": res, "t": t0.elapsed().as_secs_f64()}))
}

pub fn graphe(d: &Value) -> Result<Value, String> {
    let (prof, prof_exact) = (u(d, "prof", 10), u(d, "prof_exact", 4));
    let g = crate::entree::graphe(d)?;
    let t0 = std::time::Instant::now();
    let r = crate::graphe::verifier_graphe(&g, prof, prof_exact);
    let mut out = crate::graphe::rapport_json(&r);
    out["t"] = json!(t0.elapsed().as_secs_f64());
    Ok(out)
}

// ---------- plage de paramètres ----------

pub fn plage(d: &Value) -> Result<Value, String> {
    let prof = u(d, "prof", 40);
    let ts: Vec<(String, Tache)> = d["taches"]
        .as_array()
        .ok_or("taches absent")?
        .iter()
        .map(|t| {
            let phi = t["phi"].as_array().ok_or("phi")?.iter().map(qs).collect::<Result<Vec<_>, String>>()?;
            Ok((
                t["nom"].as_str().unwrap_or("").to_string(),
                Tache { phi, r: qs(&t["r"])?, lo: q(&t["lo"])?, hi: q(&t["hi"])? },
            ))
        })
        .collect::<Result<_, String>>()?;
    let res: Vec<Value> = ts.par_iter().map(|(nom, t)| match plage::verifier(t, prof) {
        Verdict::Prouve { cellules, marge_min } => json!({"nom": nom, "issue": "prouve", "cellules": cellules, "marge_min": marge_min.to_f64()}),
        Verdict::NonConclu { cellules, reste } => json!({"nom": nom, "issue": "non_conclu", "cellules": cellules, "reste": [reste.0.to_string(), reste.1.to_string()]}),
        Verdict::Faux { s, valeur } => json!({"nom": nom, "issue": "faux", "s": s.to_string(), "valeur": valeur.to_f64()}),
    }).collect();
    let ok = res.iter().all(|r| r["issue"] == "prouve");
    Ok(json!({"ok": ok, "taches": res}))
}

// ---------- Dulac–Cherkas (THEORIE-B) ----------

pub fn dulac(d: &Value) -> Result<Value, String> {
    let m = d["m"].as_u64().ok_or("m absent")? as usize;
    let pave = pave(d)?;
    if pave.len() != m {
        return Err("pavé de dimension m".into());
    }
    let (p, qq, v) = (poly_affine(m, &d["P"])?, poly_affine(m, &d["Q"])?, poly_affine(m, &d["V"])?);
    let kappa = q(&d["kappa"])?;
    if kappa == 0 {
        return Err("κ ≠ 0".into());
    }
    let r0 = q(&d["R0"])?;
    let trou = if d["trou"].is_null() { None } else { Some(q(&d["trou"])?) };
    let (prof, prof_exact) = (u(d, "prof", 30), u(d, "prof_exact", 6));
    // mode « F » : prouver directement F(x, y; q) > 0 sur les cartes (équilibres, jacobien, …)
    let mp =
        if d.get("F").is_some_and(|f| !f.is_null()) { poly_affine(m, &d["F"])? } else { cherkas(&p, &qq, &v, &kappa) };
    let cartes = cartes_plan(&r0, trou.as_ref());
    let (dd, rap) = verifier_m(&mp, &pave, &cartes, prof, prof_exact);
    let ok = dd % 2 == 0 && rap.iter().all(|c| c.issue == Issue::Prouve);
    let cartes_j: Vec<Value> =
        rap.iter().map(|c| json!({"nom": c.nom, "issue": issue_json(&c.issue), "cellules": c.cellules})).collect();
    let mut zeros = vec![];
    let mut best: Option<usize> = None;
    if let Some(dirs) = d["directions"].as_array() {
        for dir in dirs {
            let (x0, y0) = (q(&dir[0][0])?, q(&dir[0][1])?);
            let (dx, dy) = (q(&dir[1][0])?, q(&dir[1][1])?);
            let z = descartes_uniforme(&v, (&x0, &y0), (&dx, &dy), &pave, 24);
            if let Some(k) = z {
                best = Some(best.map_or(k, |b| b.min(k)));
            }
            zeros.push(json!(z));
        }
    }
    // correction C3 : pas de borne publiée si M > 0 n'est pas prouvé ; la borne suppose un champ QUADRATIQUE (théorème P)
    let borne = if ok { best.map(|b| if trou.is_some() { b + 4 } else { b }) } else { None };
    Ok(json!({"ok": ok, "D": dd, "cartes": cartes_j, "zeros": zeros, "borne_nid": borne}))
}

pub fn escalier(d: &Value) -> Result<Value, String> {
    let m = d["m"].as_u64().ok_or("m absent")? as usize;
    let pave = pave(d)?;
    let (p, qq, v) = (poly_affine(m, &d["P"])?, poly_affine(m, &d["Q"])?, poly_affine(m, &d["V"])?);
    let kappa = q(&d["kappa"])?;
    if kappa == 0 {
        return Err("κ ≠ 0".into());
    }
    let r0 = q(&d["R0"])?;
    let rh = q(&d["rayon_trou"])?.to_f64();
    let marches = u(d, "marches", 12);
    let (prof, prof_exact) = (u(d, "prof", 30), u(d, "prof_exact", 6));
    let mp = cherkas(&p, &qq, &v, &kappa);
    let (cartes, coins) = degenere::cartes_escalier(&r0, rh, marches);
    let (dd, rap) = verifier_m(&mp, &pave, &cartes, prof, prof_exact);
    let ok = dd % 2 == 0 && rap.iter().all(|c| c.issue == Issue::Prouve);
    let cartes_j: Vec<Value> = rap
        .iter()
        .filter(|c| c.issue != Issue::Prouve)
        .map(|c| json!({"nom": c.nom, "issue": issue_json(&c.issue), "cellules": c.cellules}))
        .collect();
    let zero = Rational::new();
    let mut zeros = vec![];
    let mut best: Option<usize> = None;
    // départs : 0, puis points du bord du trou (le théorème vaut pour tout départ dans le trou fermé)
    let kk = coins.len() - 1;
    let mi = kk / 2;
    let (am, bm) = (coins[mi].0.clone(), coins[mi].1.clone());
    let neg = |x: &Rational| Rational::from(-x);
    let mut departs: Vec<((Rational, Rational), (i32, i32))> = vec![];
    for (dx, dy) in [(1, 0), (0, 1), (-1, 0), (0, -1), (1, 1), (-1, 1), (1, -1), (-1, -1)] {
        departs.push(((zero.clone(), zero.clone()), (dx, dy)));
    }
    departs.push(((coins[0].0.clone(), zero.clone()), (1, 0)));
    departs.push(((neg(&coins[0].0), zero.clone()), (-1, 0)));
    departs.push(((zero.clone(), coins[kk].1.clone()), (0, 1)));
    departs.push(((zero.clone(), neg(&coins[kk].1)), (0, -1)));
    departs.push(((am.clone(), bm.clone()), (1, 1)));
    departs.push(((neg(&am), bm.clone()), (-1, 1)));
    departs.push(((am.clone(), neg(&bm)), (1, -1)));
    departs.push(((neg(&am), neg(&bm)), (-1, -1)));
    for ((x0, y0), (dx, dy)) in departs {
        let (dx, dy) = (Rational::from(dx), Rational::from(dy));
        let z = descartes_uniforme(&v, (&x0, &y0), (&dx, &dy), &pave, 24);
        if let Some(k) = z {
            best = Some(best.map_or(k, |b| b.min(k)));
        }
        zeros.push(json!(z));
    }
    let borne = if ok { best.map(|b| b + 1) } else { None };
    let rects: Vec<Value> = cartes
        .iter()
        .filter_map(|(n, c)| match c {
            crate::dulac::Carte::Rect { x0, x1, y0, y1 } => {
                Some(json!([n, x0.to_string(), x1.to_string(), y0.to_string(), y1.to_string()]))
            }
            _ => None,
        })
        .collect();
    Ok(json!({"ok": ok, "D": dd, "cartes_non_prouvees": cartes_j, "zeros": zeros, "borne_hors_trou": borne,
              "coins": coins.iter().map(|(a, b)| json!([a.to_string(), b.to_string()])).collect::<Vec<_>>(), "rects": rects}))
}

// ---------- mur de Rolle près d'un foyer faible (degenerescences-g/THEORIE-ROLLE) ----------

/// Coefficients P, Q du champ : [[i, j, [[exposants_q, coef], …]], …].
fn pol_degenere(m: usize, v: &Value) -> Result<BTreeMap<(usize, usize), PolQ>, String> {
    let mut z = BTreeMap::new();
    for t in v.as_array().ok_or("P ou Q : liste attendue")? {
        let (i, j) = (t[0].as_u64().ok_or("i")? as usize, t[1].as_u64().ok_or("j")? as usize);
        let mut c = PolQ::new();
        for mon in t[2].as_array().ok_or("monômes")? {
            let e: Vec<usize> =
                mon[0].as_array().ok_or("exposants")?.iter().map(|x| x.as_u64().unwrap_or(0) as usize).collect();
            if e.len() != m {
                return Err("exposants de longueur m".into());
            }
            *c.entry(e).or_default() += q(&mon[1])?;
        }
        c.retain(|_, x| *x != 0);
        if !c.is_empty() {
            z.insert((i, j), c);
        }
    }
    Ok(z)
}

pub fn degenere(d: &Value) -> Result<Value, String> {
    let m = d["m"].as_u64().ok_or("m absent")? as usize;
    let qc = qs(&d["centre"])?;
    let h = qs(&d["demi"])?;
    if qc.len() != m || h.len() != m {
        return Err("centre et demi de longueur m".into());
    }
    let lam = (q(&d["lambda"][0])?, q(&d["lambda"][1])?);
    let ch = ChampDeg { m, p: pol_degenere(m, &d["P"])?, s: pol_degenere(m, &d["Q"])? };
    let mur = Mur {
        k: u(d, "k", 1),
        n: u(d, "N", 9),
        nl: u(d, "Nl", 4),
        nq: u(d, "Nq", 4),
        rc: q(&d["Rc"])?,
        rho: q(&d["rho"])?,
        prof: u(d, "prof", 20),
        prof_exact: u(d, "prof_exact", 4),
        fn2: d["fn"].as_bool().unwrap_or(false),
    };
    let t0 = std::time::Instant::now();
    if d["serie"].as_bool().unwrap_or(false) {
        // Mode « série » : d_N(r0; ℓ, ε) = Σ_j Σ (2π)^a ℓ^n ε^α c r0^j, coefficients-intervalles c = [lo, hi] (f64, arrondi
        // dirigé), et ε_err ≥ sup |d − d_N| sur |r0| ≤ R' (complexe), ℓ ∈ [λlo, λhi], |ε_i| ≤ h_i.
        let lmax = std::cmp::max(lam.0.clone().abs(), lam.1.clone().abs());
        let dev = degenere::developper_fn(&ch, &qc, mur.n, mur.nl, mur.nq, mur.fn2);
        let err = degenere::borne_erreur(&dev, &h, &lmax, &mur.rc);
        let mut termes = vec![];
        for j in 1..=mur.n {
            for ((a, al), c) in &dev.d[j] {
                if c.lo == 0.0 && c.hi == 0.0 {
                    continue;
                }
                termes.push(
                    json!({"r0": j, "deux_pi": a, "lambda": al[0], "eps": al[1..].to_vec(), "lo": c.lo, "hi": c.hi}),
                );
            }
        }
        return Ok(json!({
            "mode": "serie", "N": mur.n, "Nl": mur.nl, "Nq": mur.nq, "Rc": mur.rc.to_string(), "fn": mur.fn2,
            "pi_rationnel_erreur": "1e-50", "termes": termes,
            "erreur": err.as_ref().map(|e| json!({"q": e.eps.to_string(), "f": e.eps.to_f64()})),
            "issue": if err.is_some() { "ok" } else { "amorçage de l'erreur impossible : R' trop grand ou N trop petit" },
            "secondes": t0.elapsed().as_secs_f64()
        }));
    }
    let r = degenere::verifier(&ch, &qc, &h, (&lam.0, &lam.1), &mur);
    let f = |x: &Rational| json!({"q": x.to_string(), "f": x.to_f64()});
    Ok(json!({
        "ok": r.ok, "k": mur.k, "N": mur.n, "rho": f(&r.rho), "rho0": f(&r.rho0), "rho0_r": f(&r.rho0_r), "G": r.gsup.to_f64(),
        "C": r.c.to_f64(), "eps": r.eps.to_f64(), "defaut": r.defaut.to_f64(), "reste": r.reste.to_f64(),
        "erreur_pi": r.erreur_pi.to_f64(), "signe": r.signe, "valeur_centre": r.valeur_centre, "issue": r.issue,
        "cellules": r.cellules, "secondes_serie": r.secondes_serie, "D_s": r.coeffs, "secondes": t0.elapsed().as_secs_f64()
    }))
}

// ---------- certificat relatif par éclatement (THEORIE-RZ, REL-2) ----------

/// Défauts : poids tous égaux à 1 (éclatement homogène) ; prof = 12, prof_exact = 4 (comme les juges 2D–3D ci-dessus,
/// à remplacer par l'échelle fixe de HARMONISATION §5.4) ; s0 est une donnée de la question (taille de la zone).
pub fn echelle(d: &Value) -> Result<Value, String> {
    let (prof, prof_exact) = (u(d, "prof", 12), u(d, "prof_exact", 4));
    let phi = crate::echelle::poly_json(&d["poly"])?;
    let w: Vec<usize> = match d["poids"].as_array() {
        Some(a) => {
            a.iter().map(|x| x.as_u64().map(|x| x as usize).ok_or("poids illisible")).collect::<Result<_, _>>()?
        }
        None => vec![1; phi.nvars()],
    };
    let s0 = q(&d["s0"]).map_err(|e| format!("s0 : {e}"))?;
    let t0 = std::time::Instant::now();
    let r = crate::echelle::certifier(&phi, &w, &s0, prof, prof_exact)?;
    let mut out = crate::echelle::rapport_json(&r);
    out["t"] = json!(t0.elapsed().as_secs_f64());
    Ok(out)
}

// ---------- premier retour certifié (gnoyau::flot, INTERFACE-INTEGRATEUR.md) ----------

/// Entrée : {"m", "pave" (si m > 0), "P", "Q" (forme de `dulac`, coefficients affines en m paramètres),
/// "segments": [["a", "b"], …]} (0 < a < b sur le rayon θ = 0). Sortie : par segment, nombre exact de zéros du
/// déplacement (cycles qui coupent le segment, tous simples), uniformément sur le pavé, ou les morceaux non résolus.
pub fn retour(d: &Value) -> Result<Value, String> {
    use crate::arith::{Iv, Num};
    let m = u(d, "m", 0);
    let pv = if m > 0 { pave(d)? } else { vec![] };
    if pv.len() != m {
        return Err("retour : pavé de dimension m attendu".into());
    }
    let lit = |v: &Value| -> Result<Vec<((usize, usize), Iv)>, String> {
        let mut out = vec![];
        for t in v.as_array().ok_or("polynôme : liste attendue")? {
            let e = t[0].as_array().ok_or("polynôme : exposants attendus")?;
            let (i, j) = (e[0].as_u64().ok_or("exposant")? as usize, e[1].as_u64().ok_or("exposant")? as usize);
            let c = qs(&t[1])?;
            if c.len() != m + 1 {
                return Err("retour : coefficient affine de longueur m + 1 attendu".into());
            }
            // encadrement exact de c0 + Σ c_k q_k sur le pavé, puis arrondi vers l'extérieur
            let (mut lo, mut hi) = (c[0].clone(), c[0].clone());
            for k in 0..m {
                let (a, b) = (Rational::from(&c[k + 1] * &pv[k].0), Rational::from(&c[k + 1] * &pv[k].1));
                if a < b {
                    lo += &a;
                    hi += &b;
                } else {
                    lo += &b;
                    hi += &a;
                }
            }
            out.push(((i, j), Iv { lo: Iv::from_q(&lo).lo, hi: Iv::from_q(&hi).hi }));
        }
        Ok(out)
    };
    let ret = crate::flot::Retour::nouveau(&lit(&d["P"])?, &lit(&d["Q"])?)?;
    let mut segs = vec![];
    for sg in d["segments"].as_array().ok_or("retour : segments absents")? {
        let (a, b) = (q(&sg[0])?, q(&sg[1])?);
        let (af, bf) = (Iv::from_q(&a).lo, Iv::from_q(&b).hi);
        if !(0.0 <= af && af < bf) {
            return Err("retour : segment 0 ≤ a < b attendu (a = 0 : ]0, b], foyer exclu)".into());
        }
        let c = ret.compte(af, bf);
        segs.push(json!({"a": a.to_string(), "b": b.to_string(), "a_f64": af, "b_f64": bf, "zeros": c.zeros,
                          "morceaux": c.morceaux, "non_resolus": c.non_resolus}));
    }
    Ok(json!({"segments": segs, "regles": format!("{:?}", crate::flot::Regles::defaut())}))
}
