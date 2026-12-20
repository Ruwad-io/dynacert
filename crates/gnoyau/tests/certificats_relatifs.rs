//! Tests des modules echelle, recollement et temoin (pistes/certificats-relatifs-g/THEORIE-RZ.md).
//! Chaque exemple est un test (REGLES-CODE §2) : aucun nom d'équation dans le code des modules.
use gnoyau::api::appeler;
use gnoyau::echelle;
use gnoyau::poly::Poly;
use gnoyau::recollement::{self, Segment, Sens};
use gnoyau::temoin::{self, Creux, SystemeCreux};
use gnoyau::verdict::{positif_auto, Issue};
use rug::{Integer, Rational};
use serde_json::json;

fn r(s: &str) -> Rational {
    s.parse().unwrap()
}

// ---------------- echelle ----------------

/// Φ = 2(x⁴ + y⁴) = ∇g·V pour V = (y − x³, −x − y³), g = −(x² + y²)… au signe près : Φ s'annule à l'origine.
/// Le juge absolu échoue (témoin exact Φ(0) = 0) ; le certificat relatif (ordre 4) réussit et s'arrête à la partie
/// principale (le reste est nul).
#[test]
fn plancher_absolu_puis_relatif() {
    let phi = Poly::depuis_monomes(vec![4, 4], &[(vec![4, 0], r("2")), (vec![0, 4], r("2"))]);
    let b = vec![(r("-1"), r("1")), (r("-1"), r("1"))];
    let (ri, re) = positif_auto(&phi, &b, 10, 4);
    let issue = re.map_or(ri.issue, |x| x.issue);
    assert!(matches!(issue, Issue::Faux { .. }), "le juge absolu doit échouer : {issue:?}");
    let rap = echelle::certifier(&phi, &[1, 1], &r("1"), 12, 4).unwrap();
    assert_eq!(rap.ordre, 4);
    assert!(rap.prouve);
    assert!(rap.cartes.iter().all(|c| c.issue == Issue::Prouve && c.arret));
    assert!(rap.cartes.iter().all(|c| c.marge_principale == r("2")));
}

/// Φ = x² + y⁴ + x y³ : l'éclatement homogène échoue (partie principale X², nulle sur le diviseur) ; les poids
/// (2, 1) de la structure (polygone de Newton) réussissent : partie principale x² + y⁴, reste ± s·X.
#[test]
fn poids_quasi_homogenes() {
    let phi = Poly::depuis_monomes(vec![2, 4], &[(vec![2, 0], r("1")), (vec![0, 4], r("1")), (vec![1, 3], r("1"))]);
    let homog = echelle::certifier(&phi, &[1, 1], &r("1/2"), 12, 4).unwrap();
    assert_eq!(homog.ordre, 2);
    assert!(!homog.cartes.iter().all(|c| c.arret), "l'homogène ne doit pas s'arrêter à la partie principale");
    let pond = echelle::certifier(&phi, &[2, 1], &r("1/2"), 12, 4).unwrap();
    assert_eq!(pond.ordre, 4);
    assert!(pond.prouve, "{:?}", pond.cartes);
}

#[test]
fn echelle_par_api() {
    let d = json!({"poly": {"deg": [2, 4], "monomes": [[[2, 0], "1"], [[0, 4], "1"], [[1, 3], "1"]]}, "poids": [2, 1], "s0": "1/2"});
    let v = appeler("echelle", &d).unwrap();
    assert_eq!(v["ordre"], 4);
    assert_eq!(v["prouve"], true);
}

// ---------------- temoin ----------------

#[test]
fn arrondi_fractions_continues() {
    assert_eq!(temoin::rationnel_proche(std::f64::consts::PI, &Integer::from(1000)), r("355/113"));
    assert_eq!(temoin::rationnel_proche(-0.5, &Integer::from(10)), r("-1/2"));
    assert_eq!(temoin::rationnel_proche(0.1, &Integer::from(100)), r("1/10"));
}

#[test]
fn krawczyk_cercle_et_diagonale() {
    // x² + y² − 1 = 0, x − y = 0 : zéro unique près de (1/√2, 1/√2) ; signe de x : +
    let f1 = Creux { n: 2, mon: vec![(vec![2, 0], r("1")), (vec![0, 2], r("1")), (vec![0, 0], r("-1"))] };
    let f2 = Creux { n: 2, mon: vec![(vec![1, 0], r("1")), (vec![0, 1], r("-1"))] };
    let sx = Creux { n: 2, mon: vec![(vec![1, 0], r("1"))] };
    let s = SystemeCreux(vec![f1, f2]);
    let m = vec![Rational::from_f64(std::f64::consts::FRAC_1_SQRT_2).unwrap(); 2];
    let rap = temoin::krawczyk(&s, &m, None, None, &[sx], &temoin::Regles::defaut()).unwrap();
    assert!(rap.prouve, "{rap:?}");
    assert_eq!(rap.signes, vec![1]);
    // un mauvais point (loin du zéro) n'est pas prouvé avec un petit rayon
    let loin = vec![r("1/2"), r("1/2")];
    let rap2 = temoin::krawczyk_test(
        &SystemeCreux(s.0.clone()),
        &loin,
        &[r("1/1000"), r("1/1000")],
        &[vec![r("1"), r("1")], vec![r("1"), r("-1")]],
        &[],
    );
    assert!(!rap2.prouve);
}

/// The same system without exact evaluation: F(m) is known only in floating-point intervals.
struct SansExact(SystemeCreux);
impl temoin::Systeme for SansExact {
    fn dim(&self) -> usize {
        self.0.dim()
    }
    fn evaluer(&self, x: &[gnoyau::arith::Iv]) -> Vec<temoin::IvGrad> {
        self.0.evaluer(x)
    }
}

/// f = (x² − 2) + 10⁸ (x² − 2)²: simple root √2, f′ ≈ 2.8 but f″ ≈ 1.6e9. In doubles, F(m) carries an absolute
/// error ≈ 1e8 × ulp (cancellation of large terms): this needs r ≳ 1e-8, while the curvature needs r ≲ 1e-9.
/// No radius window: the floating-point judge fails. With exact F(m) (rational point), the floor disappears.
#[test]
fn krawczyk_plancher_flottant_leve_par_f_exact() {
    let f = Creux { n: 1, mon: vec![(vec![4], r("100000000")), (vec![2], r("-399999999")), (vec![0], r("399999998"))] };
    let sx = Creux { n: 1, mon: vec![(vec![1], r("1"))] };
    let m = vec![Rational::from_f64(std::f64::consts::SQRT_2).unwrap()];
    let regles = temoin::Regles::defaut();
    let flottant =
        temoin::krawczyk(&SansExact(SystemeCreux(vec![f.clone()])), &m, None, None, std::slice::from_ref(&sx), &regles);
    assert!(!flottant.unwrap().prouve, "the floating-point judge should not conclude");
    let rap = temoin::krawczyk(&SystemeCreux(vec![f]), &m, None, None, &[sx], &regles).unwrap();
    assert!(rap.prouve, "{rap:?}");
    assert_eq!(rap.signes, vec![1]);
}

#[test]
fn krawczyk_par_api() {
    let d = json!({"juge": "krawczyk", "m": ["7071067811865476/10000000000000000", "7071067811865476/10000000000000000"],
        "systeme": [[[[2, 0], "1"], [[0, 2], "1"], [[0, 0], "-1"]], [[[1, 0], "1"], [[0, 1], "-1"]]],
        "signes": [[[[0, 1], "-1"]]]});
    let v = appeler("temoin", &d).unwrap();
    assert_eq!(v["issue"], "prouve");
    assert_eq!(v["signes"][0], -1);
}

#[test]
fn affine_projection_exacte() {
    // dual de LP : poids ≥ 0 de somme 1, avec Lᵀ y = 0 pour L = (1, −1, 0) en colonne : y0 = y1
    let d = json!({"juge": "affine", "w": [0.3333333, 0.3333334, 0.3333333],
        "a": [["1", "1", "1"], ["1", "-1", "0"]], "b": ["1", "0"], "positifs": [0, 1, 2]});
    let v = appeler("temoin", &d).unwrap();
    assert_eq!(v["issue"], "prouve", "{v}");
    let w: Vec<Rational> = v["w"].as_array().unwrap().iter().map(|x| r(x.as_str().unwrap())).collect();
    assert_eq!(Rational::from(&w[0] + &w[1]) + &w[2], r("1"));
    assert_eq!(w[0], w[1]);
    // incompatible
    let d2 = json!({"juge": "affine", "w": [0.5, 0.5], "a": [["1", "1"], ["2", "2"]], "b": ["1", "3"]});
    assert_eq!(appeler("temoin", &d2).unwrap()["issue"], "non_conclu");
}

// ---------------- recollement ----------------

/// Polygone de sommets r·((1 − t²), 2t)/(1 + t²), t rationnel (points exacts d'un cercle), plus (−r, 0).
fn polygone_cercle(rayon: &Rational) -> Vec<(Rational, Rational)> {
    let ts =
        ["-8", "-4", "-2", "-3/2", "-1", "-3/4", "-1/2", "-1/4", "0", "1/4", "1/2", "3/4", "1", "3/2", "2", "4", "8"];
    let mut v: Vec<(Rational, Rational)> = ts
        .iter()
        .map(|t| {
            let t = r(t);
            let d = Rational::from(1) + Rational::from(&t * &t);
            (Rational::from(1) - Rational::from(&t * &t)) * rayon.clone() / d.clone()
        })
        .zip(ts.iter().map(|t| {
            let t = r(t);
            let d = Rational::from(1) + Rational::from(&t * &t);
            Rational::from(2) * t * rayon.clone() / d
        }))
        .collect();
    v.push((Rational::from(-rayon), Rational::new()));
    v
}

/// Champ à cycle limite r = 1 : ẋ = −y + x(1 − x² − y²), ẏ = x + y(1 − x² − y²).
fn champ_cycle() -> (recollement::Creux2, recollement::Creux2) {
    let p = vec![((0, 1), r("-1")), ((1, 0), r("1")), ((3, 0), r("-1")), ((1, 2), r("-1"))];
    let q = vec![((1, 0), r("1")), ((0, 1), r("1")), ((2, 1), r("-1")), ((0, 3), r("-1"))];
    (p, q)
}

#[test]
fn polygones_sans_contact_et_graphe() {
    let (p, q) = champ_cycle();
    // sommets du polygone dans le sens direct (angle croissant) : vérification de l'ordre
    let int = polygone_cercle(&r("1/2"));
    let ext = polygone_cercle(&r("2"));
    assert_eq!(recollement::polygone_transverse(&p, &q, &int, 30, 6).unwrap(), Sens::Sortant);
    assert_eq!(recollement::polygone_transverse(&p, &q, &ext, 30, 6).unwrap(), Sens::Entrant);
    // un carré centré en 0 a des contacts avec ce champ (la rotation domine sur ses arêtes)
    let carre = vec![(r("-1/2"), r("-1/2")), (r("1/2"), r("-1/2")), (r("1/2"), r("1/2")), (r("-1/2"), r("1/2"))];
    assert!(recollement::polygone_transverse(&p, &q, &carre, 30, 6).is_err());
    // zones : disque (0 cycle), anneau (1), extérieur borné (0) ; passages permis : disque → anneau, extérieur → anneau
    let zones = vec![
        recollement::Zone { nom: "disque".into(), sorte: "bloc".into(), borne: Some(0) },
        recollement::Zone { nom: "anneau".into(), sorte: "retour".into(), borne: Some(1) },
        recollement::Zone { nom: "dehors".into(), sorte: "dulac".into(), borne: Some(0) },
    ];
    let comps = recollement::composantes(3, &[(0, 1), (2, 1)]);
    assert!(comps.iter().all(|c| c.triviale));
    assert_eq!(recollement::total(&zones, &comps), Some(1));
    // une boucle (passage anneau → anneau par le transit non exclu) rend le total inconnu
    let comps2 = recollement::composantes(3, &[(0, 1), (2, 1), (1, 1)]);
    assert_eq!(recollement::total(&zones, &comps2), None);
}

#[test]
fn raccords_section_et_confinement() {
    let segs = vec![
        Segment { lo: r("0"), hi: r("1/10"), compte: 1, signe_lo: 0, signe_hi: -1 },
        Segment { lo: r("1/10"), hi: r("1/5"), compte: 1, signe_lo: -1, signe_hi: 1 },
    ];
    assert_eq!(recollement::raccord_section(&segs, &r("0"), &r("1/5")), Ok(2));
    let mauvais = vec![segs[0].clone(), Segment { signe_lo: 1, ..segs[1].clone() }];
    assert!(recollement::raccord_section(&mauvais, &r("0"), &r("1/5")).is_err());
    let trou = vec![segs[0].clone(), Segment { lo: r("1/9"), ..segs[1].clone() }];
    assert!(recollement::raccord_section(&trou, &r("0"), &r("1/5")).is_err());
    // C = 7/100 : e^{2πC} ≈ 1,553
    assert!(recollement::raccord_confinement(&r("7/100"), &r("1/10"), &r("1/5"), &r("6/100"), &r("32/100")).is_ok());
    assert!(recollement::raccord_confinement(&r("7/100"), &r("1/10"), &r("1/5"), &r("7/100"), &r("32/100")).is_err());
}

#[test]
fn recollement_par_api() {
    let d = json!({
        "zones": [{"nom": "disque", "sorte": "mur", "borne": 1}, {"nom": "anneau", "sorte": "retour", "borne": 1},
                  {"nom": "dehors", "sorte": "dulac", "borne": 0}],
        "arcs": [[0, 1], [2, 1]],
        "raccords": [{"sorte": "confinement", "c": "7/100", "r_min": "1/10", "r_max": "1/5", "segment": ["6/100", "32/100"]}]
    });
    let v = appeler("recollement", &d).unwrap();
    assert_eq!(v["total"], 2);
    assert_eq!(v["raccords"][0]["issue"], "prouve");
}
