//! Juge min de la boîte à théorèmes (gnoyau::bernstein::min_json) : valeurs exactes connues.
use serde_json::json;

fn min(e: serde_json::Value) -> String {
    gnoyau::bernstein::min_json(&e).unwrap()["min"].as_str().unwrap().to_string()
}

#[test]
fn coin_exact() {
    // p = x + y sur [1, 2]² : minimum 2, atteint au coin (1, 1)
    let e = json!({"prof": 3, "polys": [{"deg": [1, 1], "monomes": [[[1, 0], "1"], [[0, 1], "1"]]}],
                   "cellules": [[["1", "2"], ["1", "2"]]]});
    assert_eq!(min(e), "2");
}

#[test]
fn borne_inferieure_et_paires() {
    // p = (x − 1/2)² = x² − x + 1/4 sur [0, 1]² : la borne subdivisée est ≤ 0 = min p, et > −1/4
    let p = json!({"deg": [2, 0], "monomes": [[[2, 0], "1"], [[1, 0], "-1"], [[0, 0], "1/4"]]});
    let q = json!({"deg": [1, 0], "monomes": [[[0, 0], "5"]]});
    let e = json!({"prof": 4, "polys": [p, q], "cellules": [[["0", "1"], ["0", "1"]], [["2", "3"], ["0", "1"]]],
                   "paires": [[0, 0], [1, 1]]});
    let m = rug::Rational::from(rug::Rational::parse(min(e)).unwrap());
    assert!(m <= 0 && m > rug::Rational::from((-1, 4)));
    // la paire (0, 1) seule : p ≥ 9/4 sur [2, 3], borne de coin atteinte
    let e = json!({"prof": 4, "polys": [p_clone()], "cellules": [[["2", "3"], ["0", "1"]]]});
    assert_eq!(min(e), "9/4");
}

fn p_clone() -> serde_json::Value {
    json!({"deg": [2, 0], "monomes": [[[2, 0], "1"], [[1, 0], "-1"], [[0, 0], "1/4"]]})
}

/// REGLES-CODE §4 : sur des entrées réelles de l'étage 0 (CE-A, double puits, van der Pol N = 64), la commande
/// « min » de gnoyau::api rend exactement la marge t gelée, calculée par l'ancien juge Python (min_exact, Fraction).
#[test]
fn identique_aux_certificats_geles() {
    let s = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/donnees/min_bernstein_geles.json"))
        .unwrap();
    let cas: Vec<serde_json::Value> = serde_json::from_str(&s).unwrap();
    assert_eq!(cas.len(), 3);
    for c in &cas {
        let r = gnoyau::api::appeler("min", &c["entree"]).unwrap();
        let a = rug::Rational::from(rug::Rational::parse(r["min"].as_str().unwrap()).unwrap());
        let b = rug::Rational::from(rug::Rational::parse(c["t_gele"].as_str().unwrap()).unwrap());
        assert_eq!(a, b, "{}", c["source"]);
    }
}
