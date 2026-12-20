//! API JSON unique (src/api.rs) : refus des commandes inconnues et des entrées illisibles ; un cas réel (plage).
//! Les binaires (gdegenere, gdulac, gplage, gtranche) donnent des sorties identiques avant et après le passage par api.rs.
mod commun;
use serde_json::json;

#[test]
fn commande_inconnue_refusee() {
    assert!(gnoyau::api::appeler("inconnue", &json!({})).is_err());
}

#[test]
fn entree_illisible_refusee() {
    assert!(gnoyau::api::appeler("dulac", &json!({"m": 0})).is_err());
    assert!(gnoyau::api::appeler("verif", &json!({})).is_err());
}

#[test]
fn plage_reelle() {
    let Some(chemin) = commun::pistes("hilbert16-murs-g/cert/entree_c1.json") else { return };
    let d: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(chemin).unwrap()).unwrap();
    let r = gnoyau::api::appeler("plage", &d).unwrap();
    assert_eq!(r["ok"], json!(true));
}
