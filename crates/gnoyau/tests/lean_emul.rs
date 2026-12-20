// Comparaison de gnoyau::lean_emul avec le second juge Python (pistes/lean-dynamique/gen/gen_g.py, juge_py).
// Entrée réelle : le certificat de Sprott S (11 sommets), réduit aux nœuds 0..6 et aux 2 derniers de chaque sommet.
// La tranche 6 relie le nœud 6 à l'avant-dernier nœud : elle est fausse exprès, pour que des verdicts « 0 » soient
// comparés aussi. Attendu = sortie de juge_py sur la même entrée (fichier produit le 20 déc. 2026).
use serde_json::Value;

fn donnees() -> Value {
    let s =
        std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/donnees/lean_emul_S_reduit.json")).unwrap();
    serde_json::from_str(&s).unwrap()
}

#[test]
fn memes_verdicts_que_python() {
    let d = donnees();
    let r = gnoyau::api::appeler("lean_emul", &d["entree"]).unwrap();
    let att = &d["attendu"]["sommets"];
    let mut zero = 0;
    for (v, e) in att.as_object().unwrap() {
        assert_eq!(r["sommets"][v]["tranches"], e["tranches"], "tranches de {v}");
        assert_eq!(r["sommets"][v]["passages"], e["passages"], "passages de {v}");
        zero += e["tranches"].as_str().unwrap().matches('0').count();
    }
    assert_eq!(r["sommets"].as_object().unwrap().len(), att.as_object().unwrap().len());
    assert!(zero > 0, "l'entrée doit contenir des tranches fausses");
}

#[test]
fn noeud_modifie_change_le_verdict() {
    // Mutation : on déplace un nœud intérieur de A0 ; les tranches voisines ne doivent plus toutes passer.
    let mut d = donnees();
    let r0 = gnoyau::api::appeler("lean_emul", &d["entree"]).unwrap();
    let g = &mut d["entree"]["cert"]["sommets"]["A0"]["noeuds"][3]["g"][0];
    *g = Value::String("1".into());
    let r1 = gnoyau::api::appeler("lean_emul", &d["entree"]).unwrap();
    assert_ne!(r0["sommets"]["A0"]["tranches"], r1["sommets"]["A0"]["tranches"]);
}

#[test]
fn entree_hors_section_refusee() {
    let mut d = donnees();
    d["entree"]["cert"]["section"]["c"] = Value::String("1/2".into());
    assert!(gnoyau::api::appeler("lean_emul", &d["entree"]).is_err());
}
