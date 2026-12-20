// Comparison of gnoyau::lean_emul with the second Python judge (gen_g.py, juge_py).
// Real input: the Sprott S certificate (11 vertices), reduced to nodes 0..6 and the last 2 of each vertex.
// Slice 6 links node 6 to the second-to-last node: it is false on purpose, so that "0" verdicts are
// compared too. Expected = output of juge_py on the same input (file produced on 2026-12-20).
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
    // Mutation: move an interior node of A0; the neighbouring slices must no longer all pass.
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
