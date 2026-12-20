// Comparison of dynacert::lean_emul with the second Python judge (gen_g.py, juge_py).
// Real input: the Sprott S certificate (11 vertices), reduced to nodes 0..6 and the last 2 of each vertex.
// Slice 6 links node 6 to the second-to-last node: it is false on purpose, so that "0" verdicts are
// compared too. Expected = output of juge_py on the same input (file produced on 2026-12-20).
mod common;
use serde_json::Value;

fn data() -> Value {
    let s =
        std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/lean_emul_S_reduit.json")).unwrap();
    serde_json::from_str(&s).unwrap()
}

#[test]
fn same_verdicts_as_python() {
    let d = data();
    let r = common::call("lean_emul", &d["input"]).unwrap();
    let att = &d["expected"]["vertices"];
    let mut zero = 0;
    for (v, e) in att.as_object().unwrap() {
        assert_eq!(r["vertices"][v]["slices"], e["slices"], "slices of {v}");
        assert_eq!(r["vertices"][v]["passages"], e["passages"], "passages of {v}");
        zero += e["slices"].as_str().unwrap().matches('0').count();
    }
    assert_eq!(r["vertices"].as_object().unwrap().len(), att.as_object().unwrap().len());
    assert!(zero > 0, "the input must contain false slices");
}

#[test]
fn modified_node_changes_the_verdict() {
    // Mutation: move an interior node of A0; the neighbouring slices must no longer all pass.
    let mut d = data();
    let r0 = common::call("lean_emul", &d["input"]).unwrap();
    let g = &mut d["input"]["cert"]["vertices"]["A0"]["nodes"][3]["g"][0];
    *g = Value::String("1".into());
    let r1 = common::call("lean_emul", &d["input"]).unwrap();
    assert_ne!(r0["vertices"]["A0"]["slices"], r1["vertices"]["A0"]["slices"]);
}

#[test]
fn input_outside_section_refused() {
    let mut d = data();
    d["input"]["cert"]["section"]["c"] = Value::String("1/2".into());
    assert!(common::call("lean_emul", &d["input"]).is_err());
}
