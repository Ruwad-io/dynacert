//! Tests of the "return_cover" command (certified topological chaos of a natural Hamiltonian flow on one energy
//! level, through covering relations of a first return map). Test case: H = ½(p₁² + p₂²) + ½ q₁² q₂², the planar
//! reduction of homogeneous SU(2) Yang–Mills, at E = 1/2, section q₁ = q₂ (research notes, yang-mills-classique).
use serde_json::{json, Value};

fn stored() -> Value {
    let p = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/return_cover_x2y2.json");
    serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
}

/// The stored certificate (found by the "search" task on 2026-12-20): a box around the saddle fixed point at the
/// origin and three charts along a transverse homoclinic orbit. About 6 minutes on 4 cores.
#[test]
#[ignore]
fn x2y2_homoclinic_certificate_proved() {
    let r = dynacert::api::call("return_cover", &stored()).unwrap();
    assert_eq!(r["proved"], true, "{r}");
    let rep = &r["report"];
    assert!(rep["map_entropy_lower_bound"].as_f64().unwrap() > 0.322, "{rep}");
    assert!(rep["flight_time_bound"].as_f64().unwrap() < 18.0, "{rep}");
    assert!(rep["flow_entropy_lower_bound"].as_f64().unwrap() > 0.0179, "{rep}");
}

/// The box around the saddle covers itself (one edge, so no entropy: not proved, but the edge holds).
#[test]
fn x2y2_saddle_box_covers_itself() {
    let mut d = stored();
    d["charts"] = json!([d["charts"][0].clone()]);
    d["edges"] = json!([[0, 0]]);
    let r = dynacert::api::call("return_cover", &d).unwrap();
    assert_eq!(r["proved"], false, "{r}");
    let m = r["report"]["edge_margins"][0].as_f64();
    assert!(m.is_some_and(|m| m > 0.0), "{r}");
}

/// An edge between two charts that do not cover each other is refused.
#[test]
fn x2y2_wrong_edge_refused() {
    let mut d = stored();
    d["charts"] = json!([d["charts"][0].clone(), d["charts"][2].clone()]);
    d["edges"] = json!([[0, 0], [1, 0], [0, 1]]);
    let r = dynacert::api::call("return_cover", &d).unwrap();
    assert_eq!(r["proved"], false, "{r}");
    assert!(r["report"]["edge_margins"][1].is_null() || r["report"]["edge_margins"][2].is_null(), "{r}");
    assert_eq!(r["report"]["map_entropy_lower_bound"], 0.0);
    assert_eq!(r["report"]["flow_entropy_lower_bound"], 0.0);
}

/// Not of the form ½|p|² + V(q): refused before any computation.
#[test]
fn non_natural_hamiltonian_refused() {
    let mut d = stored();
    d["hamiltonian"] = json!([[[0, 0, 2, 0], "1/2"], [[0, 0, 0, 2], "1/2"], [[1, 0, 1, 0], "1"]]);
    assert!(dynacert::api::call("return_cover", &d).is_err());
}

/// A chart column not tangent to the hyperplane: refused.
#[test]
fn chart_off_the_hyperplane_refused() {
    let mut d = stored();
    d["section"]["chart"] = json!([["1", "0", "0", "0"], ["0", "0", "1", "1"]]);
    assert!(dynacert::api::call("return_cover", &d).is_err());
}
