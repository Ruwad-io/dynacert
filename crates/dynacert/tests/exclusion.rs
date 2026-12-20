//! Tests of the `exclusion` command (THEORIE-EX): one proved case, one case with a limit cycle that must never be
//! proved, one refused input, and the search on the 3D Lorenz field (r = 1/2).
use serde_json::{json, Value};

fn probleme(n: usize, champ: Value) -> Value {
    json!({"format": "probleme/1", "n": n, "parametres": [], "pave": [], "champ": champ, "domaine": "R^n"})
}

fn foyer_fort() -> Value {
    probleme(
        2,
        json!([
            [[[1, 0], [], "-1"], [[0, 1], [], "-1"], [[3, 0], [], "-1"], [[1, 2], [], "-1"]],
            [[[1, 0], [], "1"], [[0, 1], [], "-1"], [[0, 3], [], "-1"], [[2, 1], [], "-1"]]
        ]),
    )
}

fn trou() -> Value {
    json!([[["-1/4", "1/4"], ["-1/4", "1/4"]]])
}

#[test]
fn judge_proves_strong_focus() {
    let d = json!({"problem": foyer_fort(), "holes": trou(), "kappa": "0",
                   "V": [[[2,0],[],"-1"],[[0,2],[],"-1"]]});
    let r = dynacert::api::call("exclusion_judge", &d).unwrap();
    assert_eq!(r["outcome"], "proved");
}

#[test]
fn van_der_pol_cycle_is_never_excluded() {
    // x' = y, y' = -x + (1 - x²) y has a limit cycle around the hole: no κ = 0 certificate may be accepted
    let vdp = probleme(2, json!([[[[0, 1], [], "1"]], [[[1, 0], [], "-1"], [[0, 1], [], "1"], [[2, 1], [], "-1"]]]));
    for v in [json!([[[2, 0], [], "1"], [[0, 2], [], "1"]]), json!([[[2, 0], [], "-1"], [[0, 2], [], "-1"]])] {
        let d = json!({"problem": vdp, "holes": trou(), "kappa": "0", "V": v});
        let r = dynacert::api::call("exclusion_judge", &d).unwrap();
        assert_ne!(r["outcome"], "proved");
    }
}

#[test]
fn refuses_kappa_in_dimension_three() {
    let p = probleme(3, json!([[[[1, 0, 0], [], "-1"]], [[[0, 1, 0], [], "-1"]], [[[0, 0, 1], [], "-1"]]]));
    let d = json!({"problem": p, "holes": [], "kappa": "1", "V": [[[2,0,0],[],"1"]]});
    assert!(dynacert::api::call("exclusion_judge", &d).is_err());
}

#[test]
fn search_lorenz_low_r() {
    let p = probleme(
        3,
        json!([
            [[[1, 0, 0], [], "-10"], [[0, 1, 0], [], "10"]],
            [[[1, 0, 0], [], "1/2"], [[0, 1, 0], [], "-1"], [[1, 0, 1], [], "-1"]],
            [[[1, 1, 0], [], "1"], [[0, 0, 1], [], "-8/3"]]
        ]),
    );
    let d = json!({"problem": p, "holes": [[["-1/4","1/4"],["-1/4","1/4"],["-1/4","1/4"]]]});
    let r = dynacert::api::call("exclusion", &d).unwrap();
    assert_eq!(r["outcome"], "proved");
    assert_eq!(r["bound"], 0);
}

fn theoreme_c() -> Value {
    // THEOREM C family of THEORIE-B, box B1, written by essais/construire_c.py (field expanded by sympy)
    let txt = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/exclusion_pb_C.json")).unwrap();
    serde_json::from_str(&txt).unwrap()
}

fn v_theoreme_c() -> Value {
    json!([
        [[2, 0], [0, 0, 0, 0], "1"],
        [[1, 1], [0, 0, 0, 0], "2571/200000"],
        [[0, 2], [0, 0, 0, 0], "998619/1000000"],
        [[0, 0], [0, 0, 0, 0], "-30273/250000"]
    ])
}

#[test]
fn replays_theorem_c_certificate() {
    // comparison with gdulac (REGLES-CODE §4): same certificate, same verdict, independent chart code
    let d = json!({"problem": theoreme_c(), "holes": [], "kappa": "-1", "V": v_theoreme_c()});
    assert_eq!(dynacert::api::call("exclusion_judge", &d).unwrap()["outcome"], "proved");
}

#[test]
fn theorem_c_with_positive_kappa_is_refuted() {
    // κ = +1 with no hole would prove "no cycle", false (the box has exactly one cycle): exact witness expected
    let d = json!({"problem": theoreme_c(), "holes": [], "kappa": "1", "V": v_theoreme_c()});
    assert_ne!(dynacert::api::call("exclusion_judge", &d).unwrap()["outcome"], "proved");
}

#[test]
fn ray_count_sees_the_oval_of_theorem_c() {
    // EX-2-I: the oval {V = 0} of theorem C (radius ≈ 0.35) surrounds a small hole at the focus, so every axis ray
    // from the hole crosses it exactly once: N = 1 (a count of 0 would mean the ray counter is wrong), bound 1 + 0 + 1
    let hole = json!([[["-1/16", "1/16"], ["-1/16", "1/16"]]]);
    let d = json!({"problem": theoreme_c(), "holes": hole, "kappa": "-1", "V": v_theoreme_c(), "index_hole": 0});
    let r = dynacert::api::call("exclusion_judge", &d).unwrap();
    assert_eq!(r["outcome"], "proved");
    assert_eq!(r["index_bound"]["n_ray"], 1);
    assert_eq!(r["index_bound"]["bound"], 2);
    assert_eq!(r["index_bound"]["theorem"], "EX-2-I");
}

#[test]
fn index_hole_is_refused_outside_the_plane() {
    let d = json!({"problem": theoreme_c(), "holes": [], "kappa": "-1", "V": v_theoreme_c(), "index_hole": 0});
    assert!(dynacert::api::call("exclusion_judge", &d).is_err());
}

#[test]
fn a_hole_with_an_equilibrium_is_not_charged() {
    // EX-2-I: a second hole declared to hold an equilibrium cannot sit between two cycles: bound 1 + 0 + N
    let holes = json!([[["-1/16", "1/16"], ["-1/16", "1/16"]], [["2", "3"], ["2", "3"]]]);
    let d = json!({"problem": theoreme_c(), "holes": holes, "kappa": "-1", "V": v_theoreme_c(), "index_hole": 0});
    let r = dynacert::api::call("exclusion_judge", &d).unwrap();
    assert_eq!(r["index_bound"]["bound"], 3);
    let mut d2 = d.clone();
    d2["holes_with_equilibrium"] = json!([1]);
    assert_eq!(dynacert::api::call("exclusion_judge", &d2).unwrap()["index_bound"]["bound"], 2);
}

#[test]
fn repeated_or_unknown_holes_with_equilibrium() {
    // a repeated entry counts once (no underflow to a false bound 0); an unknown hole is an error
    let holes = json!([[["-1/16", "1/16"], ["-1/16", "1/16"]], [["2", "3"], ["2", "3"]]]);
    let mut d = json!({"problem": theoreme_c(), "holes": holes, "kappa": "-1", "V": v_theoreme_c(), "index_hole": 0});
    d["holes_with_equilibrium"] = json!([1, 1, 0]);
    assert_eq!(dynacert::api::call("exclusion_judge", &d).unwrap()["index_bound"]["bound"], 2);
    d["holes_with_equilibrium"] = json!([2]);
    assert!(dynacert::api::call("exclusion_judge", &d).is_err());
}
