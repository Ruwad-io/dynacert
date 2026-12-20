//! Tests of the "learning_cover" command (certified chaos of multiplicative weights in finite games).
use serde_json::{json, Value};

/// Two agents, two links with linear costs c_e(load) = k_e · load, costs as a game (kind "cost").
/// Profile index s1 * 2 + s2 (s = 0: first link).
fn congestion(k1: Value, k2: Value, e1: Value, e2: Value) -> Value {
    // cost of a player on link e with load l: k_e * l; written as products of intervals through strings
    let cost = |link: usize, load: i64| -> Value {
        let k = if link == 0 { &k1 } else { &k2 };
        match k {
            Value::Array(a) => json!(a.iter().map(|x| mul(x.as_str().unwrap(), load)).collect::<Vec<_>>()),
            Value::String(s) => json!(mul(s, load)),
            _ => panic!(),
        }
    };
    let mut p1 = vec![];
    let mut p2 = vec![];
    for s1 in 0..2 {
        for s2 in 0..2 {
            let load = if s1 == s2 { 2 } else { 1 };
            p1.push(cost(s1, load));
            p2.push(cost(s2, load));
        }
    }
    json!({"strategies": [2, 2], "steps": [e1, e2], "payoffs": [p1, p2], "kind": "cost"})
}

fn mul(q: &str, l: i64) -> String {
    let r: rug::Rational = q.parse().unwrap();
    (r * l).to_string()
}

#[test]
fn snap_back_asymmetric_steps_proved() {
    // steps 40 and 34: no invariant diagonal, the classical one-dimensional reduction does not apply
    let g = congestion(json!("1/4"), json!("7/20"), json!("40"), json!("34"));
    let r = dynacert::api::call("learning_cover", &json!({"task": "search", "game": g})).unwrap();
    assert_eq!(r["proved"], true, "{r}");
    assert!(r["entropy_lower_bound"].as_f64().unwrap() > 0.2, "{r}");
    std::fs::write("/tmp/lc/asym.json", serde_json::to_string_pretty(&r).unwrap()).ok();
    // the judge alone, on the returned certificate
    let v = dynacert::api::call(
        "learning_cover",
        &json!({"task": "verify", "game": g, "charts": r["charts"], "edges": r["edges"]}),
    )
    .unwrap();
    assert_eq!(v["proved"], true, "{v}");
}

#[test]
fn refused_inputs() {
    let g = congestion(json!("1/4"), json!("7/20"), json!("40"), json!("-1"));
    assert!(dynacert::api::call("learning_cover", &json!({"task": "search", "game": g})).is_err());
    let g = congestion(json!("1/4"), json!("7/20"), json!("40"), json!("34"));
    assert!(dynacert::api::call("learning_cover", &json!({"task": "nothing", "game": g})).is_err());
}

#[test]
fn small_steps_not_concluded() {
    // small steps: MWU converges to the mixed equilibrium (no repelling fixed point), nothing can be proved
    let g = congestion(json!("1/4"), json!("7/20"), json!("1"), json!("1"));
    let r = dynacert::api::call("learning_cover", &json!({"task": "search", "game": g})).unwrap();
    assert_eq!(r["proved"], false, "{r}");
}

#[test]
fn box_of_games_proved() {
    // every game of the box ε₂ ∈ [32, 36] (ε₁ = 40): a set of positive measure of step pairs, split in sub-boxes
    let g = congestion(json!("1/4"), json!("7/20"), json!("40"), json!(["32", "36"]));
    let r = dynacert::api::call("learning_cover", &json!({"task": "search", "game": g})).unwrap();
    assert_eq!(r["proved"], true, "{}", r["leaves"]);
    assert!(r["entropy_lower_bound"].as_f64().unwrap() > 0.32);
    std::fs::write("/tmp/lc/box_e2.json", serde_json::to_string_pretty(&r).unwrap()).ok();
}

#[test]
fn three_agents_two_links_proved() {
    // beyond 2 × 2: three agents on two links, three different steps (a 3-dimensional map, no symmetry)
    let k = ["1/4", "7/20"];
    let steps = ["40", "36", "32"];
    let mut pay = vec![vec![]; 3];
    for idx in 0..8 {
        let prof = [idx / 4, (idx / 2) % 2, idx % 2];
        for i in 0..3 {
            let load = prof.iter().filter(|&&s| s == prof[i]).count() as i64;
            pay[i].push(json!(mul(k[prof[i]], load)));
        }
    }
    let g = json!({"strategies": [2, 2, 2], "steps": steps, "payoffs": pay, "kind": "cost"});
    let r = dynacert::api::call("learning_cover", &json!({"task": "search", "game": g})).unwrap();
    assert_eq!(r["proved"], true, "{r}");
    assert!(r["entropy_lower_bound"].as_f64().unwrap() > 0.32);
    std::fs::write("/tmp/lc/three_agents.json", serde_json::to_string_pretty(&r).unwrap()).ok();
}

#[test]
fn full_dimensional_box_proved() {
    // a box with non-empty interior in the space of all 2 × 2 cost games and step pairs (8 costs ± 2·10⁻⁵ at most,
    // 2 steps ± 10⁻³): every entry is an independent interval, so the set has positive Lebesgue measure in R^10
    let g = congestion(
        json!(["24999/100000", "25001/100000"]),
        json!(["34999/100000", "35001/100000"]),
        json!(["39999/1000", "40001/1000"]),
        json!(["33999/1000", "34001/1000"]),
    );
    let r = dynacert::api::call("learning_cover", &json!({"task": "search", "game": g})).unwrap();
    assert_eq!(r["proved"], true, "{r}");
    assert!(r["entropy_lower_bound"].as_f64().unwrap() > 0.32);
    std::fs::write("/tmp/lc/full_box.json", serde_json::to_string_pretty(&r).unwrap()).ok();
}

#[test]
fn escape_measure_bound_decreases() {
    // the chaotic game of the first test: the starts that never reach a strict pure equilibrium have small measure
    let g = congestion(json!("1/4"), json!("7/20"), json!("40"), json!("34"));
    let r = dynacert::api::call("learning_cover", &json!({"task": "escape_measure", "game": g, "levels": 10})).unwrap();
    std::fs::create_dir_all("/tmp/lc").ok();
    std::fs::write("/tmp/lc/escape.json", serde_json::to_string_pretty(&r).unwrap()).ok();
    let traps = r["traps"].as_array().unwrap();
    assert!(traps.len() >= 2, "{r}");
    let lv = r["levels"].as_array().unwrap();
    let b: Vec<f64> = lv.iter().map(|l| l["measure_bound_f64"].as_f64().unwrap()).collect();
    assert!(b.windows(2).all(|w| w[1] <= w[0]), "{b:?}");
    assert!(*b.last().unwrap() < 0.5, "{b:?}");
}

/// One non-atomic population on three links with costs k_s · load_s (kind "cost", "population": true).
fn population_three_links(step: &str) -> Value {
    let k = ["1", "2", "3"];
    let mut p = vec![];
    for (s, ks) in k.iter().enumerate() {
        for f in 0..3 {
            p.push(json!(if s == f { *ks } else { "0" }));
        }
    }
    json!({"strategies": [3], "population": true, "steps": [step], "payoffs": [p], "kind": "cost"})
}

#[test]
fn population_three_links_rotating_period_two_proved() {
    // the repeller is a period-2 orbit whose multipliers are complex: two edges need the linear homotopy (J')
    let g = population_three_links("10");
    let r = dynacert::api::call("learning_cover", &json!({"task": "search", "game": g})).unwrap();
    assert_eq!(r["proved"], true, "{r}");
    assert_eq!(r["report"]["period"], 2, "{r}");
    assert_eq!(r["period"], 2);
    let mut archived = r.clone();
    archived["task"] = json!("verify");
    archived.as_object_mut().unwrap().remove("period");
    assert_eq!(dynacert::api::call("learning_cover", &archived).unwrap()["proved"], true);
    archived["period"] = json!(-1);
    assert!(dynacert::api::call("learning_cover", &archived).is_err());
    let h = r["entropy_lower_bound"].as_f64().unwrap();
    assert!(h > 0.19 && h < 0.2, "{r}");
    // the stored certificate verifies on its own, with its period
    let v = json!({"task": "verify", "game": r["game"], "charts": r["charts"], "edges": r["edges"], "period": 2});
    let rv = dynacert::api::call("learning_cover", &v).unwrap();
    assert_eq!(rv["proved"], true, "{rv}");
    // with the wrong period the same charts do not certify
    let w = json!({"task": "verify", "game": r["game"], "charts": r["charts"], "edges": r["edges"], "period": 1});
    let rw = dynacert::api::call("learning_cover", &w).unwrap();
    assert_eq!(rw["proved"], false, "{rw}");
    assert_eq!(rw["report"]["entropy_lower_bound"], 0.0);
}

#[test]
fn population_input_checked() {
    // a population game has one strategy count and k*k payoffs
    let g = json!({"strategies": [3, 3], "population": true, "steps": ["1", "1"],
                   "payoffs": [vec!["0"; 9], vec!["0"; 9]], "kind": "cost"});
    assert!(dynacert::api::call("learning_cover", &json!({"task": "search", "game": g})).is_err());
}

/// Identity dynamics with full symbolic adjacency. The graph alone does not prove chaos.
#[test]
fn game_cannot_exempt_state_coordinates_as_parameters() {
    use dynacert::learning_cover::{edge_margin, judge, Chart, Game, Rules};
    let game = json!({"strategies":[2], "steps":[1], "payoffs":[[0,0]]});
    let edges = json!([[0, 0], [0, 1], [1, 0], [1, 1]]);
    let mut request = json!({"task":"verify","game":game,"edges":edges,"charts":[
        {"c":[0],"m":[[1]],"u":0,"fibre":1}, {"c":[4],"m":[[1]],"u":0,"fibre":1}]});
    let verify = |d: &Value| dynacert::api::call("learning_cover", d);
    assert!(verify(&request).unwrap_err().contains("fibre"));
    for c in request["charts"].as_array_mut().unwrap() {
        c["fibre"] = json!(0);
    }
    let report = verify(&request).unwrap();
    assert_eq!(report["proved"], false);
    assert_eq!(report["report"]["rho_min"], "2");
    assert_eq!(report["report"]["entropy_lower_bound"], 0.0);
    for invalid in [json!(-1), json!(u64::MAX), json!(1.5), json!(null)] {
        let mut d = request.clone();
        d["charts"][0]["fibre"] = invalid;
        assert!(verify(&d).is_err());
    }
    request["edges"] = json!([]);
    assert!(verify(&request).is_err());

    // Direct Rust calls cannot authorize fibre coordinates by mutating chart fields either.
    let map = Game::from_json(&game).unwrap().map();
    let mut charts: Vec<_> =
        request["charts"].as_array().unwrap().iter().map(|c| Chart::from_json(c).unwrap()).collect();
    for c in &mut charts {
        c.fibre = 1;
    }
    let rules = Rules::standard();
    assert!(edge_margin(&map, &charts[0], &charts[1], &rules).is_none());
    assert_eq!(judge(&map, &charts, &[(0, 0), (0, 1), (1, 0), (1, 1)], &rules)["proved"], false);

    // Nonempty (S) tests would remain in this partial exemption. Games still have no parameter row.
    let partial = json!({"task":"verify","edges":edges,
        "game":{"strategies":[2,2],"steps":[1,1],"payoffs":[[0,0,0,0],[0,0,0,0]]},
        "charts":[{"c":[0,0],"m":[[1,0],[0,1]],"u":0,"fibre":1},{"c":[4,0],"m":[[1,0],[0,1]],"u":0,"fibre":1}]});
    assert!(verify(&partial).unwrap_err().contains("fibre"));
}
