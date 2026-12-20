//! Verify interfaces and the matching of all intervals in the q03 cover.
//! The transfer by Jordan separation and the origin argument are in the
//! research notes. No inference about other cubic systems.
mod common;
use dynacert::api::{call, q};
use rug::{ops::Pow, Rational};
use serde_json::{json, Value};

fn read(name: &str) -> Value {
    let file = common::data_root(name).expect("set DYNACERT_DATA");
    serde_json::from_slice(&std::fs::read(file).unwrap()).unwrap()
}
fn data(name: &str) -> Value {
    read(&format!("q03-suite-k4/{name}.json"))
}
fn number(x: &Value) -> Rational {
    q(x).unwrap()
}
fn test_field(input: &Value) {
    let origin = read("q03-suite-origine/origine.json");
    for key in ["P", "Q", "m"] {
        assert_eq!(input[key], origin[key]);
    }
    assert_eq!(input["ray"], json!(["1/100", "23/50"]));
}

#[test]
fn barrier_and_indices() {
    if common::data_root("q03-suite-k4").is_none() {
        return;
    }
    let mut a = read("q03-suite-raccord/a0.json");
    assert_eq!(a["problem"]["champ"], read("exclusion-cycles/essais/probleme_q03.json")["champ"]);
    assert_eq!(a["epsilon"], "1/1000000000");
    assert_eq!(a["box"], json!([["-1/10000", "1/10000"]]));
    let r = call("equilibrium_indices", &a).unwrap();
    assert_eq!(r["outcome"], "proved");
    assert_eq!(r["saddles"], 4);
    assert_eq!(r["real"], 5);
    a["centers"][1] = a["centers"][0].clone();
    assert_eq!(call("equilibrium_indices", &a).unwrap()["outcome"], "not_concluded");
    for name in ["barrier0", "barrier1", "half202"] {
        let d = data(name);
        test_field(&d);
        let r = call("polar_barrier", &d).unwrap();
        assert_eq!(r["proved"], true);
        if name == "half202" {
            assert_eq!(r["half_turn"]["radii"], json!(["101/5000", "11/500"]));
            assert_eq!(d["coefficient_radius"], "1/1000000000");
            assert_eq!(d["box"], json!([["-1/1000000", "1/1000000"]]));
            assert!(r["half_turn"]["variation_upper"].as_f64().unwrap() < 3.952);
        }
    }
}

#[test]
#[ignore = "full return cover, requires DYNACERT_DATA"]
fn single_fold_to_outer_segment() {
    for (name, start, end) in
        [("pli", "2/125", "63/500"), ("haut", "63/500", "459/1000"), ("loupe", "75367/2000000", "7537/200000")]
    {
        let input = data(name);
        test_field(&input);
        if name != "loupe" {
            assert_eq!(input["box"], json!([["-1/10000", "1/10000"]]));
        }
        let r = call("return_branch", &input).unwrap();
        assert_eq!(r["proved"], true);
        assert_eq!(r["connected"], true);
        let rows = r["segments"].as_array().unwrap();
        assert!(rows.iter().all(|s| s["proved"] == true));
        assert_eq!(rows.first().unwrap()["segment"][0], start);
        assert_eq!(rows.last().unwrap()["segment"][1], end);
        if name == "haut" {
            assert_eq!(r["stability"], "repelling");
            assert!(rows.last().unwrap()["lambda"][1].as_f64().unwrap() < -1e-6);
        } else {
            assert_eq!(r["criterion"], "one_maximum");
            let critical: Vec<_> = rows.iter().filter(|s| s["positive_curvature"] == true).collect();
            assert_eq!(critical.len(), 1);
            let z = critical[0];
            assert!(z["dxx_at_root"][0].as_f64().unwrap() > 1.5e-15);
            if name == "loupe" {
                assert!(z["lambda"][0].as_f64().unwrap() > 1.96443e-19);
                assert!(z["lambda"][1].as_f64().unwrap() < 1.96446e-19);
            }
        }
    }
}

#[test]
fn scaled_saddle_boxes() {
    if common::data_root("q03-suite-k4").is_none() {
        return;
    }
    let field = read("exclusion-cycles/essais/probleme_q03.json");
    for i in (-10..10).step_by(2) {
        let d = read(&format!("q03-suite-raccord/petit/s{}.json", i));
        assert_eq!(number(&d["box"][0][0]), Rational::from((i, 10_000_000)));
        assert_eq!(number(&d["box"][0][1]), Rational::from((i + 2, 10_000_000)));
        for j in 0..2 {
            let terms = d["problem"]["champ"][j].as_array().unwrap();
            assert_eq!(terms.len(), 9);
            for (p, u) in terms.iter().zip(field["champ"][j].as_array().unwrap()) {
                assert_eq!(p[0], u[0]);
                assert_eq!(p[1], u[1]);
                let deg = p[0][0].as_u64().unwrap() + p[0][1].as_u64().unwrap();
                assert_eq!(number(&p[2]) * Rational::from(1000).pow((deg - 1) as u32), number(&u[2]));
            }
        }
        let r = call("separatrix_loop", &d).unwrap();
        assert_eq!(r["outcome"], "proved");
        assert!(r["x_stable"][1].as_f64().unwrap() < 465.615);
    }
}

#[test]
#[ignore = "outer exclusion chains, requires DYNACERT_DATA"]
fn arc_chain() {
    let field = read("exclusion-cycles/essais/probleme_q03.json");
    for (i, name) in ["chaine", "fin0", "fin1", "fin2", "fin3"].into_iter().enumerate() {
        let mut d = data(name);
        assert_eq!(d["problem"]["champ"], field["champ"]);
        let (a, b, l, h) = if i == 0 { (459000, 465400, -2, 2) } else { (465400, 465615, i as i32 - 3, i as i32 - 2) };
        assert_eq!(number(&d["s"][0][0]), Rational::from((a, 1_000_000)));
        assert_eq!(number(&d["s"][0][1]), Rational::from((b, 1_000_000)));
        assert_eq!(number(&d["q"][0][0]), Rational::from((l, 2_000_000)));
        assert_eq!(number(&d["q"][0][1]), Rational::from((h, 2_000_000)));
        let r = call("section", &d).unwrap();
        assert_eq!(r["outcome"], "proved");
        assert_eq!(r["bound"], 0);
        d["nodes"] = json!([d["s"][0][0]]);
        assert_eq!(call("section", &d).unwrap()["outcome"], "not_concluded");
        d["nodes"] = json!([]);
        assert!(call("section", &d).is_err());
    }
}

#[test]
fn perturbed_saddle_boxes_and_chain_end() {
    if common::data_root("q03-suite-k4").is_none() {
        return;
    }
    let eps = "1/1000000000";
    for i in (-10..10).step_by(2) {
        let mut d = read(&format!("q03-suite-raccord/petit/s{i}.json"));
        d["problem"]["cubic_radii"] = json!([eps, "1/1000000000000", "1/1000000000000000"]);
        assert_eq!(d, data(&format!("robuste/s{i}")));
        let r = call("separatrix_loop", &d).unwrap();
        assert_eq!(r["outcome"], "proved");
        assert!(r["x_stable"][1].as_f64().unwrap() < 465.635);
        assert_eq!(r["cubic_radii"], d["problem"]["cubic_radii"]);
    }
    let mut nominal = data("chaine");
    nominal["problem"]["cubic_radii"] = json!([eps, eps, eps]);
    assert_eq!(data("robuste/chaine"), nominal);
    for i in 0..8 {
        let d = data(&format!("robuste/fin{i}"));
        assert_eq!(d["problem"], nominal["problem"]);
        assert_eq!(d["section"], nominal["section"]);
        assert_eq!(d["s"], json!([["465400/1000000", "465635/1000000"]]));
        assert_eq!(number(&d["q"][0][0]), Rational::from((i - 4, 4_000_000)));
        assert_eq!(number(&d["q"][0][1]), Rational::from((i - 3, 4_000_000)));
        let r = call("section", &d).unwrap();
        assert_eq!(r["outcome"], "proved");
        assert_eq!(r["cubic_radii"], nominal["problem"]["cubic_radii"]);
    }
    nominal["problem"]["cubic_radii"] = json!([eps, eps, "-1"]);
    assert!(call("section", &nominal).is_err());
}

#[test]
fn perturbed_face_coverage() {
    if common::data_root("q03-suite-k4").is_none() {
        return;
    }
    let eps = "1/1000000000";
    let k = data("robuste/k2");
    assert_eq!(k["problem"], data("robuste/chaine")["problem"]);
    assert_eq!(k["problem"]["cubic_radii"], json!([eps, eps, eps]));
    assert_eq!(k["s"], json!([["2/125", "9/20"]]));
    assert_eq!(k["q"], json!([["-1/10000", "1/10000"]]));
    assert_eq!(k["margin"], "1/16");
    for (label, a, b) in [("A", "2/125", "2/25"), ("B", "2/25", "3/10"), ("C", "3/10", "9/20")] {
        for (face, l) in [("moins", "-1/10000"), ("plus", "1/10000")] {
            let d = data(&format!("robuste/{face}-{label}"));
            assert_eq!(d["problem"], k["problem"]);
            assert_eq!(d["section"], k["section"]);
            assert_eq!(d["q"], json!([[l, l]]));
            assert_eq!(d["s"], json!([[a, b]]));
            assert_eq!(d["task"], "monotone_exclusion");
        }
    }
    let before = data("robuste/avant");
    assert_eq!(before["problem"], k["problem"]);
    assert_eq!(before["s"], json!([["450/1000", "459/1000"]]));
    assert_eq!(before["q"], json!([["-1/1000000", "1/1000000"]]));
}

#[test]
#[ignore = "18 independent errors on the inner graph and outer branch"]
fn perturbed_polar_cover() {
    for name in ["graphe", "pente"] {
        let d = data(&format!("robuste/{name}"));
        test_field(&d);
        assert_eq!(d["coefficient_radius"], "1/1000000000");
        assert_eq!(d["box"], json!([["-1/10000", "1/10000"]]));
        let r = call("return_branch", &d).unwrap();
        assert_eq!(r["proved"], true);
        assert_eq!(r["coefficient_radius"], d["coefficient_radius"]);
        let rows = r["segments"].as_array().unwrap();
        let start = &rows.first().unwrap()["segment"][0];
        let end = &rows.last().unwrap()["segment"][1];
        if name == "graphe" {
            assert_eq!(start, "2/125");
            assert_eq!(end, "13/50");
            assert_eq!(r["criterion"], "graph");
            assert_eq!(rows[57]["segment"][1], "31/125");
            for (i, s) in rows.iter().enumerate() {
                if i < 58 {
                    assert!(s["lambda"][0].as_f64().unwrap() > -5e-9);
                    assert!(s["lambda"][1].as_f64().unwrap() < 5e-9);
                }
                assert!(s["lambda"][0].as_f64().unwrap() > -1e-8);
                assert!(s["lambda"][1].as_f64().unwrap() < 1e-8);
            }
        } else {
            assert_eq!(start, "13/50");
            assert_eq!(end, "9/20");
            assert_eq!(r["stability"], "repelling");
            assert!(rows.last().unwrap()["lambda"][1].as_f64().unwrap() < -1e-6);
        }
    }
}

#[test]
fn inner_parameter_cutoff() {
    if common::data_root("q03-suite-k4").is_none() {
        return;
    }
    let d = data("robuste/cible");
    test_field(&d);
    assert_eq!(d["coefficient_radius"], "1/1000000000");
    assert_eq!(d["box"], json!([["-1/200000000", "1/200000000"]]));
    let r = call("return_branch", &d).unwrap();
    assert_eq!(r["proved"], true);
    let rows = r["segments"].as_array().unwrap();
    assert_eq!(rows.first().unwrap()["segment"][0], "31/125");
    assert_eq!(rows.last().unwrap()["segment"][1], "13/50");
}
