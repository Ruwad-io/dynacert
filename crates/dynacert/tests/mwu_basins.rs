mod common;
use dynacert::api::{call, q};
use rug::{ops::Pow, Rational as Q};
use serde_json::{json, Value};

fn game() -> Value {
    json!({"game":{"kind":"cost","strategies":[2,2],"steps":[40,34],
    "payoffs":[["1/2","1/4","7/20","7/10"],["1/2","7/20","1/4","7/10"]]}})
}

#[test]
fn strict_costs_and_coordination() {
    let mut d = game();
    let r = call("mwu_basins", &d).unwrap();
    assert_eq!(r["exceptional_graph"], "increasing");
    assert_eq!(
        r["opposite_action_gaps"],
        json!([["3/20", "3/20"], ["9/20", "9/20"], ["3/20", "3/20"], ["9/20", "9/20"]])
    );
    d["game"]["kind"] = json!("payoff");
    let r = call("mwu_basins", &d).unwrap();
    assert_eq!(r["exceptional_graph"], "decreasing");
    assert_eq!(r["possible_limits"], json!([[0, 0], [1, 1]]));
}

#[test]
fn asymmetric_payoffs_detect_wrong_stride() {
    let mut d = game();
    d["game"]["payoffs"] = json!([[5, 0, 3, 2], [5, 4, 0, 3]]);
    assert_eq!(call("mwu_basins", &d).unwrap()["proved"], true);
    d["game"]["payoffs"][1][1] = json!([3, 5]);
    assert_eq!(call("mwu_basins", &d).unwrap()["outcome"], "not_concluded");
    d["game"]["payoffs"][1] = json!([5, 6, 0, 3]);
    assert_eq!(call("mwu_basins", &d).unwrap()["proved"], false);
}

#[test]
fn invalid_model_is_rejected() {
    for (field, val) in [
        ("steps", json!([0, 1])),
        ("population", json!(true)),
        ("population", json!("false")),
        ("strategies", json!([])),
        ("kind", json!(4)),
        ("payoffs", json!([])),
    ] {
        let mut d = game();
        d["game"][field] = val;
        assert!(call("mwu_basins", &d).is_err());
    }
}

fn cosh_partial(w: &Q) -> (Q, Q) {
    let mut term = Q::from(1);
    let mut sum = term.clone();
    for j in 1..=5 {
        term *= w;
        term *= w;
        term /= 2 * j * (2 * j - 1);
        if j < 5 {
            sum += &term;
        }
    }
    let tail = term / (Q::from(1) - w.clone().pow(2u32) / 132u32);
    (sum.clone(), sum + tail)
}

#[test]
fn exact_growth_weights() {
    for (i, (x, num, b)) in [(155, 21, 8), (171, 18, -7), (40, 42, 78), (560, 9, -77)].into_iter().enumerate() {
        let (lo, hi) = cosh_partial(&Q::from((x, 100)));
        let lower = if i < 3 { Q::from(22) / (2 * hi + 2) - 1 } else { Q::from(1) - Q::from(23) / (2 * lo + 2) };
        let factor = Q::from((num, 10));
        assert!(lower > factor);
        assert!(factor >= Q::from((48, 25)) * Q::from((101, 100)).pow(b));
    }
    let x = Q::from((1381, 1000));
    assert!(x.clone().pow(3u32) * (x.clone() - 1) > 1);
    assert!(x.pow(2u32) < Q::from((48, 25)));
}

#[test]
fn ten_parameter_box_with_cover_and_exact_weights() {
    let Some(path) = common::data_root("chaos-apprentissage/certificats/C2bis_pave_plein_R10.json") else { return };
    let mut d: Value = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
    d["task"] = json!("verify");
    let r = call("mwu_basins", &d).unwrap();
    assert_eq!(r["exceptional_graph"], "increasing");
    for i in 0..2 {
        let scale = if i == 0 { Q::from((12, 13)) } else { Q::from((13, 12)) };
        for j in 0..2 {
            let gaps = &r["opposite_action_gaps"];
            let v = scale.clone()
                * q(&d["game"]["steps"][i][j]).unwrap()
                * (q(&gaps[2 * i][j]).unwrap() + q(&gaps[2 * i + 1][j]).unwrap());
            assert!(v > 22 && v < 23);
        }
    }
    let cover = call("learning_cover", &d).unwrap();
    assert_eq!(cover["proved"], true);
    assert_eq!(cover["period"], 1);
    assert_eq!(d["edges"], json!([[0, 0], [0, 1], [1, 2], [2, 3], [3, 0]]));
    for (i, w) in [155, 171, 40, 560].into_iter().enumerate() {
        let chart = &d["charts"][i];
        assert_eq!(chart["u"], 2);
        for j in 0..2 {
            let c = q(&chart["c"][j]).unwrap();
            let radius = q(&chart["m"][j][0]).unwrap().abs() + q(&chart["m"][j][1]).unwrap().abs();
            let bound = Q::from((w, 100));
            if i == 3 {
                assert!(c + radius < -bound);
            } else {
                assert!(c.abs() + radius < bound);
            }
        }
    }
}

#[test]
fn game_family_tiles_parameter_interval() {
    let Some(path) = common::data_root("chaos-apprentissage/certificats/C2_pave_eps2_32_36.json") else { return };
    let d: Value = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
    let mut game = game()["game"].clone();
    game["steps"] = json!(["40", ["32", "36"]]);
    assert_eq!(d["game"], game);
    assert_eq!(call("mwu_basins", &d).unwrap()["exceptional_graph"], "increasing");
    let mut spans = Vec::new();
    for mut item in d["certificates"].as_array().unwrap().iter().cloned() {
        let span = &item["game"]["steps"][1];
        assert_eq!(span.as_array().unwrap().len(), 2);
        game["steps"][1] = span.clone();
        assert_eq!(item["game"], game);
        spans.push((q(&span[0]).unwrap(), q(&span[1]).unwrap()));
        assert_eq!(item["edges"], json!([[0, 0], [0, 1], [1, 2], [2, 3], [3, 0]]));
        item["task"] = json!("verify");
        let cover = call("learning_cover", &item).unwrap();
        assert_eq!(cover["proved"], true);
        assert_eq!(cover["period"], 1);
    }
    assert_eq!(spans.len(), 35);
    spans.sort();
    let mut end = Q::from(32);
    for (a, b) in spans {
        assert_eq!(a, end);
        assert!(b > a);
        end = b;
    }
    assert_eq!(end, 36);
}
