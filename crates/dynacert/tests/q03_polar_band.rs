//! Single-box RP-Phi check for the nominal field. The geometric transfer
//! between the polar turn and the section is proved in q03-controle-20dec/RACCORD.md.
mod common;
use dynacert::arith::{Iv, Num};
use dynacert::flow::Return;
use rug::Rational;
use serde_json::{json, Value};

#[test]
#[ignore = "direct and API polar integrations, requires DYNACERT_DATA"]
fn q03_polar_band() {
    let dir = common::data_root("q03-controle-20dec").expect("set DYNACERT_DATA to the research data directory");
    let read = |file: &str| -> Value { serde_json::from_slice(&std::fs::read(dir.join(file)).unwrap()).unwrap() };
    let section = read("k2-commun.json");
    let input = read("k4-court.json");
    assert_eq!(section["s"], json!([["3/10", "301/1000"]]));
    assert_eq!(section["q"], json!([["-1/10000", "1/10000"]]));
    assert_eq!(section["margin"], "3/2");
    assert_eq!(
        section["section"],
        json!({"p0":["0","0"],"a":["0","1"],"chart":[["1"],["0"]],"piece":[["1/100","23/50"]]})
    );
    let proof = dynacert::api::call("section", &section).unwrap();
    assert_eq!(proof["outcome"], "proved");
    assert_eq!(proof["sign"], 1);
    assert_eq!(proof["margin"], "3/2");
    assert_eq!(input["segments"], json!([["3/10", "30001/100000"]]));
    assert_eq!(input["alpha"], section["margin"]);
    assert_eq!(input["box"], section["q"]);
    assert_eq!(input["lambda0"], "0");
    let q = |v: &Value| v.as_str().unwrap().parse::<Rational>().unwrap();
    let a = Iv::from_q(&q(&input["segments"][0][0])).lo;
    let b = Iv::from_q(&q(&input["segments"][0][1])).hi;
    for lower in [0, -16] {
        let terms = |key: &str, component: usize| {
            let field = section["problem"]["champ"][component].as_array().unwrap();
            let polar = input[key].as_array().unwrap();
            assert_eq!(field.len(), polar.len());
            polar
                .iter()
                .zip(field)
                .map(|(t, u)| {
                    assert_eq!(t[0], u[0]);
                    let i = t[0][0].as_u64().unwrap() as usize;
                    let j = t[0][1].as_u64().unwrap() as usize;
                    let coefficient = if t[1][1] == "1" {
                        assert_eq!(q(&t[1][0]), 0);
                        assert_eq!(u[1], json!([1]));
                        assert_eq!(q(&u[2]), 1);
                        Iv { lo: Iv::from_q(&Rational::from((lower, 1_000_000_000))).lo, hi: 0.0 }
                    } else {
                        assert_eq!(q(&t[1][1]), 0);
                        assert_eq!(u[1], json!([0]));
                        assert_eq!(q(&u[2]), q(&t[1][0]));
                        Iv::from_q(&q(&t[1][0]))
                    };
                    ((i, j), coefficient)
                })
                .collect::<Vec<_>>()
        };
        let polar = Return::new_one(&terms("P", 0), &terms("Q", 1)).unwrap();
        let (d, dx) = polar.taylor2(a, b).expect("polar integration failed");
        println!("lower={lower}e-9 x=[{a},{b}] d={d:?} dx={dx:?}");
        if lower == 0 {
            assert!(d.lo > 0.0);
            assert!(d.hi < Iv::from_q(&Rational::from((24, 1_000_000_000))).lo);
        } else {
            assert!(dx.lo > 0.0);
        }
    }
    let report = dynacert::api::call("return_folds", &input).unwrap();
    let segment = &report["segments"][0];
    assert_eq!(segment["no_fold"], true);
    assert_eq!(segment["pieces"], 1);
    assert_eq!(segment["unresolved"], json!([]));
    let enclosure = &segment["whole_segment"];
    assert!(enclosure["displacement"][0].as_f64().unwrap() > 0.0);
    assert!(enclosure["spatial_derivative"][0].as_f64().unwrap() > 0.0);
    let lower = q(&enclosure["band"][0]);
    let mag = Rational::from_f64(enclosure["displacement"][1].as_f64().unwrap()).unwrap();
    assert_eq!(lower.clone() * q(&input["alpha"]), -mag);
    assert!(lower > Rational::from((-16, 1_000_000_000)) && lower < 0);
    assert_eq!(q(&enclosure["band"][1]), 0);
}
