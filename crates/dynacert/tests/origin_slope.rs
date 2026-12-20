//! Logarithmic radial slope criterion and exact external q03 witness.
mod common;
use dynacert::api::{call, q};
use rug::Rational;
use serde_json::{json, Value};

fn radial(sign: i32) -> Value {
    json!({"m":1,"radius":"1/10",
        "P":[[[1,0],[0,1]],[[0,1],[-1,0]],[[3,0],[sign,0]],[[1,2],[sign,0]]],
        "Q":[[[0,1],[0,1]],[[1,0],[1,0]],[[0,3],[sign,0]],[[2,1],[sign,0]]]})
}

#[test]
fn slope_for_radial_hopf() {
    for sign in [-1, 1] {
        let r = call("origin_slope", &radial(sign)).unwrap();
        assert_eq!(r["proved"], true);
        assert_eq!(r["slope_sign"], -sign);
        assert_eq!(r["leading_degree"], 4);
        assert_eq!(q(&r["leading"]).unwrap(), 2 * sign);
        assert_eq!(r["stability"], if sign < 0 { "attracting" } else { "repelling" });
    }
    assert_eq!(call("origin_slope", &radial(0)).unwrap()["proved"], false);
    let mut f = radial(1);
    f["radius"] = json!(2);
    assert_eq!(call("origin_slope", &f).unwrap()["proved"], false);
}

#[test]
fn refuse_outside_family() {
    for (i, k) in [(0, 1), (1, 0), (2, 1)] {
        let mut f = radial(1);
        f["P"][i][1][k] = json!(2);
        assert!(call("origin_slope", &f).is_err());
    }
    let mut f = radial(-1);
    f["coefficient_radius"] = json!("1/1000000000");
    assert!(call("origin_slope", &f).is_err());
}

#[test]
fn nominal_origin() {
    let Some(file) = common::data_root("q03-suite-origine/origine.json") else {
        return;
    };
    let read = |path| -> Value { serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap() };
    let input = read(file);
    let pb = read(common::data_root("exclusion-cycles/essais/probleme_q03.json").unwrap());
    assert_eq!(input["radius"], "13/500");
    assert_eq!(input["coefficient_radius"], "0");
    for (axis, name) in ["P", "Q"].iter().enumerate() {
        let terms = pb["champ"][axis].as_array().unwrap();
        assert_eq!(terms.len(), 9);
        let expected = terms
            .iter()
            .map(|t| {
                let coeff = if t[1] == json!([1]) {
                    json!(["0", t[2]])
                } else {
                    assert_eq!(t[1], json!([0]));
                    json!([t[2], "0"])
                };
                json!([t[0], coeff])
            })
            .collect::<Vec<_>>();
        assert_eq!(input[*name], json!(expected));
    }
    let r = call("origin_slope", &input).unwrap();
    assert_eq!(r["proved"], true, "{r}");
    assert_eq!(r["degree"], 40);
    assert_eq!(r["leading_degree"], 6);
    assert_eq!(r["slope_sign"], 1);
    assert_eq!(r["stability"], "attracting");
    assert!(q(&r["leading"]).unwrap() < 0);
    let half = Rational::from((1, 2));
    assert!(q(&r["log_a_upper"]).unwrap() < half);
    assert!(q(&r["log_b_lower"]).unwrap() > half);
}
