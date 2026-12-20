//! External certificate for the 18-parameter cubic Rolle wall.
mod common;
use rug::Rational;
use serde_json::{json, Value};

fn read(name: &str) -> Value {
    let path = common::data_root(name).expect("set DYNACERT_DATA for the external wall test");
    serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
}

fn check_input() -> Value {
    let input = read("q03-suite-c2/mur.json");
    let field = read("exclusion-cycles/essais/probleme_q03.json");
    assert_eq!(input["m"], 18);
    assert_eq!(input["lambda"], json!(["-1/1000000", "1/1000000"]));
    assert_eq!(input["half"], json!(vec!["1/1000000000"; 18]));
    assert_eq!(input["center"], json!(vec!["0"; 18]));
    assert_eq!(input["rho"], "21/1000");
    assert_eq!(input["Rc"], "1/10");
    assert_eq!(input["k"], 6);
    assert_eq!(input["N"], 27);
    assert_eq!(input["Nl"], 3);
    assert_eq!(input["Nq"], 1);
    assert_eq!(input["depth"], 0);
    assert_eq!(input["exact_depth"], 0);
    assert!(input.get("fn").is_none());
    let mut index = 0;
    for (component, key) in ["P", "Q"].iter().enumerate() {
        let terms = field["champ"][component].as_array().unwrap();
        assert_eq!(terms.len(), 9);
        let mut expected = Vec::new();
        for degree in 1..=3 {
            for j in 0..=degree {
                let i = degree - j;
                let term = terms.iter().find(|t| t[0] == json!([i, j])).unwrap();
                let mut exponents = [0; 18];
                exponents[index] = 1;
                index += 1;
                let mut coefficients = vec![json!([exponents, "1"])];
                if degree == 1 {
                    // The solver supplies the unit rotation and the lambda diagonal.
                    let (power, coeff) = if j == component {
                        (1, "1")
                    } else if j == 1 {
                        (0, "-1")
                    } else {
                        (0, "1")
                    };
                    assert_eq!(term[1], json!([power]));
                    assert_eq!(term[2], coeff);
                } else {
                    assert_eq!(term[1], json!([0]));
                    coefficients.push(json!([vec![0; 18], term[2]]));
                }
                expected.push(json!([i, j, coefficients]));
            }
        }
        assert_eq!(input[*key], json!(expected));
    }
    assert_eq!(index, 18);
    input
}

#[test]
fn full_independent_cubic_box() {
    if common::data_root("q03-suite-c2/mur.json").is_some() {
        check_input();
    }
}

#[test]
#[ignore = "full expansion with 18 perturbations, requires DYNACERT_DATA"]
fn certify_order_thirteen() {
    let r = dynacert::api::call("degenerate", &check_input()).unwrap();
    assert_eq!(r["ok"], true, "{r}");
    assert_eq!(r["sign"], 1);
    assert_eq!(r["cells"], 1);
    assert!(r["eps_margin"].as_f64().unwrap() > 0.0);
    assert!(r["wall_norm_lower"]["q"].as_str().unwrap().parse::<Rational>().unwrap() > 0);
}
