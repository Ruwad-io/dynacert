mod common;
use dynacert::api::{call, q};
use serde_json::{json, Value};

#[test]
fn twenty_directions_and_transverse_w_derivative() {
    let mut v = vec![[0, 0]; 20];
    v[13] = [-1, -1];
    v[16] = [1, 1];
    let mut d = json!({"speeds":[1,2,2,"3/5","12/5","3/2"],"direction_box":v});
    let r = call("polycycle_identity", &d).unwrap();
    assert_eq!(r["finite_cyclicity"], true);
    // Vary W, fixing U,V. d log Pi = -1/W-1/Z.
    assert_eq!(r["directional_derivative"], json!(["-4/3", "-4/3"]));
    assert_eq!(r["cone_upper"], 12);
    assert_eq!(r["lower"], 6);
    assert!(r.get("upper").is_none());
    let gradient = r["log_product_gradient"].as_array().unwrap();
    assert_eq!(gradient.len(), 20);
    // Translation of x by a constant gives the derivative of the field
    // in x and preserves every eigenvalue, including at the moved corners.
    // d_x P = 1 - 3 x^2 - 3y + 6xy, d_x Q = 3y - 3y^2.
    let mut sum = rug::Rational::new();
    for (i, k) in [(0, 1), (5, -3), (1, -3), (4, 6), (11, 3), (13, -3)] {
        sum += q(&gradient[i]).unwrap() * k;
    }
    assert_eq!(sum, 0);
    d["direction_box"] = json!(vec![[-1, 1]; 20]);
    let s = call("polycycle_identity", &d).unwrap();
    assert_eq!(s["cone_proved"], false);
    assert!(s.get("cone_upper").is_none());
    d["direction_box"] = json!([[0, 1]]);
    assert!(call("polycycle_identity", &d).is_err());
}
#[test]
fn no_extension_to_proper_resonance_or_nonidentity() {
    for s in [json!([1, 1, 1, 1, 1, 1]), json!([1, 2, 2, "8/5", 4, "224/65"]), json!([1, 4, 2, 2, 4, 4])] {
        let v = call("polycycle_identity", &json!({"speeds":s})).unwrap();
        assert_eq!(v["proved"], false);
        assert!(v.get("finite_cyclicity").is_none());
    }
}
#[test]
fn relative_rolle_requires_strict_margin() {
    let mut d = json!({"order":2,"decay":1,"rate_bound":0,"left":"1/4","right":0});
    let r = call("dulac_rolle", &d).unwrap();
    assert_eq!(r["proved"], false);
    assert_eq!(r["gap"], "0");
    assert_eq!(r["subdivisions"], 0);
    d["left"] = json!("1/6");
    assert_eq!(call("dulac_rolle", &d).unwrap()["zeros_upper_with_multiplicity"], 1);
    d["right"] = json!("1/24");
    assert_eq!(call("dulac_rolle", &d).unwrap()["zeros_upper_with_multiplicity"], 2);
    d["decay"] = json!(0);
    assert!(call("dulac_rolle", &d).is_err());
}
#[test]
fn replay_jets_and_domains() {
    for (method, names) in [
        ("polycycle_identity", "separable integrable transverse tangent partiel derive"),
        ("dulac_rolle", "limite double extremites collision"),
    ] {
        for n in names.split_whitespace() {
            let Some(input) = common::data_root(&format!("h3-identite-complete/{n}.json")) else { return };
            let read = |path| serde_json::from_slice::<Value>(&std::fs::read(path).unwrap()).unwrap();
            let expected = read(common::data_root(&format!("h3-identite-complete/rust/{n}.json")).unwrap());
            let actual = call(method, &read(input)).unwrap();
            assert_eq!(actual, expected);
            assert_eq!(actual["proved"], !matches!(n, "partiel" | "derive" | "limite"));
        }
    }
}
