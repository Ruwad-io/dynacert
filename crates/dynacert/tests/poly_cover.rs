//! Tests of the "poly_cover" command (certified topological chaos of polynomial maps over a parameter box).
//! Example: gradient descent with a large step α on one hidden neuron with quadratic activation, two data points
//! (unit inputs with ⟨x₁, x₂⟩ = c, targets y₁, y₂), in the coordinates p_i = ⟨v, x_i⟩ (THEORIE-GD §6 bis):
//!     p₁′ = p₁ − α[(p₁² − y₁)p₁ + c(p₂² − y₂)p₂],   p₂′ = p₂ − α[c(p₁² − y₁)p₁ + (p₂² − y₂)p₂].
use serde_json::{json, Value};

/// Parameters in the order (α, c, y₁, y₂); exponents over (p₁, p₂, α, c, y₁, y₂).
fn gd_one_neuron(alpha: Value, c: Value, y1: Value, y2: Value) -> Value {
    json!({"dim": 2, "params": [alpha, c, y1, y2], "components": [
        [[[1,0,0,0,0,0], 1], [[3,0,1,0,0,0], -1], [[1,0,1,0,1,0], 1], [[0,3,1,1,0,0], -1], [[0,1,1,1,0,1], 1]],
        [[[0,1,0,0,0,0], 1], [[3,0,1,1,0,0], -1], [[1,0,1,1,1,0], 1], [[0,3,1,0,0,0], -1], [[0,1,1,0,0,1], 1]]]})
}

#[test]
fn one_neuron_gd_point_step_proved() {
    let f = gd_one_neuron(json!("19/20"), json!("1/3"), json!(1), json!("3/2"));
    let r = dynacert::api::call("poly_cover", &json!({"task": "search", "family": f})).unwrap();
    assert_eq!(r["proved"], true, "{r}");
    assert!(r["entropy_lower_bound"].as_f64().unwrap() > 0.0);
    let b = &r["boxes"][0];
    let v = dynacert::api::call(
        "poly_cover",
        &json!({"task": "verify", "family": f, "charts": b["charts"], "edges": b["edges"]}),
    )
    .unwrap();
    assert_eq!(v["proved"], true, "{v}");
}

/// A step interval of positive length: every α in [1, 401/400] at c = 1/3 (theorem C′ covers
/// [1, 6/5] × [3/10, 37/100] with `split_depth` 10, which takes minutes).
#[test]
fn one_neuron_gd_step_interval_proved() {
    let f = gd_one_neuron(json!(["1", "401/400"]), json!("1/3"), json!(1), json!("3/2"));
    let r = dynacert::api::call("poly_cover", &json!({"task": "search", "split_depth": 2, "family": f})).unwrap();
    assert_eq!(r["proved"], true, "{r}");
    assert!(r["entropy_lower_bound"].as_f64().unwrap() > 0.2);
}

/// Chaos anchored at a global minimum (THEORIE-GD §6 quater): at α = 17/20 the minimizers are saddles and a
/// transverse homoclinic orbit gives h_top > 0.
#[test]
fn one_neuron_gd_homoclinic_to_minimum() {
    let f = gd_one_neuron(json!("17/20"), json!("1/3"), json!(1), json!("3/2"));
    let r = dynacert::api::call("poly_cover", &json!({"task": "search", "family": f})).unwrap();
    assert_eq!(r["proved"], true, "{r}");
    let b = &r["boxes"][0];
    assert_eq!(b["search"]["kind"], "homoclinic");
    let m = &b["search"]["fixed_point"];
    assert!(
        (m[0].as_f64().unwrap().abs() - 1.0).abs() < 1e-9
            && (m[1].as_f64().unwrap().abs() - 1.5f64.sqrt()).abs() < 1e-9
    );
    assert!(r["entropy_lower_bound"].as_f64().unwrap() > 0.2);
}

/// Period doubling: an attracting orbit of prime period 4 at α = 29/40 (Krawczyk by multiple shooting).
#[test]
fn one_neuron_gd_period_four() {
    let f = gd_one_neuron(json!("29/40"), json!("1/3"), json!(1), json!("3/2"));
    let r = dynacert::api::call("poly_cover", &json!({"task": "periodic", "period": 4, "family": f})).unwrap();
    assert_eq!(r["proved"], true, "{r}");
    assert_eq!(r["attracting_proved"], true, "{r}");
    let r = dynacert::api::call("poly_cover", &json!({"task": "periodic", "period": 0, "family": f}));
    assert!(r.is_err());
}

/// Width m ≥ 2 (THEORIE-GD theorem P′): the exact 3D map of proposition Q in (e₁, e₂, b), parameters (α, c, y₁, y₂),
/// exponents over (e₁, e₂, b, α, c, y₁, y₂). At 70° (c = 171/500) and α = 21/25 an attracting orbit of prime
/// period 4; the eigenbasis norm does not prove attraction here, the Lyapunov matrix does.
#[test]
fn quadratic_network_any_width_period_four() {
    let f = json!({"dim": 3, "params": ["21/25", "171/500", 1, "3/2"], "components": [
        [[[3, 0, 0, 2, 0, 0, 0], 1], [[2, 0, 0, 2, 0, 1, 0], 1], [[2, 0, 0, 1, 0, 0, 0], -2], [[1, 1, 1, 2, 1, 0, 0], 2], [[1, 0, 0, 1, 0, 1, 0], -2], [[1, 0, 0, 0, 0, 0, 0], 1], [[0, 3, 0, 2, 2, 0, 0], 1], [[0, 2, 0, 2, 2, 0, 1], 1], [[0, 1, 1, 1, 1, 0, 0], -2]],
        [[[3, 0, 0, 2, 2, 0, 0], 1], [[2, 0, 0, 2, 2, 1, 0], 1], [[1, 1, 1, 2, 1, 0, 0], 2], [[1, 0, 1, 1, 1, 0, 0], -2], [[0, 3, 0, 2, 0, 0, 0], 1], [[0, 2, 0, 2, 0, 0, 1], 1], [[0, 2, 0, 1, 0, 0, 0], -2], [[0, 1, 0, 1, 0, 0, 1], -2], [[0, 1, 0, 0, 0, 0, 0], 1]],
        [[[3, 0, 0, 2, 1, 0, 0], 1], [[2, 0, 0, 2, 1, 1, 0], 1], [[2, 0, 0, 1, 1, 0, 0], -1], [[1, 1, 1, 2, 2, 0, 0], 1], [[1, 1, 1, 2, 0, 0, 0], 1], [[1, 0, 1, 1, 0, 0, 0], -1], [[1, 0, 0, 1, 1, 1, 0], -1], [[0, 3, 0, 2, 1, 0, 0], 1], [[0, 2, 0, 2, 1, 0, 1], 1], [[0, 2, 0, 1, 1, 0, 0], -1], [[0, 1, 1, 1, 0, 0, 0], -1], [[0, 1, 0, 1, 1, 0, 1], -1], [[0, 0, 1, 0, 0, 0, 0], 1]]]});
    let r = dynacert::api::call("poly_cover", &json!({"task": "periodic", "period": 4, "family": f})).unwrap();
    assert_eq!(r["proved"], true, "{r}");
    assert_eq!(r["attracting_proved"], true, "{r}");
}

#[test]
fn refused_inputs() {
    let mut f = gd_one_neuron(json!("19/20"), json!("1/3"), json!(1), json!("3/2"));
    f["components"][0][0][0] = json!([1, 0]);
    assert!(dynacert::api::call("poly_cover", &json!({"task": "search", "family": f})).is_err());
    let f = gd_one_neuron(json!(["1", "1/2"]), json!("1/3"), json!(1), json!("3/2"));
    assert!(dynacert::api::call("poly_cover", &json!({"task": "search", "family": f})).is_err());
    // An exponent of 2^32 is refused, not reduced modulo 2^32.
    let mut f = gd_one_neuron(json!("19/20"), json!("1/3"), json!(1), json!("3/2"));
    f["components"][0][1][0][2] = json!(4294967296u64);
    assert!(dynacert::api::call("poly_cover", &json!({"task": "search", "family": f})).is_err());
}

/// At λ = −1 the map is an involution. Its fixed point exists, but cannot attract.
#[test]
fn periodic_attraction_is_uniform_in_the_parameter() {
    for (lower, attracts) in [("-1", false), ("-3/4", true)] {
        let f = json!({"dim":1, "params":[[lower,"-1/2"]], "components":[[[[1,1],1]]]});
        let r = dynacert::api::call("poly_cover", &json!({"task":"periodic", "period":1, "family":f})).unwrap();
        assert_eq!(r["proved"], true, "{r}");
        assert_eq!(r["attracting_proved"], attracts, "{r}");
        assert_eq!(r["boxes"][0]["attracting_proved"], attracts, "{r}");
        assert!(r["boxes"][0]["krawczyk_ratio"].as_f64().unwrap() < 1.0);
    }
}

#[test]
fn malformed_periodic_requests_are_refused() {
    let request = json!({"task":"periodic", "period":1, "family":{"dim":1,"components":[[[[1],1]]]}});
    let mut invalid = request.clone();
    for depth in [json!(-1), json!("1"), json!(u64::MAX)] {
        invalid["split_depth"] = depth;
        assert!(dynacert::api::call("poly_cover", &invalid).is_err());
    }
    for family in [
        json!({"dim":1,"params":"bad","components":[[[[1],1]]]}),
        json!({"dim":1,"components":[[[[1],1,2]]]}),
        json!({"dim":1,"components":[[[[2147483648u64],1]]]}),
        json!({"dim":1,"components":[[[[1],"9".repeat(400)]]]}),
        json!({"dim":20,"components":vec![json!([]);20]}),
    ] {
        let mut invalid = request.clone();
        invalid["family"] = family;
        assert!(dynacert::api::call("poly_cover", &invalid).is_err());
    }
}

/// F(x;λ) = 4 x² − 4 covers both tilted intervals in each parameter fibre.
#[test]
fn lifted_cover_checks_all_parameter_rows() {
    let request = json!({"task":"verify",
        "family":{"dim":1,"params":[[-1,1]],"components":[[[[2,0],4],[[0,0],-4]]]},
        "edges":[[0,0],[0,1],[1,0],[1,1]],
        "charts":[{"c":[-1,0],"m":[["1/2","1/16"],[0,1]],"u":1,"fibre":1},
                  {"c":[1,0],"m":[["1/2","1/16"],[0,1]],"u":1,"fibre":1}]});
    let verify = |d: &Value| dynacert::api::call("poly_cover", d);
    let r = verify(&request).unwrap();
    assert_eq!(r["proved"], true, "{r}");
    assert!(r["report"]["entropy_lower_bound"].as_f64().unwrap() > 0.69);
    for matrix in [
        json!([["1/2", 0], [1, 1]]),
        json!([["1/2", 0], [0, "1/2"]]),
        json!([["1/2", 0], [0, -1]]),
        json!([[0, 1], [0, 1]]),
        json!([["1/2", 0], [1]]),
    ] {
        let mut d = request.clone();
        d["charts"][1]["m"] = matrix;
        assert!(verify(&d).is_err());
    }
    for (field, value) in [("u", json!(2)), ("fibre", json!(0)), ("c", json!([1, 1]))] {
        let mut d = request.clone();
        d["charts"][1][field] = value;
        assert!(verify(&d).is_err());
    }
    let mut d = request;
    d["family"]["params"] = json!([0]);
    assert!(verify(&d).is_err());
    d["charts"] = json!([]);
    d["edges"] = json!([]);
    assert!(verify(&d).is_err());
}
