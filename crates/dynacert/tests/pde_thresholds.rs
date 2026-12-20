//! Test of `pde_thresholds` on odd KS ν = 3/4 (THEORIE-DC-EDP §8.1): entering tail, frozen certificate m = 2,
//! lifted to m = 3, 4 (nesting lemma).
use dynacert::pde_thresholds::*;

fn case() -> (FieldQuad, Queue) {
    let lam = (1..=1000)
        .map(|k| {
            let k = k as f64;
            k * k * (1.0 - 0.75 * k * k)
        })
        .collect();
    (
        FieldQuad { lam, alpha: -1.0, beta: 2.0 },
        Queue { box_: vec![(0.125, 0.5), (-0.1875, 0.0625)], c: 1.0 / 64.0, r: 0.25 },
    )
}

#[test]
fn ks_entering_tail() {
    let (ch, q) = case();
    let m = entering_tail(&ch, &q, 400, &Rules::standard());
    assert!(m > 0.28, "margin {m}");
}

#[test]
fn frozen_and_lifted_certificate() {
    let (ch, q) = case();
    let v: serde_json::Value = serde_json::from_str(include_str!("data/seuils_edp_ks_m2.json")).unwrap();
    let eps = v["lower_bound"].as_f64().unwrap();
    let ex: Vec<Vec<usize>> = serde_json::from_value(v["exponents"].clone()).unwrap();
    let c: Vec<f64> = serde_json::from_value(v["coef"].clone()).unwrap();
    assert_eq!(ex, exponents(2, 3));
    let r = Rules::standard();
    assert!(judge(&ch, &q, 2, &ex, &c, eps, &r).ok, "m = 2");
    // above the floating-point ceiling 0.02873, the judge must not conclude (a blurred Dirac exists near a₁ = 1/8)
    assert!(!judge(&ch, &q, 2, &ex, &c, 0.0290, &r).ok);
    let (mut exo, mut co) = (ex, c);
    for m in 3..=4 {
        let exn = exponents(m, 3);
        let cn = lift(&exo, &co, &exn);
        assert!(judge(&ch, &q, m, &exn, &cn, eps, &r).ok, "lifted m = {m}");
        exo = exn;
        co = cn;
    }
}
