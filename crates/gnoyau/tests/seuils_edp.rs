//! Test of `seuils_edp` on odd KS ν = 3/4 (THEORIE-DC-EDP §8.1): entering tail, frozen certificate m = 2,
//! lifted to m = 3, 4 (nesting lemma).
use gnoyau::seuils_edp::*;

fn cas() -> (ChampQuad, Queue) {
    let lam = (1..=1000)
        .map(|k| {
            let k = k as f64;
            k * k * (1.0 - 0.75 * k * k)
        })
        .collect();
    (
        ChampQuad { lam, alpha: -1.0, beta: 2.0 },
        Queue { boite: vec![(0.125, 0.5), (-0.1875, 0.0625)], c: 1.0 / 64.0, r: 0.25 },
    )
}

#[test]
fn queue_entrante_ks() {
    let (ch, q) = cas();
    let m = queue_entrante(&ch, &q, 400, &Regles::defaut());
    assert!(m > 0.28, "marge {m}");
}

#[test]
fn certificat_gele_et_releve() {
    let (ch, q) = cas();
    let v: serde_json::Value = serde_json::from_str(include_str!("donnees/seuils_edp_ks_m2.json")).unwrap();
    let eps = v["minorant"].as_f64().unwrap();
    let ex: Vec<Vec<usize>> = serde_json::from_value(v["exposants"].clone()).unwrap();
    let c: Vec<f64> = serde_json::from_value(v["coef"].clone()).unwrap();
    assert_eq!(ex, exposants(2, 3));
    let r = Regles::defaut();
    assert!(juge(&ch, &q, 2, &ex, &c, eps, &r).ok, "m = 2");
    // above the floating-point ceiling 0.02873, the judge must not conclude (a blurred Dirac exists near a₁ = 1/8)
    assert!(!juge(&ch, &q, 2, &ex, &c, 0.0290, &r).ok);
    let (mut exo, mut co) = (ex, c);
    for m in 3..=4 {
        let exn = exposants(m, 3);
        let cn = relever(&exo, &co, &exn);
        assert!(juge(&ch, &q, m, &exn, &cn, eps, &r).ok, "relevé m = {m}");
        exo = exn;
        co = cn;
    }
}
