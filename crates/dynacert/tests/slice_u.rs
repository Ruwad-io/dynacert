//! slice_u (u exit directions): known cases (toy certificate u = 2).
mod common;
use dynacert::slice::{verify, Slice};
use dynacert::slice_u::{all_proved, verify_round, verify_u};
use dynacert::Issue;
use rug::Rational;

fn toy(k: usize) -> Vec<Slice> {
    let Some(path) = common::data_root("instables-multiples/certificat_jouet_p64.json") else { return vec![] };
    let d = dynacert::legacy::normalize(&serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap());
    let ch = dynacert::input::field(&d, 4).unwrap();
    d["slices"].as_array().unwrap()[..k].iter().map(|t| dynacert::input::slice(t, 4, &ch).unwrap()).collect()
}

#[test]
fn u2_proves_the_toy() {
    for tr in toy(3) {
        assert!(all_proved(&verify_u(&tr, 2, 8, 2)));
    }
}

#[test]
fn u1_equals_slice_verify_and_refuses_the_toy() {
    for tr in toy(2) {
        let a = verify_u(&tr, 1, 8, 2);
        let b = verify(&tr, 8, 2);
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter().zip(&b) {
            assert_eq!(x.name, y.name);
            assert_eq!(x.outcome == Issue::Proved, y.outcome == Issue::Proved);
        }
        let failures: Vec<_> = a.iter().filter(|x| x.outcome != Issue::Proved).map(|x| x.name.clone()).collect();
        assert_eq!(failures, vec!["S2+".to_string(), "S2-".to_string()]);
    }
}

#[test]
fn round_without_multiplier_fails_at_center() {
    // σ = 0: FU equals 0 at z_U = 0, so the strict test must fail (S-procedure: σ > 0 required).
    let v = toy(1);
    let Some(tr) = v.first() else { return };
    let r = verify_round(tr, 2, &Rational::new(), &Rational::new(), 6, 2);
    let fu = r.iter().find(|x| x.name == "FU").unwrap();
    assert!(matches!(fu.outcome, Issue::False { .. }));
}
