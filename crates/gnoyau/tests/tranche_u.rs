//! tranche_u (u directions de sortie) : cas connus du fil instables-multiples (certificat jouet u = 2, §1033).
mod commun;
use gnoyau::tranche::{verifier, Tranche};
use gnoyau::tranche_u::{tout_prouve, verifier_rond, verifier_u};
use gnoyau::Issue;
use rug::Rational;

fn jouet(k: usize) -> Vec<Tranche> {
    let Some(chemin) = commun::pistes("instables-multiples/certificat_jouet_p64.json") else { return vec![] };
    let d: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(chemin).unwrap()).unwrap();
    let ch = gnoyau::entree::champ(&d, 4).unwrap();
    d["tranches"].as_array().unwrap()[..k].iter().map(|t| gnoyau::entree::tranche(t, 4, &ch).unwrap()).collect()
}

#[test]
fn u2_prouve_le_jouet() {
    for tr in jouet(3) {
        assert!(tout_prouve(&verifier_u(&tr, 2, 8, 2)));
    }
}

#[test]
fn u1_egale_tranche_verifier_et_refuse_le_jouet() {
    for tr in jouet(2) {
        let a = verifier_u(&tr, 1, 8, 2);
        let b = verifier(&tr, 8, 2);
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter().zip(&b) {
            assert_eq!(x.nom, y.nom);
            assert_eq!(x.issue == Issue::Prouve, y.issue == Issue::Prouve);
        }
        let echecs: Vec<_> = a.iter().filter(|x| x.issue != Issue::Prouve).map(|x| x.nom.clone()).collect();
        assert_eq!(echecs, vec!["S2+".to_string(), "S2-".to_string()]);
    }
}

#[test]
fn rond_sans_multiplicateur_echoue_au_centre() {
    // σ = 0 : FU vaut 0 en z_U = 0, donc le test strict doit échouer (S-procédure : σ > 0 nécessaire).
    let v = jouet(1);
    let Some(tr) = v.first() else { return };
    let r = verifier_rond(tr, 2, &Rational::new(), &Rational::new(), 6, 2);
    let fu = r.iter().find(|x| x.nom == "FU").unwrap();
    assert!(matches!(fu.issue, Issue::Faux { .. }));
}
