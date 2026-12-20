//! Cônes sur un graphe de cubes en dimension 2 (pistes/quasi-prouves/THEOREME-HENON-CONES.md, fil « quasi-prouvés »).
//!
//! Pour une arête v → w d'un graphe de cubes d'une application F du plan, h = c_w⁻¹ ∘ F ∘ c_v. Quand la jacobienne
//! Dh(z) est AFFINE en z ∈ [−1, 1]² (cas de Hénon), on teste en rationnels exacts, avec le cône C = {|v₂| ≤ |v₁|} :
//! - (C1) ∃ σ ∈ {±1} : pour v = (1, t), |t| ≤ 1 : σ (Dh v)₁ ≥ μ et |(Dh v)₂| ≤ κ |(Dh v)₁| ;
//! - (C2) pour w = (s, 1), |s| ≤ 1 : |(Dh⁻¹ w)₂| ≥ μ (det Dh constant non nul exigé).
//! Les quantités testées sont multi-affines en (z₁, z₂, t) ou (z₁, z₂, s) : le test aux 8 sommets est complet.
//! Conséquence (lemmes U et S du texte) : sur tout cycle, au plus un point fixe ; il est de type selle et le signe de
//! son multiplicateur instable est le produit des σ. Statut : prouvé par l'IA, relecture en cours ; ce module ne fait
//! que les tests finis.
use rug::Rational;

pub type M2 = [[Rational; 2]; 2];

fn q(n: i64) -> Rational {
    Rational::from(n)
}

fn mul(a: &M2, b: &M2) -> M2 {
    let e = |i: usize, j: usize| Rational::from(&a[i][0] * &b[0][j]) + Rational::from(&a[i][1] * &b[1][j]);
    [[e(0, 0), e(0, 1)], [e(1, 0), e(1, 1)]]
}
fn det(a: &M2) -> Rational {
    Rational::from(&a[0][0] * &a[1][1]) - Rational::from(&a[0][1] * &a[1][0])
}
fn inv(a: &M2) -> Option<M2> {
    let d = det(a);
    if d == 0 {
        return None;
    }
    Some([
        [Rational::from(&a[1][1] / &d), Rational::from(-&a[0][1]) / &d],
        [Rational::from(-&a[1][0]) / &d, Rational::from(&a[0][0] / &d)],
    ])
}
fn comb(a0: &M2, a1: &M2, a2: &M2, z1: &Rational, z2: &Rational) -> M2 {
    let e = |i: usize, j: usize| a0[i][j].clone() + Rational::from(z1 * &a1[i][j]) + Rational::from(z2 * &a2[i][j]);
    [[e(0, 0), e(0, 1)], [e(1, 0), e(1, 1)]]
}

/// Résultat des tests (C1), (C2) pour une arête.
#[derive(Debug, Clone)]
pub struct VerdictCone {
    pub sigma: i32,
    pub c1: bool,
    pub c2: bool,
    /// min σ (Dh v)₁ sur les sommets (expansion)
    pub min_u1: Rational,
    /// min |(Dh⁻¹ w)₂| sur les sommets
    pub min_v2: Rational,
}

/// Teste (C1), (C2) pour Dh(z) = a0 + z₁ a1 + z₂ a2. Exige det constant (vérifié aux 4 coins et au centre, ce qui
/// suffit : det d'une matrice affine en z est un polynôme de degré ≤ 2 en z ; égal aux 4 coins, au centre et aux
/// 4 milieux, il est constant — on teste ces 9 points).
pub fn tester_arete(a0: &M2, a1: &M2, a2: &M2, mu: &Rational, kappa: &Rational) -> Option<VerdictCone> {
    let pm = [q(-1), q(1)];
    let trois = [q(-1), q(0), q(1)];
    let d0 = det(a0);
    for z1 in &trois {
        for z2 in &trois {
            if det(&comb(a0, a1, a2, z1, z2)) != d0 {
                return None;
            }
        }
    }
    if d0 == 0 {
        return None;
    }
    let mut u = vec![];
    for z1 in &pm {
        for z2 in &pm {
            for t in &pm {
                let a = comb(a0, a1, a2, z1, z2);
                let u1 = a[0][0].clone() + Rational::from(&a[0][1] * t);
                let u2 = a[1][0].clone() + Rational::from(&a[1][1] * t);
                u.push((u1, u2));
            }
        }
    }
    let sigma = if u.iter().all(|x| x.0 > 0) {
        1
    } else if u.iter().all(|x| x.0 < 0) {
        -1
    } else {
        0
    };
    let sg = q(sigma as i64);
    let min_u1 = u.iter().map(|x| Rational::from(&sg * &x.0)).min().unwrap();
    let c1 = sigma != 0
        && &min_u1 >= mu
        && u.iter().all(|x| {
            let k = Rational::from(kappa * &sg) * &x.0;
            Rational::from(&k - &x.1) >= 0 && Rational::from(&k + &x.1) >= 0
        });
    let mut v2 = vec![];
    for z1 in &pm {
        for z2 in &pm {
            for s in &pm {
                let ai = inv(&comb(a0, a1, a2, z1, z2))?;
                v2.push(Rational::from(&ai[1][0] * s) + &ai[1][1]);
            }
        }
    }
    let s2 = if v2.iter().all(|x| *x > 0) {
        1
    } else if v2.iter().all(|x| *x < 0) {
        -1
    } else {
        0
    };
    let min_v2 = v2.iter().map(|x| Rational::from(x.abs_ref())).min().unwrap();
    let c2 = s2 != 0 && &min_v2 >= mu;
    Some(VerdictCone { sigma, c1, c2, min_u1, min_v2 })
}

/// Jacobienne affine de h = c_w⁻¹ ∘ Hénon ∘ c_v : Dh(z) = M_w⁻¹ [[−2a x₁(z), 1], [b, 0]] M_v, x₁(z) = p_v0 + (M_v z)₀.
pub fn jacobienne_henon(a: &Rational, b: &Rational, pv: &[Rational; 2], mv: &M2, mw: &M2) -> Option<(M2, M2, M2)> {
    let mwi = inv(mw)?;
    let deux_a = Rational::from(a * 2);
    let j0: M2 = [[Rational::from(-&deux_a) * &pv[0], q(1)], [b.clone(), q(0)]];
    let j1: M2 = [[Rational::from(-&deux_a) * &mv[0][0], q(0)], [q(0), q(0)]];
    let j2: M2 = [[Rational::from(-&deux_a) * &mv[0][1], q(0)], [q(0), q(0)]];
    let f = |j: &M2| mul(&mwi, &mul(j, mv));
    Some((f(&j0), f(&j1), f(&j2)))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn rq(s: &str) -> Rational {
        s.parse::<Rational>().unwrap()
    }

    /// Le certificat de Hénon du fil temps-discret : les 20 arêtes passent (C1), (C2) avec μ = 6/5, κ = 9/10,
    /// et μ = 3/2 est refusé. Résultat identique aux deux programmes Python de pistes/quasi-prouves.
    #[test]
    fn henon_certificat() {
        for nom in ["certificat_K12_5_cap1.json", "certificat_K12_5.json"] {
            henon_un(nom);
        }
    }

    fn henon_un(nom: &str) {
        // Donnée externe : GNOYAU_PISTES absent ⇒ sauté (CI) ; présent et fichier absent ⇒ échec, jamais à vide.
        let Some(racine) = std::env::var_os("GNOYAU_PISTES") else {
            eprintln!("GNOYAU_PISTES absent : certificat de Hénon {nom} sauté");
            return;
        };
        let chemin = std::path::Path::new(&racine).join("temps-discret-jeux/henon").join(nom);
        let txt = std::fs::read_to_string(&chemin)
            .expect("certificat de Hénon introuvable : le test échoue au lieu de passer à vide");
        let c: serde_json::Value = serde_json::from_str(&txt).unwrap();
        let (a, b) = (rq(c["a"].as_str().unwrap()), rq(c["b"].as_str().unwrap()));
        let carte = |v: &str| -> ([Rational; 2], M2) {
            let e = &c["cartes"][v];
            let p = [rq(e[0][0].as_str().unwrap()), rq(e[0][1].as_str().unwrap())];
            let m = [
                [rq(e[1][0][0].as_str().unwrap()), rq(e[1][0][1].as_str().unwrap())],
                [rq(e[1][1][0].as_str().unwrap()), rq(e[1][1][1].as_str().unwrap())],
            ];
            (p, m)
        };
        let (mu, kappa, mu_faux) = (rq("6/5"), rq("9/10"), rq("3/2"));
        let mut n = 0;
        let mut refus = false;
        for ar in c["aretes"].as_array().unwrap() {
            let s = ar["arete"].as_str().unwrap();
            let (v, w) = s.split_once("->").unwrap();
            let (pv, mv) = carte(v);
            let (_, mw) = carte(w);
            let (a0, a1, a2) = jacobienne_henon(&a, &b, &pv, &mv, &mw).unwrap();
            let r = tester_arete(&a0, &a1, &a2, &mu, &kappa).expect("det constant non nul");
            assert!(r.c1 && r.c2, "arête {s} : {r:?}");
            let attendu = if s == "N0->N0" || s == "N0->B0" || s == "B17->N0" { -1 } else { 1 };
            assert_eq!(r.sigma, attendu, "signe σ de {s}");
            let rf = tester_arete(&a0, &a1, &a2, &mu_faux, &kappa).unwrap();
            refus |= !(rf.c1 && rf.c2);
            n += 1;
        }
        assert_eq!(n, 20);
        assert!(refus, "μ = 3/2 doit être refusé sur au moins une arête");
    }

    /// Mutation : une jacobienne non hyperbolique (rotation) est refusée.
    #[test]
    fn rotation_refusee() {
        let z = || [[q(0), q(0)], [q(0), q(0)]];
        let rot: M2 = [[q(0), q(-2)], [q(2), q(0)]];
        let r = tester_arete(&rot, &z(), &z(), &rq("6/5"), &rq("9/10")).unwrap();
        assert!(!(r.c1 && r.c2));
    }
}
