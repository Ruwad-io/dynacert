//! Cones on a graph of cubes in dimension 2 (THEOREME-HENON-CONES).
//!
//! For an edge v → w of a cube graph of a planar map F, h = c_w⁻¹ ∘ F ∘ c_v. When the Jacobian
//! Dh(z) is AFFINE in z ∈ [−1, 1]² (Hénon case), we test in exact rationals, with the cone C = {|v₂| ≤ |v₁|}:
//! - (C1) ∃ σ ∈ {±1}: for v = (1, t), |t| ≤ 1: σ (Dh v)₁ ≥ μ and |(Dh v)₂| ≤ κ |(Dh v)₁|;
//! - (C2) for w = (s, 1), |s| ≤ 1: |(Dh⁻¹ w)₂| ≥ μ (constant non-zero det Dh required).
//! The tested quantities are multi-affine in (z₁, z₂, t) or (z₁, z₂, s): the test at the 8 vertices is complete.
//! Consequence (lemmas U and S of the text): on every cycle, at most one fixed point; it is a saddle and the sign of
//! its unstable multiplier is the product of the σ. Status: proved by AI, review in progress; this module only runs
//! the finite tests.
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

/// Result of the tests (C1), (C2) for one edge.
#[derive(Debug, Clone)]
pub struct VerdictCone {
    pub sigma: i32,
    pub c1: bool,
    pub c2: bool,
    /// min σ (Dh v)₁ over the vertices (expansion)
    pub min_u1: Rational,
    /// min |(Dh⁻¹ w)₂| over the vertices
    pub min_v2: Rational,
}

/// Test (C1), (C2) for Dh(z) = a0 + z₁ a1 + z₂ a2. Requires a constant det (checked at the 4 corners and the centre, which
/// is enough: det of a matrix affine in z is a polynomial of degree ≤ 2 in z; equal at the 4 corners, the centre and the
/// 4 midpoints, it is constant — we test these 9 points).
pub fn test_edge(a0: &M2, a1: &M2, a2: &M2, mu: &Rational, kappa: &Rational) -> Option<VerdictCone> {
    let pm = [q(-1), q(1)];
    let three = [q(-1), q(0), q(1)];
    let d0 = det(a0);
    for z1 in &three {
        for z2 in &three {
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

/// Affine Jacobian of h = c_w⁻¹ ∘ Hénon ∘ c_v: Dh(z) = M_w⁻¹ [[−2a x₁(z), 1], [b, 0]] M_v, x₁(z) = p_v0 + (M_v z)₀.
pub fn henon_jacobian(a: &Rational, b: &Rational, pv: &[Rational; 2], mv: &M2, mw: &M2) -> Option<(M2, M2, M2)> {
    let mwi = inv(mw)?;
    let two_a = Rational::from(a * 2);
    let j0: M2 = [[Rational::from(-&two_a) * &pv[0], q(1)], [b.clone(), q(0)]];
    let j1: M2 = [[Rational::from(-&two_a) * &mv[0][0], q(0)], [q(0), q(0)]];
    let j2: M2 = [[Rational::from(-&two_a) * &mv[0][1], q(0)], [q(0), q(0)]];
    let f = |j: &M2| mul(&mwi, &mul(j, mv));
    Some((f(&j0), f(&j1), f(&j2)))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn rq(s: &str) -> Rational {
        s.parse::<Rational>().unwrap()
    }

    /// The Hénon certificate: all 20 edges pass (C1), (C2) with μ = 6/5, κ = 9/10,
    /// and μ = 3/2 is refused. Same result as the two independent Python checkers.
    #[test]
    fn henon_certificate() {
        for name in ["certificat_K12_5_cap1.json", "certificat_K12_5.json"] {
            henon_one(name);
        }
    }

    fn henon_one(name: &str) {
        // External data: DYNACERT_DATA unset ⇒ skipped (CI); set and file missing ⇒ failure, never vacuous.
        let Some(root) = std::env::var_os("DYNACERT_DATA") else {
            eprintln!("DYNACERT_DATA unset: Hénon certificate {name} skipped");
            return;
        };
        let path = std::path::Path::new(&root).join("temps-discret-jeux/henon").join(name);
        let txt = std::fs::read_to_string(&path)
            .expect("Hénon certificate not found: the test fails instead of passing vacuously");
        // stored with the old French keys: read through the transition layer
        let c = crate::legacy::normalize(&serde_json::from_str(&txt).unwrap());
        let (a, b) = (rq(c["a"].as_str().unwrap()), rq(c["b"].as_str().unwrap()));
        let chart = |v: &str| -> ([Rational; 2], M2) {
            let e = &c["charts"][v];
            let p = [rq(e[0][0].as_str().unwrap()), rq(e[0][1].as_str().unwrap())];
            let m = [
                [rq(e[1][0][0].as_str().unwrap()), rq(e[1][0][1].as_str().unwrap())],
                [rq(e[1][1][0].as_str().unwrap()), rq(e[1][1][1].as_str().unwrap())],
            ];
            (p, m)
        };
        let (mu, kappa, mu_false) = (rq("6/5"), rq("9/10"), rq("3/2"));
        let mut n = 0;
        let mut refused = false;
        for ar in c["edges"].as_array().unwrap() {
            let s = ar["edge"].as_str().unwrap();
            let (v, w) = s.split_once("->").unwrap();
            let (pv, mv) = chart(v);
            let (_, mw) = chart(w);
            let (a0, a1, a2) = henon_jacobian(&a, &b, &pv, &mv, &mw).unwrap();
            let r = test_edge(&a0, &a1, &a2, &mu, &kappa).expect("constant non-zero det");
            assert!(r.c1 && r.c2, "edge {s}: {r:?}");
            let expected = if s == "N0->N0" || s == "N0->B0" || s == "B17->N0" { -1 } else { 1 };
            assert_eq!(r.sigma, expected, "sign σ of {s}");
            let rf = test_edge(&a0, &a1, &a2, &mu_false, &kappa).unwrap();
            refused |= !(rf.c1 && rf.c2);
            n += 1;
        }
        assert_eq!(n, 20);
        assert!(refused, "μ = 3/2 must be refused on at least one edge");
    }

    /// Mutation: a non-hyperbolic Jacobian (rotation) is refused.
    #[test]
    fn rotation_refused() {
        let z = || [[q(0), q(0)], [q(0), q(0)]];
        let rot: M2 = [[q(0), q(-2)], [q(2), q(0)]];
        let r = test_edge(&rot, &z(), &z(), &rq("6/5"), &rq("9/10")).unwrap();
        assert!(!(r.c1 && r.c2));
    }
}
