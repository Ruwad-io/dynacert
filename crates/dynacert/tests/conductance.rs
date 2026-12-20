//! Fields with analytic primitives (conductance models): `flow::prim`, jets and Lohner on a field with exp and
//! x/(e^x − 1) rates. Example: space-clamped Hodgkin–Huxley (tests/data/conductance_hh.json, 4 states + 1 parameter).
//! References: mpmath, 40 digits, `odefun` (Taylor, tol 1e-32) on the original formulas (exp, x/expm1(x)), written
//! by the thread "chaos in Hodgkin–Huxley" (2026-12-20); an independent formulation of the same field.
use dynacert::arith::Iv;
use dynacert::flow::section::problem_field;
use dynacert::flow::{first_return, hit, integrate_, Hyperplane, Issue, Set};

fn hh() -> dynacert::flow::Field {
    let d: serde_json::Value =
        serde_json::from_str(include_str!("data/conductance_hh.json")).expect("conductance_hh.json");
    problem_field(&d).expect("problem").0
}
fn pt(a: f64) -> Iv {
    Iv { lo: a, hi: a }
}
const P1: [f64; 4] = [-4.5, 0.08508337639787, 0.37698374610906, 0.43727279295129];
const I: f64 = 7.8617827403;

/// u(1) from P1 (mpmath, digits kept as printed)
#[allow(clippy::excessive_precision)]
const REF_T1: [f64; 4] = [
    -5.719899345378340478102863,
    0.09741276362188692291011799,
    0.3807894486332899901578746,
    0.4343624262044864454976461,
];

fn start() -> Vec<Iv> {
    let mut u: Vec<Iv> = P1.iter().map(|x| pt(*x)).collect();
    // the parameter I: the exact decimal 7.8617827403 enclosed by Iv::from_q
    u.push(dynacert::arith::Num::from_q(&"78617827403/10000000000".parse::<rug::Rational>().unwrap()));
    u
}

#[test]
fn integrate_from_p1_matches_mpmath() {
    let c = hh();
    assert_eq!(c.n, 5);
    let u0 = start();
    for with_dphi in [false, true] {
        let e = match integrate_(&c, &Set::BoxDomain(u0.clone()), &pt(1.0), with_dphi) {
            Issue::Proved(e) => e,
            Issue::NotConcluded(s) => panic!("{s}"),
        };
        let u = match e.end_ {
            Set::BoxDomain(u) => u,
            Set::Doubleton { center, b, r } => {
                let n = center.len();
                (0..n)
                    .map(|i| {
                        (0..n).fold(center[i], |s, j| {
                            use dynacert::arith::Num;
                            s.add(&pt(b[i][j]).mul(&r[j]))
                        })
                    })
                    .collect()
            }
        };
        for i in 0..4 {
            assert!(u[i].lo <= REF_T1[i] + 1e-14 && REF_T1[i] - 1e-14 <= u[i].hi, "{i} {:?} {}", u[i], REF_T1[i]);
            assert!(u[i].hi - u[i].lo < 1e-9, "{i} width {:?}", u[i]);
        }
        assert!(u[4].lo <= I && I <= u[4].hi);
    }
}

/// first return of a small box around P1 to {v = −4.5}, crossed with v decreasing: the enclosure contains P1 (a
/// periodic orbit of Guckenheimer–Oliva, multipliers ≈ 33, 0.34, 5e−7 in floating point), time of flight ≈ 15.85.
/// The enclosure is wide (≈ 1e−4 for a 2e−9 box): the return time varies by ≈ 2.5e4 per unit along the unstable
/// direction here (passage near the spike threshold), and the projection onto the section pays its square.
#[test]
fn first_return_near_p1() {
    let c = hh();
    let mut u0 = start();
    for x in u0.iter_mut().take(4).skip(1) {
        *x = Iv { lo: x.lo - 1e-9, hi: x.hi + 1e-9 };
    }
    let h = Hyperplane { a: vec![-1.0, 0.0, 0.0, 0.0, 0.0], p0: vec![-4.5, 0.0, 0.0, 0.0, 0.0] };
    let t0 = std::time::Instant::now();
    let (e, tau) = match first_return(&c, &Set::BoxDomain(u0), &h, &pt(40.0)) {
        Issue::Proved(x) => x,
        Issue::NotConcluded(s) => panic!("{s}"),
    };
    let x = match e.end_ {
        Set::BoxDomain(x) => x,
        _ => unreachable!(),
    };
    eprintln!("return in {:?}: tau = {:?}, x = {:?}", t0.elapsed(), tau, x);
    assert!(tau.lo > 15.8 && tau.hi < 15.9, "{tau:?}");
    for i in 1..4 {
        assert!(x[i].lo <= P1[i] && P1[i] <= x[i].hi && x[i].hi - x[i].lo < 1e-3, "{i} {:?}", x[i]);
    }
}

/// The same return as a chain of first passages (THEORIE-HH, HH-S′): sections normal to the field every 0.5 time
/// unit along the floating-point orbit of P1, then {v = −4.5}; each passage is enclosed in C¹ form, so the set never
/// lies long along the flow. For a 2e−10 box the image is ≈ 1e−6 wide (the C⁰ first return above: ≈ 1e−4 for 2e−9).
#[test]
fn chain_of_hits_near_p1() {
    use dynacert::arith::Num;
    let c = hh();
    let mid = |x: &Iv| 0.5 * (x.lo + x.hi);
    let (dt, period, w) = (0.5, 15.85, 1e-10);
    let mut z: Vec<Iv> = start();
    let mut planes = vec![];
    let mut t = 0.0;
    while t + dt < period - 0.3 {
        let e = match integrate_(&c, &Set::BoxDomain(z.iter().map(|x| pt(mid(x))).collect()), &pt(dt), false) {
            Issue::Proved(e) => e,
            Issue::NotConcluded(s) => panic!("{s}"),
        };
        if let Set::BoxDomain(x) = e.end_ {
            z = x;
        }
        t += dt;
        let zp: Vec<Iv> = z.iter().map(|x| pt(mid(x))).collect();
        let f = c.value(&zp).expect("field");
        let mut a: Vec<f64> = f.iter().map(mid).collect();
        a[4] = 0.0;
        planes.push(Hyperplane { a, p0: zp.iter().map(mid).collect() });
    }
    planes.push(Hyperplane { a: vec![-1.0, 0.0, 0.0, 0.0, 0.0], p0: vec![-4.5, 0.0, 0.0, 0.0, 0.0] });
    let mut u0 = start();
    for x in u0.iter_mut().take(4).skip(1) {
        *x = Iv { lo: x.lo - w, hi: x.hi + w };
    }
    let mut s = Set::BoxDomain(u0);
    let mut tau = Iv::zero();
    let mut x = vec![];
    for h in &planes {
        match hit(&c, &s, h, &pt(3.0 * dt + 2.0)) {
            Issue::Proved((set, xb, time)) => {
                tau = tau.add(&time);
                s = set;
                x = xb;
            }
            Issue::NotConcluded(m) => panic!("{m}"),
        }
    }
    eprintln!("chain: tau = {tau:?}, x = {x:?}");
    assert!(tau.lo > 15.8 && tau.hi < 15.9, "{tau:?}");
    for i in 1..4 {
        assert!(x[i].lo <= P1[i] && P1[i] <= x[i].hi && x[i].hi - x[i].lo < 2e-6, "{i} {:?}", x[i]);
    }
}
