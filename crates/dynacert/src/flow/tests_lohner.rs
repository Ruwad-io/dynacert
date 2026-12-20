//! Tests of `variational`, `lohner` and `section` (INTERFACE-INTEGRATEUR §5, tests 3 to 5, and known counts).
use super::jet::{from_, pt};
use super::section::{Hyperplane, Section};
use super::*;
use crate::arith::{Iv, Num};

fn rotation() -> Field {
    Field {
        n: 2,
        num: vec![from_(2, &[(vec![0, 1], pt(1.0))]), from_(2, &[(vec![1, 0], pt(-1.0))])],
        den: vec![None, None],
        aux: vec![],
    }
}

fn hull(e: &Set) -> Vec<Iv> {
    match e {
        Set::BoxDomain(x) => x.clone(),
        Set::Doubleton { center, b, r } => {
            let d = lohner::Doubleton { c: center.clone(), b: b.clone(), r: r.clone() };
            d.hull()
        }
    }
}

fn width(x: &[Iv]) -> f64 {
    x.iter().map(|v| v.hi - v.lo).fold(0.0, f64::max)
}

fn turns(k: u32) -> Iv {
    let d = two_pi();
    Iv { lo: d.lo * k as f64, hi: d.hi * k as f64 }.add(&Iv::zero())
}

/// test 3: rotation over 100 turns from a box of radius 1e−6: Lohner keeps the width near 2e−6; the plain box
/// method loses a factor ≈ e^{2π} per turn (one turn is enough to see it).
#[test]
fn wrapping() {
    let x0 = vec![Iv { lo: 1.0 - 1e-6, hi: 1.0 + 1e-6 }, Iv { lo: -1e-6, hi: 1e-6 }];
    let l = match integrate_(&rotation(), &Set::BoxDomain(x0.clone()), &turns(100), true) {
        Issue::Proved(e) => hull(&e.end_),
        Issue::NotConcluded(s) => panic!("{s}"),
    };
    assert!(l[0].lo <= 1.0 && 1.0 <= l[0].hi && l[1].lo <= 0.0 && 0.0 <= l[1].hi, "{l:?}");
    assert!(width(&l) < 1e-5, "Lohner, 100 turns : {l:?}");
    let b = match integrate_(&rotation(), &Set::BoxDomain(x0), &turns(1), false) {
        Issue::Proved(e) => hull(&e.end_),
        Issue::NotConcluded(s) => panic!("{s}"),
    };
    assert!(width(&b) > 100.0 * width(&l), "the box should blow up: {b:?} against {l:?}");
}

fn lorenz() -> Field {
    Field {
        n: 3,
        num: vec![
            from_(3, &[(vec![0, 1, 0], pt(10.0)), (vec![1, 0, 0], pt(-10.0))]),
            from_(3, &[(vec![1, 0, 0], pt(28.0)), (vec![1, 0, 1], pt(-1.0)), (vec![0, 1, 0], pt(-1.0))]),
            from_(3, &[(vec![1, 1, 0], pt(1.0)), (vec![0, 0, 1], Iv::from_q(&rug::Rational::from((-8, 3))))]),
        ],
        den: vec![None, None, None],
        aux: vec![],
    }
}

/// test 4 tightened: Lorenz from the point (1, 1, 1), t = 1/2: the box method gives ≈ 7e−4, Lohner far less.
#[test]
fn lorenz_lohner() {
    let u = match integrate_(&lorenz(), &Set::BoxDomain(vec![pt(1.0); 3]), &pt(0.5), true) {
        Issue::Proved(e) => hull(&e.end_),
        Issue::NotConcluded(s) => panic!("{s}"),
    };
    let r = [1.198_272_968_049_544_8, -8.867_197_729_737_15, 32.454_740_211_503_754];
    for i in 0..3 {
        assert!(u[i].lo <= r[i] + 1e-14 && r[i] - 1e-14 <= u[i].hi, "{} {:?}", i, u[i]);
    }
    // the remaining width (≈ 5e−6) is the Taylor remainder on the Picard tube at h = 1/40 (stiff field), not
    // wrapping: the box method gives 7e−4 from the same steps
    assert!(width(&u) < 1e-4, "{u:?}");
}

/// DΦ of the rotation over a quarter turn is the rotation matrix itself
#[test]
fn dphi_rotation() {
    let q = two_pi();
    let q = Iv { lo: q.lo / 4.0, hi: q.hi / 4.0 };
    let e = match integrate_(&rotation(), &Set::BoxDomain(vec![pt(1.0), pt(0.0)]), &q, true) {
        Issue::Proved(e) => e,
        Issue::NotConcluded(s) => panic!("{s}"),
    };
    let d = e.dphi.unwrap();
    // exp(tA), A = [[0, 1], [−1, 0]], t = π/2: [[0, 1], [−1, 0]]
    let att = [[0.0, 1.0], [-1.0, 0.0]];
    for i in 0..2 {
        for j in 0..2 {
            assert!(d[i][j].lo <= att[i][j] && att[i][j] <= d[i][j].hi && d[i][j].hi - d[i][j].lo < 1e-10, "{d:?}");
        }
    }
}

/// test 5 on the Lohner path: a biased Taylor coefficient must be seen
#[test]
fn mutation_lohner() {
    jet::MUTATION.with(|m| m.set(1e-6));
    let u = match integrate_(&rotation(), &Set::BoxDomain(vec![pt(1.0), pt(0.0)]), &pt(1.0), true) {
        Issue::Proved(e) => hull(&e.end_),
        Issue::NotConcluded(s) => panic!("{s}"),
    };
    jet::MUTATION.with(|m| m.set(0.0));
    let (c, s) = (1f64.cos(), -(1f64.sin()));
    assert!(!(u[0].lo <= c && c <= u[0].hi && u[1].lo <= s && s <= u[1].hi), "mutation not seen: {u:?}");
}

/// x' = −y + x(μ − x² − y²), y' = x + y(μ − x² − y²), μ' = 0 (μ is variable 2)
fn hopf(power: u32) -> Field {
    // power 1: (μ − r²); power 2: (1 − r²)², μ ignored
    let n = 3;
    let mut px = vec![(vec![0, 1, 0], pt(-1.0))];
    let mut py = vec![(vec![1, 0, 0], pt(1.0))];
    if power == 1 {
        for (sx, sy) in [(&mut px, (1usize, 0usize)), (&mut py, (0, 1))] {
            sx.push((vec![sy.0, sy.1, 1], pt(1.0)));
            sx.push((vec![sy.0 + 2, sy.1, 0], pt(-1.0)));
            sx.push((vec![sy.0, sy.1 + 2, 0], pt(-1.0)));
        }
    } else {
        // (1 − x² − y²)² = 1 − 2x² − 2y² + x⁴ + 2x²y² + y⁴
        let q: [((usize, usize), f64); 6] =
            [((0, 0), 1.0), ((2, 0), -2.0), ((0, 2), -2.0), ((4, 0), 1.0), ((2, 2), 2.0), ((0, 4), 1.0)];
        for (sx, sy) in [(&mut px, (1usize, 0usize)), (&mut py, (0, 1))] {
            for ((i, j), c) in q {
                sx.push((vec![i + sy.0, j + sy.1, 0], pt(c)));
            }
        }
    }
    Field { n, num: vec![from_(n, &px), from_(n, &py), from_(n, &[])], den: vec![None, None, None], aux: vec![] }
}

fn half_axis() -> Section {
    // y = 0, crossed with y' > 0 (x > 0); chart x = s
    Section {
        plane: Hyperplane { a: vec![0.0, 1.0, 0.0], p0: vec![0.0; 3] },
        v: vec![vec![1.0], vec![0.0], vec![0.0]],
        parameters: vec![2],
        zone: vec![],
        piece: vec![Iv { lo: 0.25, hi: 3.0 }],
    }
}

/// known count: one hyperbolic cycle r = √μ for every μ ∈ [0.8, 1.2], on the section piece x ∈ [1/2, 3/2]
#[test]
fn circle_parameter() {
    let c = hopf(1);
    let t = std::time::Instant::now();
    let k = half_axis().count(&c, &[Iv { lo: 0.5, hi: 1.5 }], &[Iv { lo: 0.8, hi: 1.2 }], 20.0).unwrap();
    eprintln!(
        "circle_parameter: bound {:?}, {} parts, {} unresolved, {} pieces, {} integrations, {:?}",
        k.bound,
        k.parts.len(),
        k.unresolved.len(),
        k.pieces,
        k.integrations,
        t.elapsed()
    );
    assert_eq!(k.bound, Some(1), "{:?}", k.unresolved);
    for (_, nz, z) in &k.parts {
        assert_eq!(*nz, 1);
        // P' − 1 < 0: stable cycle
        assert!(z[0].jac[0][0].hi < 0.0);
    }
}

/// a double cycle ((1 − r²)²): never a wrong count, the answer must be « unresolved »
#[test]
fn double_cycle() {
    let c = hopf(2);
    let k = half_axis().count(&c, &[Iv { lo: 0.5, hi: 1.5 }], &[Iv { lo: 1.0, hi: 1.0 }], 20.0).unwrap();
    assert_eq!(k.bound, None, "{:?}", k.parts);
}

/// no cycle on a piece away from r = 1
#[test]
fn no_cycle() {
    let c = hopf(1);
    let t = std::time::Instant::now();
    let k = half_axis().count(&c, &[Iv { lo: 1.2, hi: 2.0 }], &[Iv { lo: 1.0, hi: 1.0 }], 20.0).unwrap();
    eprintln!("no_cycle: {} pieces, {} integrations, {:?}", k.pieces, k.integrations, t.elapsed());
    assert_eq!(k.bound, Some(0));
}

/// dimension 3, section of dimension 2: the cycle r = 1, z = 0 of (Hopf in x, y) × (z' = −z): one fixed point
#[test]
fn section_dimension_2() {
    let n = 3;
    let mut px = vec![(vec![0, 1, 0], pt(-1.0)), (vec![1, 0, 0], pt(1.0))];
    let mut py = vec![(vec![1, 0, 0], pt(1.0)), (vec![0, 1, 0], pt(1.0))];
    for (sx, sy) in [(&mut px, (1usize, 0usize)), (&mut py, (0, 1))] {
        sx.push((vec![sy.0 + 2, sy.1, 0], pt(-1.0)));
        sx.push((vec![sy.0, sy.1 + 2, 0], pt(-1.0)));
    }
    let c = Field {
        n,
        num: vec![from_(n, &px), from_(n, &py), from_(n, &[(vec![0, 0, 1], pt(-1.0))])],
        den: vec![None, None, None],
        aux: vec![],
    };
    let sec = Section {
        plane: Hyperplane { a: vec![0.0, 1.0, 0.0], p0: vec![0.0; 3] },
        v: vec![vec![1.0, 0.0], vec![0.0, 0.0], vec![0.0, 1.0]],
        parameters: vec![],
        zone: vec![],
        piece: vec![Iv { lo: 0.25, hi: 3.0 }, Iv { lo: -2.0, hi: 2.0 }],
    };
    let k = sec.count(&c, &[Iv { lo: 0.5, hi: 1.5 }, Iv { lo: -0.5, hi: 0.5 }], &[], 20.0).unwrap();
    assert_eq!(k.bound, Some(1), "{:?}", k.unresolved);
}

/// timing of one return (diagnostic, ignored by default)
#[test]
#[ignore]
fn return_timing() {
    let c = hopf(1);
    for (w, wq) in [(0.0, 0.0), (1e-3, 0.0), (1e-1, 0.0), (0.0, 1e-3), (0.0, 0.025), (0.0, 0.1)] {
        let x0 = vec![Iv { lo: 0.9 - w, hi: 0.9 + w }, pt(0.0), Iv { lo: 0.825 - wq, hi: 0.825 + wq }];
        let t = std::time::Instant::now();
        let r = section::first_return(
            &c,
            &Set::BoxDomain(x0),
            &Hyperplane { a: vec![0.0, 1.0, 0.0], p0: vec![0.0; 3] },
            &pt(20.0),
        );
        match r {
            Issue::Proved((e, tv)) => {
                eprintln!("w {w} wq {wq}: {:?} {:?} tubes {} en {:?}", hull(&e.end_), tv, e.tubes.len(), t.elapsed())
            }
            Issue::NotConcluded(s) => eprintln!("w {w} wq {wq}: {s} en {:?}", t.elapsed()),
        }
    }
}

/// RP-M: ∂d/∂μ > 0 on S × Q and d < 0 on the upper face: no cycle through x ∈ [1/2, 3/2] for μ ∈ [1/10, 1/5]
/// (the cycle r = √μ ≤ 0.45 lies inside)
#[test]
fn monotone_exclusion_circle() {
    let c = hopf(1);
    let (s, q) = ([Iv { lo: 0.5, hi: 1.5 }], [Iv { lo: 0.1, hi: 0.2 }]);
    assert_eq!(half_axis().monotone(&c, &s, &q, 0, 0, 20.0).unwrap(), Some(1));
    assert_eq!(half_axis().monotone_exclusion(&c, &s, &q, 0, 0, 20.0).unwrap(), Some(section::Face::Upper));
    // a parameter with the cycle r = 1 through S is never excluded
    let q1 = [Iv { lo: 1.0, hi: 1.0 }];
    assert_eq!(half_axis().monotone_exclusion(&c, &s, &q1, 0, 0, 20.0).unwrap(), None);
}

/// the JSON front end: a `probleme/1` field, count task, exact count 1
#[test]
fn section_json_count() {
    let d = serde_json::json!({
        "problem": {"format": "probleme/1", "n": 2, "variables": ["x", "y"], "parametres": ["mu"],
                    "pave": [["4/5", "6/5"]],
                    "champ": [[[[1, 0], [1], "1"], [[0, 1], [0], "-1"], [[3, 0], [0], "-1"], [[1, 2], [0], "-1"]],
                              [[[0, 1], [1], "1"], [[1, 0], [0], "1"], [[2, 1], [0], "-1"], [[0, 3], [0], "-1"]]]},
        "section": {"p0": ["0", "0"], "a": ["0", "1"], "chart": [["1"], ["0"]], "piece": [["1/4", "3"]]},
        "s": [["1/2", "3/2"]],
        "q": [["4/5", "6/5"]],
        "tmax": 20.0,
        "task": "count"
    });
    let r = crate::api::call("section", &d).unwrap();
    assert_eq!(r["outcome"], "proved", "{r}");
    assert_eq!(r["exact"], 1, "{r}");
}
