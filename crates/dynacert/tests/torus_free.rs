//! Criterion C-KF′ (pistes/g-conservatif/THEORIE-CONSERVATIF.md §5 bis).
//! Positive: Hénon–Heiles boxes near E = 1/6 are certified. Negative controls: `check` itself (the proof,
//! not the proposer) must refuse every time triple on two integrable systems whose invariant tori are
//! transverse to ξ. Containment: the interval P_t encloses the floating-point P_t at points of the box.
use dynacert::arith::Iv;
use dynacert::torus_free::{Mono, Problem, Rules};
use rug::Rational;

fn q(s: &str) -> Rational {
    s.parse().unwrap()
}
fn m(e: [usize; 4], c: &str) -> (Vec<usize>, Rational) {
    (e.to_vec(), q(c))
}
/// (p_x² + p_y² + x² + y²)/2, plus the cubic part `cubic`
fn hamiltonian(cubic: &[(Vec<usize>, Rational)]) -> Mono {
    let mut h = vec![m([0, 0, 2, 0], "1/2"), m([0, 0, 0, 2], "1/2"), m([2, 0, 0, 0], "1/2"), m([0, 2, 0, 0], "1/2")];
    h.extend_from_slice(cubic);
    h
}
fn henon_heiles() -> Mono {
    hamiltonian(&[m([2, 1, 0, 0], "1"), m([0, 3, 0, 0], "-1/3")])
}
/// L = x p_y − y p_x
fn ang() -> Mono {
    vec![m([1, 0, 0, 1], "1"), m([0, 1, 1, 0], "-1")]
}
fn point_box(y: f64, px: f64, py: f64, w: f64) -> Vec<Iv> {
    vec![
        Iv { lo: 0.0, hi: 0.0 },
        Iv { lo: y - w, hi: y + w },
        Iv { lo: px - w, hi: px + w },
        Iv { lo: py - w, hi: py + w },
    ]
}
/// small deterministic generator in [−1, 1]
fn rng(seed: &mut u64) -> f64 {
    *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*seed >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0
}

#[test]
fn henon_heiles_boxes_certified() {
    let p = Problem::new(&henon_heiles(), &ang());
    let r = Rules::standard();
    let e: f64 = 0.1666;
    let mut ok = 0;
    for &(y, py) in &[(0.1f64, 0.1f64), (-0.2, 0.3), (0.4, -0.1), (0.3, 0.3), (0.2, -0.3)] {
        let px = (2.0 * e - py * py - y * y + 2.0 * y * y * y / 3.0).sqrt();
        let b = point_box(y, px, py, 1e-7);
        let cands = p.propose(&[0.0, y, px, py], &r).unwrap_or_default();
        if cands.iter().any(|ts| p.check(&b, ts).is_ok()) {
            ok += 1;
        }
    }
    assert!(ok >= 4, "only {ok} of five boxes certified");
}

/// `check` must refuse random time triples on a system whose tori are all transverse to ξ.
/// `b` is the coefficient of y³ in H (the only cubic term left on the section x = 0).
fn never_certified(h: &Mono, k: &Mono, e: f64, b: f64) {
    let p = Problem::new(h, k);
    let mut seed = 7u64;
    let mut tried = 0;
    while tried < 40 {
        let (y, py) = (0.4 * rng(&mut seed), 0.4 * rng(&mut seed));
        let s = 2.0 * e - py * py - y * y - 2.0 * b * y * y * y;
        if s <= 0.01 {
            continue;
        }
        tried += 1;
        let b = point_box(y, s.sqrt(), py, 1e-9);
        let ts = [5.0 * rng(&mut seed), 5.0 * rng(&mut seed), 5.0 * rng(&mut seed)];
        assert!(p.check(&b, &ts).is_err(), "certified a point of an integrable system: y={y}, py={py}, ts={ts:?}");
    }
}

#[test]
fn oscillator_never_certified() {
    never_certified(&hamiltonian(&[]), &ang(), 0.125, 0.0);
}

#[test]
fn separable_never_certified() {
    // V = (x² + y²)/2 + x²y + y³/3, separable in u = x + y: integral K = (p_x + p_y)²/4 + (x + y)²/4 + (x + y)³/6
    let h = hamiltonian(&[m([2, 1, 0, 0], "1"), m([0, 3, 0, 0], "1/3")]);
    let k = vec![
        m([0, 0, 2, 0], "1/4"),
        m([0, 0, 1, 1], "1/2"),
        m([0, 0, 0, 2], "1/4"),
        m([2, 0, 0, 0], "1/4"),
        m([1, 1, 0, 0], "1/2"),
        m([0, 2, 0, 0], "1/4"),
        m([3, 0, 0, 0], "1/6"),
        m([2, 1, 0, 0], "1/2"),
        m([1, 2, 0, 0], "1/2"),
        m([0, 3, 0, 0], "1/6"),
    ];
    never_certified(&h, &k, 0.08, 1.0 / 3.0);
}

#[test]
fn interval_p_contains_float_p() {
    let p = Problem::new(&henon_heiles(), &ang());
    let (e, y, py, w) = (0.1666f64, 0.1f64, 0.1f64, 1e-4);
    let px = (2.0 * e - py * py - y * y + 2.0 * y * y * y / 3.0).sqrt();
    let b = point_box(y, px, py, w);
    let mut seed = 3u64;
    for t in [1.95, -1.15, 2.85] {
        let (pi, _, _) = p.p_interval(&b, t).expect("enclosure");
        for _ in 0..50 {
            let u = [0.0, y + w * rng(&mut seed), px + w * rng(&mut seed), py + w * rng(&mut seed)];
            let (a, c) = p.p_float(&u, t);
            assert!(pi[0].lo <= a && a <= pi[0].hi && pi[1].lo <= c && c <= pi[1].hi, "t={t}: float P outside");
        }
    }
}
