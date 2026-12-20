//! Criterion C-KF′ (THEORIE-CONSERVATIF §5 bis) on Hénon–Heiles and on the 1:1 oscillator (never certified).
use dynacert::arith::Iv;
use dynacert::torus_free::{Mono, Problem, Rules};
use rug::Rational;

fn q(s: &str) -> Rational {
    s.parse().unwrap()
}
fn henon_heiles(cubic: bool) -> Mono {
    let mut h = vec![
        (vec![0, 0, 2, 0], q("1/2")),
        (vec![0, 0, 0, 2], q("1/2")),
        (vec![2, 0, 0, 0], q("1/2")),
        (vec![0, 2, 0, 0], q("1/2")),
    ];
    if cubic {
        h.push((vec![2, 1, 0, 0], q("1")));
        h.push((vec![0, 3, 0, 0], q("-1/3")));
    }
    h
}
/// L = x p_y − y p_x
fn ang() -> Mono {
    vec![(vec![1, 0, 0, 1], q("1")), (vec![0, 1, 1, 0], q("-1"))]
}
fn point_box(y: f64, px: f64, py: f64, w: f64) -> Vec<Iv> {
    vec![
        Iv { lo: 0.0, hi: 0.0 },
        Iv { lo: y - w, hi: y + w },
        Iv { lo: px - w, hi: px + w },
        Iv { lo: py - w, hi: py + w },
    ]
}

#[test]
fn henon_heiles_small_boxes() {
    let p = Problem::new(&henon_heiles(true), &ang());
    let r = Rules::standard();
    let e: f64 = 0.1666;
    let mut ok = 0;
    for &(y, py) in &[(0.1f64, 0.1f64), (-0.2, 0.3), (0.4, -0.1), (0.0, 0.0), (0.3, 0.3)] {
        let px = (2.0 * e - py * py - y * y + 2.0 * y * y * y / 3.0).sqrt();
        let b = point_box(y, px, py, 1e-6);
        let mid = [0.0, y, px, py];
        let ts = p.propose(&mid, &r);
        let v = ts.map(|t| p.check(&b, &t));
        println!("y={y} py={py}: times {ts:?} -> {v:?}");
        if matches!(v, Some(Ok(()))) {
            ok += 1;
        }
    }
    assert!(ok >= 2, "at least two of five boxes certified (the others need smaller boxes: long times)");
}

#[test]
fn oscillator_never() {
    let p = Problem::new(&henon_heiles(false), &ang());
    let r = Rules::standard();
    for &(y, py) in &[(0.1f64, 0.1f64), (-0.2, 0.3), (0.4, -0.1)] {
        let px = (0.25 - py * py - y * y).sqrt();
        assert!(p.propose(&[0.0, y, px, py], &r).is_none(), "the proposer must find nothing on an integrable torus");
    }
}
