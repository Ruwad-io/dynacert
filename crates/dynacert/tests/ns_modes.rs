//! Navier--Stokes example in ns.md. Exact replay, no PDE simulation.
use dynacert::api::call;
use rug::Rational as Q;
use serde_json::json;

const L: i32 = 44;
const H: i32 = 14;
const DEN: i64 = 100_000_000;
type Mode = (i32, i32);

fn n(h: i32, l: i32) -> i32 {
    h * h + l * l
}

// Squared off-diagonal entry between l and l+4.
fn link(h: i32, l: i32) -> Q {
    Q::from(((100i64 * i64::from(h) * i64::from(2 * l + 4)).pow(2), n(h, l) * n(h, l + 4)))
}

struct Row {
    mode: Mode,
    diag: Q,
    prev: Q,
}

fn chains(schur: bool) -> Vec<Vec<Row>> {
    let mut chains = Vec::new();
    let delta = (L + 1).pow(2) - 200;
    assert!(delta > 0 && (H + 1).pow(2) > 201);
    for h in 1..=H {
        for offset in 0..4 {
            let mut rows = Vec::new();
            for l in (-L + offset..=L).step_by(4) {
                let mut a = Q::from(n(h, l) - 1);
                if schur && l - 4 < -L {
                    a -= link(h, l - 4) / delta;
                }
                if schur && l + 4 > L {
                    a -= link(h, l) / delta;
                }
                let prev = if l - 4 < -L { Q::new() } else { link(h, l - 4) };
                rows.push(Row { mode: (h, l), diag: a, prev });
            }
            chains.push(rows);
        }
    }
    chains
}

// Exact inertia of a principal compression plus diagonal gains.
fn negative(blocks: &[Vec<Row>], keep: impl Fn(Mode) -> bool, gain: impl Fn(Mode) -> Q) -> usize {
    let mut total = 0;
    for block in blocks {
        let mut last = None;
        for r in block {
            if !keep(r.mode) {
                last = None;
                continue;
            }
            let mut p = r.diag.clone() + gain(r.mode);
            if let Some(q) = last {
                p -= r.prev.clone() / q;
            }
            assert_ne!(p, 0); // never infer an inertia from a singular pivot
            total += usize::from(p < 0);
            last = Some(p);
        }
    }
    total
}

// A nonpositive pivot ends a disjoint interval with a nonpositive direction.
// These disjoint witnesses lower-bound any Fourier pair selection.
fn disjoint(blocks: &[Vec<Row>]) -> Vec<Mode> {
    let mut ends = Vec::new();
    for block in blocks {
        let mut last = None;
        for r in block {
            let mut p = r.diag.clone();
            if let Some(q) = last {
                p -= r.prev.clone() / q;
            }
            if p <= 0 {
                // At a zero pivot the unactuated null vector has last
                // coordinate one and couples to the next mode. A PSD
                // matrix must annihilate every such null vector.
                if p == 0 {
                    let (h, l) = r.mode;
                    assert!(l + 4 <= L && link(h, l) > 0);
                }
                ends.push(r.mode);
                last = None
            } else {
                last = Some(p)
            }
        }
    }
    ends
}

fn select(blocks: &[Vec<Row>], g: &Q) -> Vec<Mode> {
    let mut witness = Vec::new();
    for block in blocks {
        let diagonal: Vec<_> = block.iter().map(|r| r.diag.to_string()).collect();
        let links: Vec<_> = block.iter().skip(1).map(|r| r.prev.to_string()).collect();
        let mut request = json!({"task":"search","diagonal":diagonal,"links_squared":links,"gain":g.to_string()});
        let answer = call("chain_gain", &request).unwrap();
        assert_eq!(answer["verdict"], "optimal");
        request["task"] = json!("verify");
        request["certificate"] = answer["certificate"].clone();
        assert_eq!(call("chain_gain", &request).unwrap(), answer);
        let selected = request["certificate"]["selected"].as_array().unwrap();
        assert_eq!(answer["minimum"], selected.len());
        for index in selected {
            witness.push(block[index.as_u64().unwrap() as usize].mode);
        }
    }
    assert_eq!(negative(blocks, |_| true, |m| if witness.contains(&m) { g.clone() } else { Q::new() }), 0);
    witness
}

#[test]
fn full_space_counts() {
    let raw = chains(false);
    let safe = chains(true);
    for b in [&raw, &safe] {
        assert_eq!(negative(b, |_| true, |_| Q::new()), 69);
    }
    let modes = disjoint(&raw);
    assert_eq!(modes.len(), 72);
    assert_eq!(negative(&safe, |m| !modes.contains(&m), |_| Q::new()), 0);
    assert_eq!(negative(&raw, |(h, l)| n(h, l) > 89, |_| Q::new()), 2);
    assert_eq!(negative(&safe, |(h, l)| n(h, l) > 90, |_| Q::new()), 0);
    for (d, dimension) in [(90, 292), (100, 316)] {
        let count = (-10..=10).flat_map(|h| (-10..=10).map(move |l| n(h, l))).filter(|k| *k > 0 && *k <= d).count();
        assert_eq!(count, dimension);
    }
}

#[test]
fn gain_bounds_and_selection() {
    let raw = chains(false);
    let safe = chains(true);
    // Each bracket is for g=40 gamma. None means a scalar shift of the
    // comparison on the entire finite rectangle, used for a spectral projector.
    for (d, lo) in [(Some(90), 35_217_843_439i64), (Some(100), 13_264_143_834), (None, 13_261_805_320)] {
        let gain = |k: i64, (h, l): Mode| {
            if d.is_none_or(|v| n(h, l) <= v) {
                Q::from((k, DEN))
            } else {
                Q::new()
            }
        };
        assert!(negative(&raw, |_| true, |m| gain(lo, m)) > 0);
        assert_eq!(negative(&safe, |_| true, |m| gain(lo + 1, m)), 0);
    }
    let g = Q::from(200);
    let disk = |d, (h, l): Mode| if n(h, l) <= d { g.clone() } else { Q::new() };
    assert!(negative(&raw, |_| true, |m| disk(99, m)) > 0);
    assert_eq!(negative(&safe, |_| true, |m| disk(100, m)), 0);
    assert_eq!(select(&raw, &g).len(), 114);
    let chosen = select(&safe, &g);
    assert_eq!(chosen.len(), 114);
    println!("114 pairs for gamma=5: {chosen:?}");
    let lo = 539_003_503_365i64;
    assert_eq!(select(&raw, &Q::from((lo, DEN))).len(), 73);
    let smallest = select(&safe, &Q::from((lo + 1, DEN)));
    assert_eq!(smallest.len(), 72);
    println!("72 pairs at the certified upper endpoint: {smallest:?}");
}
