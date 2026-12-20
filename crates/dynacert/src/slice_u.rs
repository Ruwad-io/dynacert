//! slice_u: G-theory slice with u exit directions (THEORIE-U §1, §6).
//! Moved from an earlier crate (gu, 2026-12-19), which became a thin wrapper.
//! Variables (t, z_1, …, z_m) on P = [0, 1] × [−1, 1]^m. z_1 … z_u exit, z_{u+1} … z_m enter.
//! - (D) det DΦ > 0 on P;  (T) Δ_0 > 0 on P;
//! - (U) for 1 ≤ j ≤ u: ±Δ_j > 0 on {z_j = ±1};  (S) for u < j ≤ m: ∓Δ_j > 0 on {z_j = ±1};
//! - (test 6, optional) Δ_0 − c · det DΦ > 0 on P.
//! The polynomials come from `dynacert::slice::Slice::polynomials` (exact recomputation from V, γ, E, a).
//! For u = 1, `verify_u` runs exactly the same tests as `dynacert::slice::verify`.
use crate::algebra as al;
use crate::bernstein::Prepare;
use crate::poly::BoxDomain;
use crate::slice::Slice;
use crate::verdict::{positive, positive_auto, Issue};
use rug::Rational;

/// Environment variable DYNACERT_SLICE_U_EXACT=1: everything in exact rationals.
fn exact_only() -> bool {
    ["DYNACERT_SLICE_U_EXACT", "GU_EXACT"].iter().any(|k| std::env::var(k).is_ok_and(|v| v == "1"))
}

#[derive(Debug)]
pub struct Outcome {
    pub name: String,
    pub outcome: Issue,
    pub interval_cells: usize,
    pub exact_cells: usize,
}

fn box_p(nv: usize) -> BoxDomain {
    let mut b = vec![(Rational::new(), Rational::from(1))];
    for _ in 1..nv {
        b.push((Rational::from(-1), Rational::from(1)));
    }
    b
}

fn test(name: String, p: &al::P, b: &BoxDomain, depth: usize, exact_depth: usize) -> Outcome {
    let p = al::compact(p);
    if exact_only() {
        // everything in exact rationals, no intervals (exact_depth ignored)
        let pq: Prepare<Rational> = Prepare::new(&p);
        let r = positive(&pq, b, depth);
        return Outcome { name, outcome: r.outcome, interval_cells: 0, exact_cells: r.cells_tested };
    }
    let (ri, re) = positive_auto(&p, b, depth, exact_depth);
    let (outcome, ce) = match re {
        None => (ri.outcome, 0),
        Some(r) => (r.outcome, r.cells_tested),
    };
    Outcome { name, outcome, interval_cells: ri.cells_tested, exact_cells: ce }
}

/// Tests 1 to 4 (and 6) with u exit directions z_1 … z_u.
pub fn verify_u(tr: &Slice, u: usize, depth: usize, exact_depth: usize) -> Vec<Outcome> {
    assert!(u >= 1 && u <= tr.m());
    let pol = tr.polynomials();
    let nv = tr.n;
    let b = box_p(nv);
    let mut out = vec![
        test("D".into(), &pol.det_dphi, &b, depth, exact_depth),
        test("T".into(), &pol.delta[0], &b, depth, exact_depth),
    ];
    for j in 1..nv {
        for s in [1i64, -1] {
            let mut bf = b.clone();
            bf.remove(j);
            let p = al::fixed(&pol.delta[j], j, &Rational::from(s));
            let output = j <= u;
            let sign = if output { s } else { -s };
            let p = al::scale(&p, &Rational::from(sign));
            let name = format!("{}{}{}", if output { "U" } else { "S" }, j, if s > 0 { "+" } else { "-" });
            out.push(test(name, &p, &bf, depth, exact_depth));
        }
    }
    if let Some(c) = &tr.c_min {
        let p = al::difference(&pol.delta[0], &al::scale(&pol.det_dphi, c));
        out.push(test("W_t>=c".into(), &p, &b, depth, exact_depth));
    }
    out
}

pub fn all_proved(r: &[Outcome]) -> bool {
    r.iter().all(|x| x.outcome == Issue::Proved)
}

/// Round faces by blocks (THEORIE-U §6): block U = z_1..z_u, block S = z_{u+1}..z_m, Euclidean balls.
/// Tests on the whole box P = [0,1] × [−1,1]^m (which contains [0,1] × B_U × B_S):
/// - D, T as usual;
/// - FU: Σ_{j≤u} z_j Δ_j + σ_U (1 − |z_U|²) > 0  (so d|z_U|²/dt > 0 on |z_U| = 1: exit);
/// - FS: −Σ_{j>u} z_j Δ_j + σ_S (1 − |z_S|²) > 0 (so d|z_S|²/dt < 0 on |z_S| = 1: entry).
/// σ_U, σ_S arbitrary rationals (S-procedure multipliers, constant): the term vanishes on the sphere.
pub fn verify_round(
    tr: &Slice,
    u: usize,
    sig_u: &Rational,
    sig_s: &Rational,
    depth: usize,
    exact_depth: usize,
) -> Vec<Outcome> {
    let pol = tr.polynomials();
    let nv = tr.n;
    let m = tr.m();
    assert!(u >= 1 && u < m);
    let b = box_p(nv);
    let un = al::constant(nv, Rational::from(1));
    let block = |lo: usize, hi: usize, sign: i64, sig: &Rational| -> al::P {
        let mut s = al::constant(nv, Rational::new());
        let mut r2 = al::constant(nv, Rational::new());
        for j in lo..=hi {
            let zj = al::variable(nv, j);
            s = al::sum_(&s, &al::product_(&zj, &pol.delta[j]));
            r2 = al::sum_(&r2, &al::product_(&zj, &zj));
        }
        al::sum_(&al::scale(&s, &Rational::from(sign)), &al::scale(&al::difference(&un, &r2), sig))
    };
    let fu = block(1, u, 1, sig_u);
    let fs = block(u + 1, m, -1, sig_s);
    vec![
        test("D".into(), &pol.det_dphi, &b, depth, exact_depth),
        test("T".into(), &pol.delta[0], &b, depth, exact_depth),
        test("FU".into(), &fu, &b, depth, exact_depth),
        test("FS".into(), &fs, &b, depth, exact_depth),
    ]
}
