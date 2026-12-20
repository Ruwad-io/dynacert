//! Tests of the single LP builder (INTERFACE-LP §5).
mod common;
use dynacert::lp::{dual_residual, solve_lp, Engine, Form, LpProblem, Status};

/// Swap of two points: T(0) = 1, T(1) = 0, ψ = (1, 3), L φ = φ∘T − φ. Only invariant measure: (½, ½),
/// hence c* = 2; the primal margin equals 2 − c (a₁ − a₀ = 1), the dual is (½, ½).
fn swap_(c: f64) -> LpProblem {
    LpProblem {
        n_rows: 2,
        n_base: 2,
        l: vec![(0, 0, -1.0), (0, 1, 1.0), (1, 1, -1.0), (1, 0, 1.0)],
        psi: vec![1.0, 3.0],
        c,
        form: Form::Margin,
    }
}

#[test]
fn margin_toy_and_dual() {
    for (c, mo) in [0.0, 1.5, 2.0, 3.0].iter().flat_map(|&c| [(c, Engine::Highs), (c, Engine::Clarabel)]) {
        let s = solve_lp(&swap_(c), mo);
        assert_eq!(s.status, Status::Optimal);
        assert!((s.margin - (2.0 - c)).abs() < 1e-7, "margin {} for c = {}", s.margin, c);
        assert!((s.dual[0] - 0.5).abs() < 1e-7 && (s.dual[1] - 0.5).abs() < 1e-7, "dual {:?}", s.dual);
        // corrected test 3 (INTERFACE-LP §5): y ≥ 0, Σ y = 1; box inactive here, so Lᵀy ≈ 0 and defect ≈ 0
        let (r, mn) = dual_residual(&swap_(c), &s.dual);
        assert!(r < 1e-7 && mn > -1e-9 && (s.dual.iter().sum::<f64>() - 1.0).abs() < 1e-7, "{:?}", mo);
        assert!(s.defect < 1e-7 && s.bound_used == 1.0);
    }
}

#[test]
fn elastic_toy() {
    // c = 3 > c*: no wall; the smallest total violation for δ = 0 is 2 (mean: 2 rows × (3 − 2)).
    let mut p = swap_(3.0);
    p.form = Form::Elastic { delta: 0.0, cell: vec![0, 1], n_cells: 2 };
    let s = solve_lp(&p, Engine::Auto);
    assert_eq!(s.status, Status::Optimal);
    assert!((s.margin - 2.0).abs() < 1e-7, "Σ s = {}", s.margin);
    // c = 1 < c*: wall, zero violation
    let mut p = swap_(1.0);
    p.form = Form::Elastic { delta: 0.0, cell: vec![0, 1], n_cells: 2 };
    assert!(solve_lp(&p, Engine::Auto).margin.abs() < 1e-7);
}

#[test]
fn invalid_input_refused() {
    let mut p = swap_(0.0);
    p.l.push((5, 0, 1.0));
    assert!(matches!(solve_lp(&p, Engine::Auto).status, Status::Failure(_)));
}

/// Active box: ψ = (1, 3) with L = 10 × swap; c = 0. Without a box, sup t = +∞ does not occur here (the two rows
/// have opposite signs in a₁ − a₀): margin = 2, a₁ − a₀ = 1/10, box inactive. We force activity by shrinking the
/// initial box (doubling rule): final defect ≤ threshold, kept radius ≥ 1/10.
#[test]
fn box_doublings() {
    use dynacert::lp::{solve_with, Rules};
    let mut p = swap_(0.0);
    p.l = vec![(0, 0, -10.0), (0, 1, 10.0), (1, 1, -10.0), (1, 0, 10.0)];
    let mut r = Rules::standard();
    r.bound_a = 1.0 / 64.0;
    for mo in [Engine::Highs, Engine::Clarabel] {
        let s = solve_with(&p, mo, &r);
        assert_eq!(s.status, Status::Optimal);
        assert!((s.margin - 2.0).abs() < 1e-6, "{:?} margin {}", mo, s.margin);
        assert!(s.defect <= 1e-8 && s.bound_used >= 1.0 / 20.0, "{:?} defect {} bound {}", mo, s.defect, s.bound_used);
        // identity Lᵀy + z = 0 returned by the engine
        let (lt, _) = dual_residual(&p, &s.dual);
        assert!(lt < 1e-6);
    }
}

/// Real case where HiGHS fails (status Unknown): the bounded division V6 of H(3), 4752 columns, 10868 rows, S = 10
/// (built by pistes/hilbert-h3/code/division_lp.py). `Engine::Auto` must fall back to Clarabel and find the
/// division (margin ≈ 0). The "engine" key of the JSON door selects the engine.
#[test]
fn auto_falls_back_to_clarabel_on_h3_v6() {
    let Some(path) = common::data_root("hilbert-h3/sorties/lp/division_v6_S10.json") else { return };
    let d: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let p = dynacert::lp::from_json(&d).unwrap();
    assert!(matches!(solve_lp(&p, Engine::Highs).status, Status::Failure(_)), "HiGHS now solves V6: update this test");
    let s = solve_lp(&p, Engine::Auto);
    assert_eq!((s.status.clone(), s.engine), (Status::Optimal, "clarabel"));
    assert!(s.fallback.as_deref().is_some_and(|f| f.starts_with("highs:")), "{:?}", s.fallback);
    assert!(s.margin > -1e-7, "margin {}", s.margin);
    let mut d2 = d.clone();
    d2["engine"] = "clarabel".into();
    let o = dynacert::lp::call_json(&d2).unwrap();
    assert_eq!((o["status"].as_str(), o["engine"].as_str()), (Some("optimal"), Some("clarabel")));
    assert!(o["fallback"].is_null());
}
