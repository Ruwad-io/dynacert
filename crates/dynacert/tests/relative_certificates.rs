//! Tests of the modules scale, gluing and witness (THEORIE-RZ).
//! Each example is a test: no equation name in the module code.
mod common;
use common::call;
use dynacert::gluing::{self, Segment, Sense};
use dynacert::poly::Poly;
use dynacert::scale;
use dynacert::verdict::{positive_auto, Issue};
use dynacert::witness::{self, Sparse, SparseSystem};
use rug::{Integer, Rational};
use serde_json::json;

fn r(s: &str) -> Rational {
    s.parse().unwrap()
}

// ---------------- scale ----------------

/// Φ = 2(x⁴ + y⁴) = ∇g·V for V = (y − x³, −x − y³), g = −(x² + y²)… up to sign: Φ vanishes at the origin.
/// The absolute judge fails (exact witness Φ(0) = 0); the relative certificate (order 4) succeeds and stops at the
/// principal part (the remainder is zero).
#[test]
fn absolute_then_relative_floor() {
    let phi = Poly::from_monomials(vec![4, 4], &[(vec![4, 0], r("2")), (vec![0, 4], r("2"))]);
    let b = vec![(r("-1"), r("1")), (r("-1"), r("1"))];
    let (ri, re) = positive_auto(&phi, &b, 10, 4);
    let outcome = re.map_or(ri.outcome, |x| x.outcome);
    assert!(matches!(outcome, Issue::False { .. }), "the absolute judge must fail: {outcome:?}");
    let rap = scale::certify(&phi, &[1, 1], &r("1"), 12, 4).unwrap();
    assert_eq!(rap.order, 4);
    assert!(rap.proved);
    assert!(rap.charts.iter().all(|c| c.outcome == Issue::Proved && c.stop));
    assert!(rap.charts.iter().all(|c| c.principal_margin == r("2")));
}

/// Φ = x² + y⁴ + x y³: the homogeneous blow-up fails (principal part X², zero on the divisor); the weights
/// (2, 1) from the structure (Newton polygon) succeed: principal part x² + y⁴, remainder ± s·X.
#[test]
fn quasi_homogeneous_weights() {
    let phi = Poly::from_monomials(vec![2, 4], &[(vec![2, 0], r("1")), (vec![0, 4], r("1")), (vec![1, 3], r("1"))]);
    let homog = scale::certify(&phi, &[1, 1], &r("1/2"), 12, 4).unwrap();
    assert_eq!(homog.order, 2);
    assert!(!homog.charts.iter().all(|c| c.stop), "the homogeneous case must not stop at the principal part");
    let weight_ = scale::certify(&phi, &[2, 1], &r("1/2"), 12, 4).unwrap();
    assert_eq!(weight_.order, 4);
    assert!(weight_.proved, "{:?}", weight_.charts);
}

#[test]
fn scale_through_api() {
    let d = json!({"poly": {"deg": [2, 4], "monomials": [[[2, 0], "1"], [[0, 4], "1"], [[1, 3], "1"]]}, "weights": [2, 1], "s0": "1/2"});
    let v = call("scale", &d).unwrap();
    assert_eq!(v["order"], 4);
    assert_eq!(v["proved"], true);
}

// ---------------- witness ----------------

#[test]
fn continued_fraction_rounding() {
    assert_eq!(witness::nearest_rational(std::f64::consts::PI, &Integer::from(1000)), r("355/113"));
    assert_eq!(witness::nearest_rational(-0.5, &Integer::from(10)), r("-1/2"));
    assert_eq!(witness::nearest_rational(0.1, &Integer::from(100)), r("1/10"));
}

#[test]
fn krawczyk_circle_and_diagonal() {
    // x² + y² − 1 = 0, x − y = 0: unique zero near (1/√2, 1/√2); sign of x: +
    let f1 = Sparse { n: 2, mon: vec![(vec![2, 0], r("1")), (vec![0, 2], r("1")), (vec![0, 0], r("-1"))] };
    let f2 = Sparse { n: 2, mon: vec![(vec![1, 0], r("1")), (vec![0, 1], r("-1"))] };
    let sx = Sparse { n: 2, mon: vec![(vec![1, 0], r("1"))] };
    let s = SparseSystem(vec![f1, f2]);
    let m = vec![Rational::from_f64(std::f64::consts::FRAC_1_SQRT_2).unwrap(); 2];
    let rap = witness::krawczyk(&s, &m, None, None, &[sx], &witness::Rules::standard()).unwrap();
    assert!(rap.proved, "{rap:?}");
    assert_eq!(rap.signs, vec![1]);
    // a bad point (far from the zero) is not proved with a small radius
    let far = vec![r("1/2"), r("1/2")];
    let rap2 = witness::krawczyk_test(
        &SparseSystem(s.0.clone()),
        &far,
        &[r("1/1000"), r("1/1000")],
        &[vec![r("1"), r("1")], vec![r("1"), r("-1")]],
        &[],
    );
    assert!(!rap2.proved);
}

/// The same system without exact evaluation: F(m) is known only in floating-point intervals.
struct WithoutExact(SparseSystem);
impl witness::System for WithoutExact {
    fn dim(&self) -> usize {
        self.0.dim()
    }
    fn evaluate(&self, x: &[dynacert::arith::Iv]) -> Vec<witness::IvGrad> {
        self.0.evaluate(x)
    }
}

/// f = (x² − 2) + 10⁸ (x² − 2)²: simple root √2, f′ ≈ 2.8 but f″ ≈ 1.6e9. In doubles, F(m) carries an absolute
/// error ≈ 1e8 × ulp (cancellation of large terms): this needs r ≳ 1e-8, while the curvature needs r ≲ 1e-9.
/// No radius window: the floating-point judge fails. With exact F(m) (rational point), the floor disappears.
#[test]
fn krawczyk_float_floor_removed_by_exact_f() {
    let f =
        Sparse { n: 1, mon: vec![(vec![4], r("100000000")), (vec![2], r("-399999999")), (vec![0], r("399999998"))] };
    let sx = Sparse { n: 1, mon: vec![(vec![1], r("1"))] };
    let m = vec![Rational::from_f64(std::f64::consts::SQRT_2).unwrap()];
    let rules = witness::Rules::standard();
    let float = witness::krawczyk(
        &WithoutExact(SparseSystem(vec![f.clone()])),
        &m,
        None,
        None,
        std::slice::from_ref(&sx),
        &rules,
    );
    assert!(!float.unwrap().proved, "the floating-point judge should not conclude");
    let rap = witness::krawczyk(&SparseSystem(vec![f]), &m, None, None, &[sx], &rules).unwrap();
    assert!(rap.proved, "{rap:?}");
    assert_eq!(rap.signs, vec![1]);
}

#[test]
fn krawczyk_through_api() {
    let d = json!({"judge": "krawczyk", "m": ["7071067811865476/10000000000000000", "7071067811865476/10000000000000000"],
        "system": [[[[2, 0], "1"], [[0, 2], "1"], [[0, 0], "-1"]], [[[1, 0], "1"], [[0, 1], "-1"]]],
        "signs": [[[[0, 1], "-1"]]]});
    let v = call("witness", &d).unwrap();
    assert_eq!(v["outcome"], "proved");
    assert_eq!(v["signs"][0], -1);
}

#[test]
fn exact_affine_projection() {
    // LP dual: weights ≥ 0 summing to 1, with Lᵀ y = 0 for L = (1, −1, 0) as a column: y0 = y1
    let d = json!({"judge": "affine", "w": [0.3333333, 0.3333334, 0.3333333],
        "a": [["1", "1", "1"], ["1", "-1", "0"]], "b": ["1", "0"], "positives": [0, 1, 2]});
    let v = call("witness", &d).unwrap();
    assert_eq!(v["outcome"], "proved", "{v}");
    let w: Vec<Rational> = v["w"].as_array().unwrap().iter().map(|x| r(x.as_str().unwrap())).collect();
    assert_eq!(Rational::from(&w[0] + &w[1]) + &w[2], r("1"));
    assert_eq!(w[0], w[1]);
    // inconsistent
    let d2 = json!({"judge": "affine", "w": [0.5, 0.5], "a": [["1", "1"], ["2", "2"]], "b": ["1", "3"]});
    assert_eq!(call("witness", &d2).unwrap()["outcome"], "not_concluded");
}

// ---------------- gluing ----------------

/// Polygon with vertices r·((1 − t²), 2t)/(1 + t²), t rational (exact points of a circle), plus (−r, 0).
fn circle_polygon(radius: &Rational) -> Vec<(Rational, Rational)> {
    let ts =
        ["-8", "-4", "-2", "-3/2", "-1", "-3/4", "-1/2", "-1/4", "0", "1/4", "1/2", "3/4", "1", "3/2", "2", "4", "8"];
    let mut v: Vec<(Rational, Rational)> = ts
        .iter()
        .map(|t| {
            let t = r(t);
            let d = Rational::from(1) + Rational::from(&t * &t);
            (Rational::from(1) - Rational::from(&t * &t)) * radius.clone() / d.clone()
        })
        .zip(ts.iter().map(|t| {
            let t = r(t);
            let d = Rational::from(1) + Rational::from(&t * &t);
            Rational::from(2) * t * radius.clone() / d
        }))
        .collect();
    v.push((Rational::from(-radius), Rational::new()));
    v
}

/// Field with limit cycle r = 1: ẋ = −y + x(1 − x² − y²), ẏ = x + y(1 − x² − y²).
fn field_cycle() -> (gluing::Sparse2, gluing::Sparse2) {
    let p = vec![((0, 1), r("-1")), ((1, 0), r("1")), ((3, 0), r("-1")), ((1, 2), r("-1"))];
    let q = vec![((1, 0), r("1")), ((0, 1), r("1")), ((2, 1), r("-1")), ((0, 3), r("-1"))];
    (p, q)
}

#[test]
fn contact_free_polygons_and_graph() {
    let (p, q) = field_cycle();
    // polygon vertices counter-clockwise (increasing angle): order check
    let int = circle_polygon(&r("1/2"));
    let ext = circle_polygon(&r("2"));
    assert_eq!(gluing::transverse_polygon(&p, &q, &int, 30, 6).unwrap(), Sense::Exiting);
    assert_eq!(gluing::transverse_polygon(&p, &q, &ext, 30, 6).unwrap(), Sense::Entering);
    // a square centred at 0 has contacts with this field (rotation dominates on its edges)
    let square = vec![(r("-1/2"), r("-1/2")), (r("1/2"), r("-1/2")), (r("1/2"), r("1/2")), (r("-1/2"), r("1/2"))];
    assert!(gluing::transverse_polygon(&p, &q, &square, 30, 6).is_err());
    // zones: disc (0 cycles), annulus (1), bounded exterior (0); allowed passages: disc → annulus, exterior → annulus
    let zones = vec![
        gluing::Zone { name: "disc".into(), kind: "block".into(), bound: Some(0) },
        gluing::Zone { name: "ring".into(), kind: "return_map".into(), bound: Some(1) },
        gluing::Zone { name: "outside".into(), kind: "dulac".into(), bound: Some(0) },
    ];
    let comps = gluing::components(3, &[(0, 1), (2, 1)]);
    assert!(comps.iter().all(|c| c.trivial));
    assert_eq!(gluing::total(&zones, &comps), Some(1));
    // a loop (passage annulus → annulus through the non-excluded transit) makes the total unknown
    let comps2 = gluing::components(3, &[(0, 1), (2, 1), (1, 1)]);
    assert_eq!(gluing::total(&zones, &comps2), None);
}

#[test]
fn section_and_confinement_junctions() {
    let segments = vec![
        Segment { lo: r("0"), hi: r("1/10"), count: 1, sign_lo: 0, sign_hi: -1 },
        Segment { lo: r("1/10"), hi: r("1/5"), count: 1, sign_lo: -1, sign_hi: 1 },
    ];
    assert_eq!(gluing::section_junction(&segments, &r("0"), &r("1/5")), Ok(2));
    let bad_ = vec![segments[0].clone(), Segment { sign_lo: 1, ..segments[1].clone() }];
    assert!(gluing::section_junction(&bad_, &r("0"), &r("1/5")).is_err());
    let hole = vec![segments[0].clone(), Segment { lo: r("1/9"), ..segments[1].clone() }];
    assert!(gluing::section_junction(&hole, &r("0"), &r("1/5")).is_err());
    // C = 7/100: e^{2πC} ≈ 1.553
    assert!(gluing::confinement_junction(&r("7/100"), &r("1/10"), &r("1/5"), &r("6/100"), &r("32/100")).is_ok());
    assert!(gluing::confinement_junction(&r("7/100"), &r("1/10"), &r("1/5"), &r("7/100"), &r("32/100")).is_err());
}

#[test]
fn gluing_through_api() {
    let d = json!({
        "zones": [{"name": "disc", "kind": "wall", "bound": 1}, {"name": "ring", "kind": "return_map", "bound": 1},
                  {"name": "outside", "kind": "dulac", "bound": 0}],
        "arcs": [[0, 1], [2, 1]],
        "junctions": [{"kind": "confinement", "c": "7/100", "r_min": "1/10", "r_max": "1/5", "segment": ["6/100", "32/100"]}]
    });
    let v = call("gluing", &d).unwrap();
    assert_eq!(v["total"], 2);
    assert_eq!(v["junctions"][0]["outcome"], "proved");
}
