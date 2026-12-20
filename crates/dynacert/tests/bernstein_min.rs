//! "min" judge of the theorem box (dynacert::bernstein::min_json): known exact values.
mod common;
use serde_json::json;

fn min(e: serde_json::Value) -> String {
    dynacert::bernstein::min_json(&e).unwrap()["min"].as_str().unwrap().to_string()
}

#[test]
fn exact_corner() {
    // p = x + y on [1, 2]²: minimum 2, attained at the corner (1, 1)
    let e = json!({"depth": 3, "polys": [{"deg": [1, 1], "monomials": [[[1, 0], "1"], [[0, 1], "1"]]}],
                   "cells": [[["1", "2"], ["1", "2"]]]});
    assert_eq!(min(e), "2");
}

#[test]
fn lower_bound_and_pairs() {
    // p = (x − 1/2)² = x² − x + 1/4 on [0, 1]²: the subdivided bound is ≤ 0 = min p, and > −1/4
    let p = json!({"deg": [2, 0], "monomials": [[[2, 0], "1"], [[1, 0], "-1"], [[0, 0], "1/4"]]});
    let q = json!({"deg": [1, 0], "monomials": [[[0, 0], "5"]]});
    let e = json!({"depth": 4, "polys": [p, q], "cells": [[["0", "1"], ["0", "1"]], [["2", "3"], ["0", "1"]]],
                   "pairs": [[0, 0], [1, 1]]});
    let m = rug::Rational::from(rug::Rational::parse(min(e)).unwrap());
    assert!(m <= 0 && m > rug::Rational::from((-1, 4)));
    // the pair (0, 1) alone: p ≥ 9/4 on [2, 3], corner bound attained
    let e = json!({"depth": 4, "polys": [p_clone()], "cells": [[["2", "3"], ["0", "1"]]]});
    assert_eq!(min(e), "9/4");
}

fn p_clone() -> serde_json::Value {
    json!({"deg": [2, 0], "monomials": [[[2, 0], "1"], [[1, 0], "-1"], [[0, 0], "1/4"]]})
}

/// On real stage-0 inputs (CE-A, double well, van der Pol N = 64), the command
/// "min" of dynacert::api returns exactly the frozen margin t computed by the former Python judge (min_exact, Fraction).
#[test]
fn same_as_frozen_certificates() {
    let s =
        std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/min_bernstein_geles.json")).unwrap();
    let case: Vec<serde_json::Value> = serde_json::from_str(&s).unwrap();
    assert_eq!(case.len(), 3);
    for c in &case {
        let r = common::call("min", &c["input"]).unwrap();
        let a = rug::Rational::from(rug::Rational::parse(r["min"].as_str().unwrap()).unwrap());
        let b = rug::Rational::from(rug::Rational::parse(c["t_frozen"].as_str().unwrap()).unwrap());
        assert_eq!(a, b, "{}", c["source"]);
    }
}
