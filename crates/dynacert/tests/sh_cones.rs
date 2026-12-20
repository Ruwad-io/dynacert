//! Tests of sh_cones (THEORIE-SH, Lemma SH-Kτ): cone field over a cell cover, time-τ version.
use dynacert::arith::Iv;
use dynacert::sh_cells::{field_iv, parse_field};
use dynacert::sh_cones::{adjoint_field, enclose_psi, image, image_cell, Chart};
use rug::Rational;
use serde_json::json;

fn identity() -> Chart {
    Chart::from_rows(&std::array::from_fn(|i| std::array::from_fn(|j| Rational::from((i == j) as i32)))).unwrap()
}

/// Linear saddle X = (x, −y, −2z): Inv = {0}, E^cu = span(e_x, e_y) (rates 1, −1) dominates E^s = e_z (rate −2).
/// Normal e_z, read in the chart whose first coordinate is n_z.
fn saddle(chart: serde_json::Value, start: serde_json::Value) -> serde_json::Value {
    let field = json!([[[[1, 0, 0], "1"]], [[[0, 1, 0], "-1"]], [[[0, 0, 1], "-2"]]]);
    let cover = dynacert::sh_cells::call_json(&json!({
        "field": field, "box": [["-1", "1"], ["-1", "1"], ["-1", "1"]], "h0": "1/2", "levels": 0, "tau": "1"
    }))
    .unwrap();
    json!({"field": field, "tau": "1/4", "grid": cover["grid"], "cells": cover["cells"], "start": start, "chart": chart})
}

#[test]
fn saddle_cones_are_proved_in_the_right_chart() {
    let chart = json!([["0", "0", "1"], ["1", "0", "0"], ["0", "1", "0"]]);
    let s = dynacert::sh_cones::call_json(&saddle(chart, json!([[-0.5, 0.5], [-0.5, 0.5]]))).unwrap();
    assert_eq!(s["verdict"], "proved", "{s}");
}

#[test]
fn saddle_cones_fail_when_the_chart_misses_the_plane() {
    // identity chart: normal e_z has n_x = 0, the cone cannot sit in the chart around it
    let chart = json!([["1", "0", "0"], ["0", "1", "0"], ["0", "0", "1"]]);
    let s = dynacert::sh_cones::call_json(&saddle(chart, json!([[-0.5, 0.5], [-0.5, 0.5]]))).unwrap();
    assert_ne!(s["verdict"], "proved", "{s}");
}

#[test]
fn affine_and_matrix_images_agree_on_lorenz_cells() {
    let f = parse_field(&json!([
        [[[0, 1, 0], "10"], [[1, 0, 0], "-10"]],
        [[[1, 0, 0], "28"], [[0, 1, 0], "-1"], [[1, 0, 1], "-1"]],
        [[[1, 1, 0], "1"], [[0, 0, 1], "-8/3"]]
    ]))
    .unwrap();
    let adj = field_iv(&adjoint_field(&f));
    for (x, y, z) in [(0.0, 0.0, 0.0), (-10.0, -10.0, 28.0), (5.0, 8.0, 20.0)] {
        let bx: Vec<(Rational, Rational)> = [x, y, z]
            .iter()
            .map(|&c: &f64| (Rational::from_f64(c).unwrap(), Rational::from_f64(c + 0.25).unwrap()))
            .collect();
        let p = enclose_psi(&adj, &bx, &Iv { lo: 0.1, hi: 0.1 }).unwrap();
        let b = [Iv { lo: -0.6, hi: -0.4 }, Iv { lo: -0.1, hi: 0.1 }];
        let m = image(&p.end, &b, 4).unwrap();
        let a = image_cell(&p, &identity(), &b, 4).unwrap();
        for k in 0..2 {
            assert!(a[k].lo <= a[k].hi && a[k].lo >= m[k].lo && a[k].hi <= m[k].hi, "{a:?} ⊄ {m:?}");
        }
    }
}

#[test]
fn pruning_empties_the_saddle_once_the_origin_is_excluded() {
    // Inv = {0}: once the cells near 0 are removed, no cell has both a predecessor and a successor for ever
    let chart = json!([["0", "0", "1"], ["1", "0", "0"], ["0", "1", "0"]]);
    let mut d = saddle(chart, json!([[-0.5, 0.5], [-0.5, 0.5]]));
    d["exclude"] = json!([[["-1/10", "1/10"], ["-1/10", "1/10"], ["-1/10", "1/10"]]]);
    let s = dynacert::sh_cones::call_json(&d).unwrap();
    assert_eq!(s["cells_kept"], 0, "{s}");
    assert!(s["cells_cover"].as_u64().unwrap() > 0, "{s}");
}
