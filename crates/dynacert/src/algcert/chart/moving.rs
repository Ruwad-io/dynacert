//! The change of frame and time is affine in the unknown equilibrium.
//! A minimax LP fits its first jet. Verification retains every power of h.
use super::{coeff, monomials, q, Poly, R};
use crate::lp::{self, Engine, Form, LpProblem, Rules, Status};
use rug::ops::Pow;
use serde_json::{json, Value};

type Field = [Poly; 2];
type Frame = [R; 10];

fn propose(out: &mut Value, f: &Field, l: &(R, R)) -> Result<Frame, String> {
    // Two 2x2 matrices in row order, each followed by a clock coefficient.
    let mut pb = LpProblem { n_rows: 0, n_base: 10, psi: vec![], l: vec![], c: 0., form: Form::Margin };
    for k in 0..2 {
        let cols: Vec<Poly> = (0..4)
            .map(|p| {
                let (a, b) = (p / 2, p % 2);
                let mut v = f[k].deriv(a).mul(&Poly::var(3, b));
                if a == k {
                    v = v.sub(&f[b]);
                }
                v
            })
            .chain(std::iter::once(f[k].clone()))
            .collect();
        for (i, j) in monomials().filter(|(i, j)| i + j > 0) {
            for t in [&l.0, &l.1] {
                for (x, y) in [(1i32, 1i32), (1, -1), (-1, 1), (-1, -1)] {
                    let psi = coeff(&f[k].deriv(0), i, j, t) * x + coeff(&f[k].deriv(1), i, j, t) * y;
                    pb.psi.push(psi.to_f64());
                    for (a, sgn) in [x, y].into_iter().enumerate() {
                        for (b, col) in cols.iter().enumerate() {
                            let v = coeff(col, i, j, t) * sgn;
                            if v != 0 {
                                pb.l.push((pb.n_rows, 5 * a + b, v.to_f64()));
                            }
                        }
                    }
                    pb.n_rows += 1;
                }
            }
        }
    }
    if pb.psi.iter().chain(pb.l.iter().map(|t| &t.2)).any(|x| !x.is_finite()) {
        return Err("nonfinite LP data".into());
    }
    let s = lp::solve_with(&pb, Engine::Auto, &Rules { bound_a: 4., max_doublings: 0, ..Rules::standard() });
    out["lp"] = json!({"engine":s.engine,"fallback":s.fallback,"rows":pb.n_rows,"variables":10});
    if s.status != Status::Optimal || s.primal.len() != 10 || s.primal.iter().any(|x| !x.is_finite()) {
        return Err("no moving frame proposal".into());
    }
    Ok(std::array::from_fn(|i| R::from(((s.primal[i] * 1e7).round() as i64, 10_000_000))))
}

// Expand in x, y, lambda, h_x, h_y. For independent errors keep
// cancellations within each substituted monomial but not across them.
fn expand(f: &Poly, axes: &Field, clock: &Poly, noise: bool) -> Poly {
    let mut sum = Poly::zero(5);
    for (e, v) in &f.t {
        let mut p = axes[0].pow(e[0]).mul(&axes[1].pow(e[1])).mul(&Poly::var(5, 2).pow(e[2])).mul(clock).scale(v);
        if noise {
            for c in p.t.values_mut() {
                c.abs_mut();
            }
        }
        sum = sum.add(&p);
    }
    sum
}

fn estimate(p: &Poly, i: u32, j: u32, r: &R, l: &(R, R)) -> R {
    let endpoint = |t: &R| -> R {
        p.subst(2, t)
            .t
            .into_iter()
            .filter(|(e, _)| e[0] == i && e[1] == j)
            .map(|(e, c)| c.abs() * r.clone().pow(e[3] + e[4]))
            .sum()
    };
    endpoint(&l.0).max(endpoint(&l.1))
}

pub(super) fn verify(
    out: &mut Value,
    input: &Value,
    f: &Field,
    noise: &Field,
    l: &(R, R),
    r: &R,
    tol: &R,
) -> Result<(), String> {
    let a: Frame = if input == "search" {
        propose(out, f, l)?
    } else {
        input
            .as_array()
            .filter(|v| v.len() == 10)
            .ok_or("frame must be search or ten rational coefficients")?
            .iter()
            .map(q)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .unwrap()
    };
    out["frame"] = json!(a.iter().map(ToString::to_string).collect::<Vec<_>>());
    let size = |b: usize| (a[b].clone().abs() + a[5 + b].clone().abs()) * r;
    let norm = (size(0) + size(1)).max(size(2) + size(3));
    let clock_err = size(4);
    out["frame_norm"] = json!(norm.to_string());
    out["clock_error"] = json!(clock_err.to_string());
    if norm >= 1 || clock_err >= 1 {
        out["reason"] = json!("frame or clock is not controlled");
        return Ok(());
    }
    let h = [Poly::var(5, 3), Poly::var(5, 4)];
    let mat = |b: usize| h[0].scale(&a[b]).add(&h[1].scale(&a[b + 5]));
    let apply = |k: usize, x: &Field| x[k].add(&mat(2 * k).mul(&x[0])).add(&mat(2 * k + 1).mul(&x[1]));
    let x = [Poly::var(5, 0), Poly::var(5, 1)];
    let axes = std::array::from_fn(|k| apply(k, &x).add(&h[k]));
    let clock = Poly::one(5).add(&mat(4));
    let lift = std::array::from_fn(|k| expand(&f[k], &x, &Poly::one(5), false));
    let mut worst = R::new();
    let mut rows = vec![];
    let gain = (R::from(1) - norm).recip();
    for k in 0..2 {
        let defect = expand(&f[k], &axes, &clock, false).sub(&apply(k, &lift));
        let err = expand(&noise[k], &axes, &clock, true);
        for (i, j) in monomials().filter(|(i, j)| i + j > 0) {
            let v = estimate(&defect, i, j, r, l) + estimate(&err, i, j, r, l);
            worst = worst.max(v.clone());
            rows.push(json!([k, i, j, v.to_string()]));
        }
    }
    worst *= &gain;
    out["residual_bounds"] = json!(rows);
    out["inverse_bound"] = json!(gain.to_string());
    out["frame_worst"] = json!(worst.to_string());
    out["proved"] = json!(worst <= *tol);
    Ok(())
}
