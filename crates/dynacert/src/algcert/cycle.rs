//! Double limit cycles in polynomial radial coordinates. The zero margin is an exact
//! divisibility test. Only strict signs go to the common LP builder, on one box.
//! For a periodic level, ds/dθ = H(s) s A (x²+y²)/(xQ−yP). At a double root r,
//! the second derivative of the return displacement is H''(r) times the integral
//! of the positive factor over one turn. See G-CD in the cycle benchmark.

use super::{names_json, poly_json, rational_box, verdict_json, SPoly};
use crate::bernstein::Prepare;
use crate::lp::{self, Engine, Form, LpProblem, Status};
use crate::poly::{BoxDomain, Poly};
use rug::Rational;
use serde_json::{json, Value};

/// Coefficients in a common tensor degree, so LP columns are added in the same basis.
fn coefficients(p: &SPoly, domain: &BoxDomain, degree: &[usize]) -> Vec<Rational> {
    let mon = p.t.iter().map(|(e, c)| (e.iter().map(|&k| k as usize).collect(), c.clone())).collect::<Vec<_>>();
    let dense = Poly::from_monomials(degree.to_vec(), &mon);
    Prepare::<Rational>::new(&dense).coefficients(domain).c
}

/// A single global Bernstein test. A nonpositive lower bound is inconclusive.
pub fn positive_on_box(p: &SPoly, domain: &BoxDomain) -> Result<(bool, Value), String> {
    if p.nv != domain.len() || domain.iter().any(|(l, h)| l > h) {
        return Err("invalid sign domain".into());
    }
    let dense = p.to_dense(&(0..p.nv).collect::<Vec<_>>());
    let bound = Prepare::<Rational>::new(&dense).coefficients(domain).c.into_iter().min().ok_or("empty tensor")?;
    Ok((bound > 0, json!({"lower":bound.to_string(),"degree":dense.deg,"subdivisions":0})))
}

/// On g ≥ 0, p = (p − u g) + u g. Seek an affine u with both u and p − u g
/// strictly positive. Recheck all LP rows over Q, without using the solver's margin.
pub(super) fn constrained_sign(p: &SPoly, g: &SPoly, domain: &BoxDomain) -> Result<(bool, Value), String> {
    let n = p.nv;
    let basis: Vec<_> = std::iter::once(SPoly::one(n)).chain((0..n).map(|i| SPoly::var(n, i))).collect();
    let degree: Vec<_> = (0..n).map(|i| p.degree_in(i).max(g.degree_in(i) + 1) as usize).collect();
    let affine_degree = vec![1; n];
    let mut constant = coefficients(p, domain, &degree);
    constant.resize(constant.len() + Poly::<Rational>::size(&affine_degree), Rational::new());
    let mut columns = Vec::new();
    let mut l = vec![];
    for (j, m) in basis.iter().enumerate() {
        let mut col = coefficients(&m.mul(g).neg(), domain, &degree);
        col.extend(coefficients(m, domain, &affine_degree));
        for (i, c) in col.iter().enumerate() {
            if c != &0 {
                l.push((i, j, c.to_f64()));
            }
        }
        columns.push(col);
    }
    let problem = LpProblem {
        n_rows: constant.len(),
        n_base: basis.len(),
        l,
        psi: constant.iter().map(Rational::to_f64).collect(),
        c: 0.,
        form: Form::Margin,
    };
    let sol = lp::solve_lp(&problem, Engine::Auto);
    if sol.status != Status::Optimal || sol.primal.len() != basis.len() {
        return Ok((false, json!({"engine":sol.engine,"status":format!("{:?}",sol.status)})));
    }
    let u = sol
        .primal
        .iter()
        .map(|&a| Rational::from_f64(a).ok_or("non-finite LP coefficient"))
        .collect::<Result<Vec<_>, _>>()?;
    for (a, col) in u.iter().zip(columns) {
        for (v, c) in constant.iter_mut().zip(col) {
            *v += a * c;
        }
    }
    let margin = constant.into_iter().min().ok_or("empty LP")?;
    Ok((
        margin > 0,
        json!({"lower":margin.to_string(),"engine":sol.engine,"bound":sol.bound_used,
        "affine_constant_first":u.iter().map(ToString::to_string).collect::<Vec<_>>(),
        "degree":degree,"rows":problem.n_rows,"subdivisions":0}),
    ))
}

/// Verify the annulus and X(S) = S A H(S,λ), uniformly in the optional last parameter.
/// The field and coordinate live in vars, H lives in [s] or [s, vars[2]].
pub fn check_geometry(d: &Value) -> Result<(bool, Value), String> {
    let names = names_json(d, "vars")?;
    let n = names.len();
    if !(2..=3).contains(&n)
        || names.iter().enumerate().any(|(i, name)| name.is_empty() || name == "s" || names[..i].contains(name))
    {
        return Err("vars: two distinct coordinates, optionally one parameter; s is reserved".into());
    }
    let domain = rational_box(&d["box"], n)?;
    let levels = rational_box(&json!([d["levels"]]), 1)?;
    let (a, b) = &levels[0];
    if a <= &0 || a >= b {
        return Err("levels: 0 < lower < upper required".into());
    }
    let s = poly_json(&d["s"], &names)?;
    if s.t.iter().any(|(e, c)| {
        c <= &0 || e[0] % 2 != 0 || e[1] % 2 != 0 || (e[0] == 0 && e[1] == 0) || e.get(2).is_some_and(|&k| k != 0)
    }) {
        return Err("s: positive coefficients, even powers, no constant or parameter".into());
    }
    for (i, (lo, hi)) in domain.iter().enumerate().take(2) {
        let mut e = vec![0; n];
        e[i] = 2;
        let c = s.t.get(&e).ok_or("s: both pure quadratic terms required")?;
        if lo >= &0 || hi <= &0 || Rational::from(lo * lo) * c < *b || Rational::from(hi * hi) * c < *b {
            return Err("box does not enclose levels by the pure quadratic terms".into());
        }
    }
    let p = poly_json(&d["P"], &names)?;
    let q = poly_json(&d["Q"], &names)?;
    let factor = poly_json(&d["factor"], &names)?;
    let mut h_names = vec!["s".to_owned()];
    h_names.extend_from_slice(&names[2..]);
    let h = poly_json(&d["H"], &h_names)?;
    let hs = h.remap(n, &[0, 2][..n - 1]).compose(0, &s);
    let lie = s.deriv(0).mul(&p).add(&s.deriv(1).mul(&q));
    let identity = lie == s.mul(&factor).mul(&hs);
    if !identity {
        return Ok((false, json!({"lie_identity":false})));
    }
    let w = SPoly::var(n, 0).mul(&q).sub(&SPoly::var(n, 1).mul(&p));
    let g = s.sub(&SPoly::constant(n, a.clone()));
    let (ok_a, ar) = constrained_sign(&factor, &g, &domain)?;
    let (ok_w, wr) = constrained_sign(&w, &g, &domain)?;
    Ok((ok_a && ok_w, json!({"lie_identity":true,"factor":ar,"angular_numerator":wr,"levels":d["levels"]})))
}

/// cycle_contact: an isolated double limit cycle and no other cycle contained in the annulus.
pub fn call_json(d: &Value) -> Result<Value, String> {
    if names_json(d, "vars")?.len() != 2 {
        return Err("cycle_contact requires a fixed planar field".into());
    }
    let (ok_geo, geometry) = check_geometry(d)?;
    let h = poly_json(&d["H"], &["s".to_owned()])?;
    let root = crate::input::q(&d["root"])?;
    let range = rational_box(&json!([d["levels"]]), 1)?;
    if root <= range[0].0 || root >= range[0].1 {
        return Err("root must lie strictly inside levels".into());
    }
    let divisor = SPoly::var(1, 0).sub(&SPoly::constant(1, root.clone())).pow(2);
    let (b, rest) = h.divrem_in(&divisor, 0);
    let negative = b.eval(std::slice::from_ref(&root)) < 0;
    let oriented = if negative { b.neg() } else { b.clone() };
    let (strict, sign) = positive_on_box(&oriented, &range)?;
    let ok = ok_geo && rest.is_zero() && strict;
    Ok(verdict_json(
        ok,
        "S=root is a double limit cycle and the only periodic orbit contained in the stated annulus",
        json!({"geometry":geometry,"root":root.to_string(),"square_divides":rest.is_zero(),
               "quotient":b.to_json(&["s".to_owned()]),"oriented_quotient":sign,
               "attracting_side":if !ok {None} else if negative {Some("outer")} else {Some("inner")}}),
    ))
}
