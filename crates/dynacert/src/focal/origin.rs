//! Slope of a periodic branch inside a small disk, for a unit rotation
//! plus a radial linear parameter and fixed quadratic/cubic terms.
//! This is conditional on a periodic orbit contained in the disk.
//! No existence, confinement, or global count is inferred.
use super::{complex_form, focal_form, Dual, Field, QI};
use crate::api::{affine_terms, q};
use rug::{ops::Pow, Rational as R};
use serde_json::{json, Value};

fn norm(row: &[Dual<QI>]) -> R {
    row.iter().map(|z| z.v.re.clone().abs() + z.v.im.clone().abs()).sum()
}

// Outward display only. All decisions use the exact, unrounded rationals.
fn upper(q: &R) -> String {
    ((q.clone() * 1_000_000u32).ceil() / 1_000_000u32).to_string()
}

pub(super) fn rotation(input: &Value) -> Result<[Vec<(usize, usize, QI)>; 2], String> {
    let mut field = [vec![], vec![]];
    for (axis, name) in ["P", "Q"].iter().enumerate() {
        let mut linear = [R::new(), R::new()];
        let mut slope = [R::new(), R::new()];
        for ((i, j), a, b) in affine_terms(&input[*name])? {
            match i + j {
                1 => {
                    linear[j] += a;
                    slope[j] += b;
                }
                2 | 3 if b == 0 => field[axis].push((i, j, QI::from_rat(&a).ok_or("rational coefficient")?)),
                _ => return Err("only fixed quadratic/cubic nonlinearities allowed".into()),
            }
        }
        if linear[axis] != 0
            || linear[1 - axis] != (if axis == 0 { -1 } else { 1 })
            || slope[axis] != 1
            || slope[1 - axis] != 0
        {
            return Err("linear part must be the unit rotation plus lambda times identity".into());
        }
    }
    Ok(field)
}

pub(crate) fn call(input: &Value) -> Result<Value, String> {
    if input["m"] != 1 || input.get("coefficient_radius").map(q).transpose()?.is_some_and(|x| x != 0) {
        return Err("one radial parameter and no coefficient perturbation required".into());
    }
    let radius = q(&input["radius"])?;
    if radius <= 0 {
        return Err("positive disk radius required".into());
    }
    let field = rotation(input)?;
    let unresolved = |reason: &str| Ok(json!({"proved":false,"reason":reason}));
    let Some(c) = complex_form(&field[0], &field[1], &[]) else {
        return unresolved("linear field");
    };
    // Same degree 40 polynomial as the local potential used in return_branch.
    let (values, h) = focal_form(&c, 0, 19).ok_or("focal recurrence")?;
    let n = h.len() - 1;
    let Some(j) = values.iter().position(|v| !v.v.is_zero()) else {
        return unresolved("no leading focal term");
    };
    if values.iter().any(|a| a.v.re != 0) {
        return Err("non-real radial residual".into());
    }
    let m = 2 * j + 4;
    let leading = -values[j].v.im.clone(); // the recurrence divided time by i
    let mut s = [R::new(), R::new(), R::new()];
    let mut t = [R::new(), R::new()];
    let mut w = [R::new(), R::new()];
    let accumulate = |row: &mut [R], a: R, e: usize| {
        let mut v = a * radius.clone().pow(e as u32);
        for b in row {
            *b += &v;
            v *= e;
        }
    };
    for (k, row) in h.iter().enumerate().skip(2) {
        if row.iter().zip(row.iter().rev()).any(|(a, b)| a.v.conj() != b.v) {
            return Err("non-real potential".into());
        }
        if k > 2 {
            accumulate(&mut s, norm(row), k - 2);
        }
    }
    for (i, v) in values.iter().enumerate().skip(j + 1) {
        accumulate(&mut t, v.v.im.clone().abs(), 2 * i + 4 - m);
    }
    for (d, row) in c.iter().enumerate().skip(2) {
        let size = norm(row);
        accumulate(&mut w, size.clone(), d - 1);
        // H_k contributes degree k+d-1, with total derivative weight k
        // for its two complex partials. Include both unbalanced degrees.
        for k in n + 2 - d..=n {
            accumulate(&mut t, norm(&h[k]) * &size * k, k + d - 1 - m);
        }
    }
    for v in &mut t {
        *v /= leading.clone().abs();
    }
    // E = r d/dr. H=r²h, W=angle speed, X_0 H=leading*r^m*(1+u).
    // s,t,w bound h-1,u,W-1 and their successive E derivatives.
    if s[0] >= 1 || t[0] >= 1 || w[0] >= 1 {
        return unresolved("positivity");
    }
    let b = s[1].clone() / (R::from(1) - &s[0]);
    let min_p = R::from(2) - &b;
    if min_p <= 0 {
        return unresolved("radial potential derivative");
    }
    let max_p = R::from(2) + &b;
    let dp = s[2].clone() / (R::from(1) - &s[0]) + b.clone().square();
    let dw = w[1].clone() / (R::from(1) - &w[0]);
    // z=log H, p=E log H. Then z'=lambda*A+sign(leading)*B,
    // A=p/W>0 and B=|X_0 H|/(HW)>0. Compare log derivatives in z.
    let a_hi = (dp / &min_p + &dw) / min_p;
    let raw = R::from(m - 2) - t[1].clone() / (R::from(1) - &t[0]) - dw - b;
    if raw <= 0 {
        return unresolved("radial growth");
    }
    let b_lo = raw / max_p;
    if a_hi >= b_lo {
        return unresolved("slope separation");
    }
    Ok(json!({
        "proved":true, "radius":radius.to_string(),"degree":n,"leading_degree":m,
        "leading":leading.to_string(),"coefficient_radius":0,
        "potential_bounds":s.each_ref().map(upper),"residual_bounds":t.each_ref().map(upper),
        "angular_bounds":w.each_ref().map(upper),
        "log_a_upper":upper(&a_hi),"log_b_lower":(-(-b_lo*1_000_000u32).ceil()/1_000_000u32).to_string(),
        "slope_sign":if leading<0 {1}else{-1},
        "stability":if leading<0 {"attracting"}else{"repelling"},
        "hypothesis":"Nonconstant periodic orbit entirely contained in the closed disk. No existence assertion."
    }))
}
