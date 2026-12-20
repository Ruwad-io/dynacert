//! Exact global count from a Darboux product of separated circles.
//! K = sign * weight(parameters) * linear(x,y)^2. A nontrivial orbit
//! cannot be contained in a line, so the integral of K has strict sign.
use super::{cycle::positive_on_box, names_json, poly_json, rational_box, SPoly};
use crate::api::q;
use rug::{ops::Pow, Rational as R};
use serde_json::{json, Value};

pub(crate) fn call(d: &Value) -> Result<Value, String> {
    let names = names_json(d, "vars")?;
    let n = names.len();
    if n < 2
        || names.iter().enumerate().any(|(i, x)| {
            x.is_empty()
                || x.as_bytes()[0].is_ascii_digit()
                || !x.bytes().all(|v| v.is_ascii_alphanumeric() || v == b'_')
                || names[..i].contains(x)
        })
    {
        return Err("distinct variables, first two spatial".into());
    }
    let poly = |v: &Value| poly_json(v, &names);
    let constant = |r| SPoly::constant(n, r);
    let param = |v: &Value| -> Result<SPoly, String> {
        let p = poly(v)?;
        if p.degree_in(0) > 0 || p.degree_in(1) > 0 {
            return Err("expected parameter polynomial".into());
        }
        Ok(p)
    };
    let mut box_ = vec![(R::new(), R::new()); 2];
    box_.extend(rational_box(&d["box"], n - 2)?);
    let (p, v) = (poly(&d["P"])?, poly(&d["Q"])?);
    let weight = param(&d["weight"])?;
    let linear = poly(&d["linear"])?;
    if linear.is_zero() || linear.t.keys().any(|e| e[0].saturating_add(e[1]) > 1 || e[2..].iter().any(|j| *j != 0)) {
        return Err("nonzero fixed affine linear form required".into());
    }
    let sign = match d["sign"].as_i64() {
        Some(s @ (1 | -1)) => s,
        _ => return Err("expected sign 1 or -1".into()),
    };
    let fail = |s: &str| Ok(json!({"proved":false,"reason":s}));
    let (ok, bound) = positive_on_box(&weight, &box_)?;
    if !ok {
        return fail("weight");
    }
    let circles = d["circles"].as_array().filter(|a| !a.is_empty()).ok_or("circles required")?;
    let mut product = SPoly::one(n);
    let mut limits = vec![];
    let mut disks: Vec<(R, R, R)> = vec![];
    for c in circles {
        if c["center"].as_array().map(Vec::len) != Some(2) {
            return Err("circle center must have two coordinates".into());
        }
        let (u, w, r) = (q(&c["center"][0])?, q(&c["center"][1])?, q(&c["extent"])?);
        if r <= 0 {
            return Err("positive extent required".into());
        }
        for (a, b, t) in &disks {
            if R::from(&u - a).pow(2u32) + R::from(&w - b).pow(2u32) <= R::from(&r + t).pow(2u32) {
                return fail("disks not strictly separated");
            }
        }
        let squared = param(&c["radius_squared"])?;
        let (pos, lb) = positive_on_box(&squared, &box_)?;
        let (inside, ub) = positive_on_box(&constant(r.clone().pow(2u32)).sub(&squared), &box_)?;
        if !pos || !inside {
            return fail("radius bounds");
        }
        let x = SPoly::var(n, 0).sub(&constant(u.clone()));
        let y = SPoly::var(n, 1).sub(&constant(w.clone()));
        let h = x.pow(2).add(&y.pow(2)).sub(&squared);
        let speed = poly(&c["angular"])?;
        let diff = x.mul(&v).sub(&y.mul(&p)).sub(&speed.mul(&squared));
        if !diff.divrem_in(&h, 1).1.is_zero() {
            return fail("angular identity");
        }
        let mut local = box_.clone();
        local[0] = (R::from(&u - &r), R::from(&u + &r));
        local[1] = (R::from(&w - &r), R::from(&w + &r));
        let (orientation, margin) = match positive_on_box(&speed, &local)? {
            (true, m) => (1, m),
            _ => match positive_on_box(&speed.neg(), &local)? {
                (true, m) => (-1, m),
                _ => return fail("angular speed"),
            },
        };
        limits.push(json!({"orientation":orientation,"angular_abs":margin,"radius_squared":lb,"extent_gap":ub}));
        product = product.mul(&h);
        disks.push((u, w, r));
    }
    let lie = product.deriv(0).mul(&p).add(&product.deriv(1).mul(&v));
    let rhs = product.mul(&weight).mul(&linear.pow(2)).scale(&R::from(sign));
    if lie != rhs {
        return fail("Darboux identity");
    }
    Ok(
        json!({"proved":true,"global_count":circles.len(),"simple":true,"stability":if sign>0{"repelling"}else{"attracting"},"weight":bound,"circles":limits}),
    )
}
