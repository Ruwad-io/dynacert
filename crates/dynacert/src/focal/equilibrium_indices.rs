//! A0 at the origin for polynomial planar fields of degree at most three.
//! Each proposed rational box in C² is tested by witness::krawczyk on R⁴,
//! uniformly over the parameters and independent real coefficient errors
//! of size epsilon on all 18 nonconstant monomials of degrees 1 through 3.
//! Strict inclusion implies contraction (weighted row sums < 1), hence a
//! simple isolated zero. Nine disjoint successes exhaust the two cubics:
//! a common factor of degree d > 0 would leave at most (3-d)^2 isolated
//! intersections off its curve. Otherwise projective Bezout gives at most
//! nine. Real-centered boxes are conjugation invariant; other boxes must
//! miss R². Check the real Jacobian sign on every real box, not just its
//! nonvanishing. The required positive index is at the exact origin.
//! Keys in normalized problem/1 form. centers = [Re x, Im x, Re y, Im y]
//! per box, rational radius common to the four coordinates and nine boxes.
use crate::algcert::{rational_box, small_u32};
use crate::arith::{Iv, Num};
use crate::input::q;
use crate::witness::{krawczyk, IvGrad, Rules, System};
use rug::Rational;
use serde_json::{json, Value};

struct Cubics([Vec<(usize, usize, Iv)>; 2]);

impl System for Cubics {
    fn dim(&self) -> usize {
        4
    }
    fn evaluate(&self, x: &[Iv]) -> Vec<IvGrad> {
        let v: Vec<_> = x.iter().enumerate().map(|(i, &t)| IvGrad::variable(t, i, 4)).collect();
        let zero = || IvGrad::constant(Iv::zero(), 4);
        let mut out = Vec::with_capacity(4);
        for terms in &self.0 {
            let (mut re, mut im) = (zero(), zero());
            for &(i, j, c) in terms {
                let (mut a, mut b) = (IvGrad::constant(c, 4), zero());
                for k in (0..i).map(|_| 0).chain((0..j).map(|_| 2)) {
                    (a, b) = (a.mul(&v[k]).sub(&b.mul(&v[k + 1])), a.mul(&v[k + 1]).add(&b.mul(&v[k])));
                }
                re = re.add(&a);
                im = im.add(&b);
            }
            out.extend([re, im]);
        }
        out
    }
}

fn list(v: &Value) -> Result<&Vec<Value>, String> {
    v.as_array().ok_or_else(|| "equilibrium_indices: expected array".into())
}

fn cubics(d: &Value) -> Result<Cubics, String> {
    let p = &d["problem"];
    if p["n"] != 2
        || p.get("cubic_radii").is_some()
        || p.get("aux").is_some()
        || p.get("denominator").is_some()
        || list(&p["field"])?.len() != 2
    {
        return Err("two polynomial components required, no auxiliaries or denominators".into());
    }
    let params = p.get("parameters").unwrap_or(&p["parametres"]);
    let n = if params.is_null() { 0 } else { list(params)?.len() };
    let domain = rational_box(&p["box"], n)?;
    let part = rational_box(&d["box"], n)?;
    let mut bounds = Vec::new();
    for ((a, b), (lo, hi)) in part.iter().zip(&domain) {
        if a < lo || b > hi {
            return Err("parameter box outside problem".into());
        }
        bounds.push(Iv { lo: Iv::from_q(a).lo, hi: Iv::from_q(b).hi });
    }
    let eps = q(&d["epsilon"])?;
    if eps < 0 {
        return Err("negative epsilon".into());
    }
    let h = Iv::from_q(&eps).hi;
    let mut field = Cubics([vec![], vec![]]);
    for (row, terms) in field.0.iter_mut().enumerate() {
        for t in list(&p["field"][row])? {
            if list(t)?.len() != 3 || list(&t[0])?.len() != 2 || list(&t[1])?.len() != n {
                return Err("expected [[i,j],parameter exponents,coefficient]".into());
            }
            let i = small_u32(&t[0][0]).ok_or("invalid x exponent")?;
            let j = small_u32(&t[0][1]).ok_or("invalid y exponent")?;
            if !matches!(i.checked_add(j), Some(1..=3)) {
                return Err("degree outside 1..3".into());
            }
            let mut c = Iv::from_q(&q(&t[2])?);
            for (e, b) in list(&t[1])?.iter().zip(&bounds) {
                for _ in 0..small_u32(e).ok_or("invalid parameter exponent")? {
                    c = c.mul(b);
                }
            }
            terms.push((i as usize, j as usize, c));
        }
        for degree in 1..=3 {
            for i in 0..=degree {
                terms.push((i, degree - i, Iv { lo: -h, hi: h }));
            }
        }
    }
    Ok(field)
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let f = cubics(d)?;
    let r = q(&d["radius"])?;
    if r <= 0 || list(&d["centers"])?.len() != 9 {
        return Err("nine centers and positive radius required".into());
    }
    let widths = vec![r.clone(); 4];
    let mut centers: Vec<Vec<Rational>> = Vec::new();
    let mut reports = Vec::new();
    let mut positives = 0;
    let mut saddles = 0;
    let fail = |i: usize, why: &str| Ok(json!({"outcome":"not_concluded","box_index":i,"reason":why}));
    for (i, c) in list(&d["centers"])?.iter().enumerate() {
        let m: Vec<_> = list(c)?.iter().map(q).collect::<Result<_, _>>()?;
        if m.len() != 4 {
            return Err("center [Re x,Im x,Re y,Im y] required".into());
        }
        if centers.iter().any(|u| !m.iter().zip(u).any(|(a, b)| a.sub(b).abs() > r.clone() * 2)) {
            return fail(i, "overlapping boxes");
        }
        let real = m[1] == 0 && m[3] == 0;
        if !real && m[1].clone().abs() <= r && m[3].clone().abs() <= r {
            return fail(i, "nonreal center but box meets real plane");
        }
        let test = krawczyk(&f, &m, Some(&widths), None, &[], &Rules::standard())?;
        if !test.proved {
            return fail(i, "Krawczyk inclusion failed");
        }
        let mut report = json!({"real":real,"K":test.k.iter().map(|t|[t.lo,t.hi]).collect::<Vec<_>>()});
        if real {
            let b: Vec<_> =
                m.iter().map(|a| Iv { lo: Iv::from_q(&a.sub(&r)).lo, hi: Iv::from_q(&a.add(&r)).hi }).collect();
            let g = f.evaluate(&b);
            let det = g[0].d[0].mul(&g[2].d[2]).sub(&g[0].d[2].mul(&g[2].d[0]));
            report["det"] = json!([det.lo, det.hi]);
            if m.iter().all(|a| *a == 0) && det.lo > 0.0 {
                positives += 1;
                report["index"] = json!(1);
            } else if (m[0] != 0 || m[2] != 0) && det.hi < 0.0 {
                saddles += 1;
                report["index"] = json!(-1);
            } else {
                return fail(i, "wrong or uncertain real determinant sign");
            }
        }
        centers.push(m);
        reports.push(report);
    }
    if positives != 1 {
        return fail(9, "missing positive-index center at the origin");
    }
    Ok(json!({"outcome":"proved","theorem":"A0","p0":[0,0],"box":d["box"],"epsilon":d["epsilon"],
       "real":1+saddles,"saddles":saddles,"nonreal":8-saddles,"reports":reports}))
}
