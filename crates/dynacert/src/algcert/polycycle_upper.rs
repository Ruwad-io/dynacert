//! Local bounds under independent changes of all cubic coefficients.
//! See h3-quatre-libres for the scale decomposition, not a finite collar.
use super::{polycycle, SPoly as P};
use crate::api::q;
use rug::Rational as R;
use serde_json::{json, Value};

fn sign(r: &R) -> i32 {
    r.cmp0() as i32
}

// In the time of the second active corner the other two adjacent
// logarithmic speeds are logistic. Enumerate both signs and zero for
// their integration constants. Resolving ties before combining powers
// can only increase the variation bound.
fn variations(p: &P, r: &R) -> usize {
    let mut terms: Vec<_> = p.t.iter().map(|(e, c)| (r.clone() * e[1] + e[0], e[0], e[1], sign(c))).collect();
    terms.sort();
    let mut best = 0;
    for a in -1i32..=1 {
        for b in -1i32..=1 {
            let mut last = 0;
            let mut changes = 0;
            for (_, i, j, c) in &terms {
                let s = c * a.pow(*i) * b.pow(*j);
                if s != 0 {
                    changes += usize::from(last * s < 0);
                    last = s;
                }
            }
            best = best.max(changes);
        }
    }
    best
}

fn curvature(r: &[R]) -> Option<i32> {
    if r.contains(&R::from(1)) {
        return None;
    }
    let mut sides: [Vec<R>; 2] = [vec![], vec![]];
    for x in r {
        sides[usize::from(x > &1)].push((x.clone() - 1u32).abs() / (x.clone() + 1u32));
    }
    if sides.iter().any(|s| s.is_empty()) {
        return None;
    }
    for j in 0..2 {
        if sides[j].iter().sum::<R>() < *sides[1 - j].iter().min().unwrap() {
            // The smaller sum dominates the squared form, with opposite
            // sign for the derivative of the logarithmic slope.
            return Some(if j == 1 { -1 } else { 1 });
        }
    }
    None
}

fn cost(r: &[R]) -> usize {
    if r.iter().all(|v| v > &1) || r.iter().all(|v| v < &1) {
        return 1;
    }
    if r.len() == 2 || curvature(r).is_some() {
        return 2;
    }
    let one = R::from(1);
    let a: Vec<_> = r.iter().map(|v| v.clone() - 1u32).collect();
    let x = P::var(2, 0);
    let y = P::var(2, 1);
    let v = P::constant(2, r[0].clone()).add(&x);
    let z = P::one(2).add(&y);
    let den = v.mul(&z);
    let n = z.scale(&a[0]).add(&den.scale(&a[1])).add(&v.scale(&(&r[1] * a[2].clone())));
    if r.len() == 3 {
        return 1 + variations(&n, &r[1]);
    }
    let deriv = x.mul(&z.pow(2)).scale(&a[0]).add(&y.mul(&v.pow(2)).scale(&(r[1].clone() * &r[1] * &a[2])));
    let b = den.scale(&r[1]).add(&v.scale(&(r[1].clone() * &a[2])));
    let p = deriv.sub(&n.mul(&b)).sub(&n.pow(2).scale(&(one / &a[3])));
    2 + variations(&p, &r[1])
}

fn chain(r: &[R]) -> (usize, Vec<usize>, Vec<usize>) {
    let mut values = [0usize; 16];
    let mut path = vec![vec![]; 16];
    let mut costs = vec![];
    for mask in 1usize..16 {
        let factors: Vec<R> = (0..4).filter(|i| mask & (1 << i) != 0).map(|i| r[i].clone()).collect();
        let c = cost(&factors);
        costs.push(c);
        // A transition introducing just one active corner must arrive
        // in the proportional direction. From two to four, at least
        // three increments diverge, so an adjacent pair coalesces.
        let (prev, total) = (0..mask)
            .filter(|&m| m & mask == m)
            .map(|m| {
                let added = (mask ^ m).count_ones();
                let local = if m == 0 {
                    c
                } else if added == 1 {
                    1
                } else if mask == 15 && added == 2 {
                    c.min(4)
                } else {
                    c
                };
                (m, values[m] + local)
            })
            .max_by_key(|t| t.1)
            .unwrap();
        values[mask] = total;
        path[mask] = path[prev].clone();
        path[mask].push(mask);
    }
    (values[15], path.pop().unwrap(), costs)
}

pub(crate) fn call(d: &Value) -> Result<Value, String> {
    let lower = polycycle::breaks(d)?;
    if lower["proved"] != true {
        return Ok(lower);
    }
    let [a, b, d0, u, v, w]: [R; 6] =
        d["speeds"].as_array().unwrap().iter().map(q).collect::<Result<Vec<_>, _>>()?.try_into().unwrap();
    let c = a.clone() + &d0 - &b;
    let z = u.clone() + &v - &w;
    let factors = [b / &v, z / c, d0 / w, u / a];
    let mut lo = lower["full_cubic_four_breaks_lower"].as_u64().unwrap() as usize;
    let prod: R = factors.iter().cloned().product();
    let drift = lower["resonant_drift_sign"].as_i64().unwrap_or(0);
    let mut out = json!({"proved":false,"scope":"local_all_cubic_coefficients","subdivisions":0,
        "ratios":factors.iter().map(ToString::to_string).collect::<Vec<_>>(),
        "lower":lo,"ratio_product":prod.to_string()});
    // A compatible resonant three-block configuration with one further
    // splitting changes the endpoint exponent and adds a sixth cycle.
    let mut best = usize::MAX;
    let mut witness = Value::Null;
    let bad: Vec<_> = (1usize..15)
        .filter(|mask| (0..4).filter(|i| mask & (1 << i) != 0).map(|i| factors[i].clone()).product::<R>() == 1)
        .collect();
    for reverse in [false, true] {
        let mut row = factors.clone();
        if reverse {
            row.reverse();
            row = row.map(R::recip);
        }
        for start in 0..4 {
            let r: [R; 4] = std::array::from_fn(|i| row[(start + i) % 4].clone());
            let oriented = prod == 1 && (if reverse { -drift } else { drift }) <= 0;
            if oriented && lo < 5 && r.iter().filter(|x| **x >= 1).count() >= 2 {
                lo = 5;
                out["five_witness"] = json!({"reversed":reverse});
            }
            if oriented && r[0] <= 1 && R::from(&r[0] * &r[1]) >= 1 && r[2] >= 1 {
                lo = 6;
                out["six_witness"] = json!({"reversed":reverse,"offset":start});
            }
            if !bad.is_empty() {
                continue;
            }
            let (n, path, costs) = chain(&r);
            if n < best {
                best = n;
                witness = json!({"reversed":reverse,"offset":start,"mask_costs":costs,"max_chain":path});
            }
        }
    }
    out["lower"] = json!(lo);
    out["lower_proved"] = json!(true);
    let common = factors.iter().all(|r| r > &1) || factors.iter().all(|r| r < &1);
    let upper = if common {
        out["method"] = json!("common_trace");
        1
    } else if let Some(s) = curvature(&factors) {
        out["method"] = json!("curvature");
        out["slope_crossing_sign"] = json!(s);
        2
    } else {
        if !bad.is_empty() {
            out["resonant_masks"] = json!(bad);
            out["reason"] = json!("proper subproduct equal to one");
            return Ok(out);
        }
        let bound = best + 1 + if prod == 1 { 4 } else { 0 };
        out["method"] = json!("separated_scales");
        out["witness"] = witness;
        if prod == 1 && drift == 0 {
            out["reason"] = json!("identity return: upper bound restricted to the ten-parameter family");
            out["ten_parameter_upper"] = json!(bound);
            return Ok(out);
        }
        bound
    };
    if lo > upper {
        return Err("incompatible cyclicity bounds".into());
    }
    out["upper"] = json!(upper);
    out["proved"] = json!(true);
    if lo == upper {
        out["cyclicity"] = json!(upper);
    }
    Ok(out)
}
