//! Four hyperbolic saddles on an invariant square, including resonance.
//! P=A+(B-A)x-(A+D)y, Q=-U+(U+V)x+(U-W)y multiply x(1-x), y(1-y).
//! Interiors only. Width means the largest distance to the boundary
//! along the whole periodic orbit. See h3-polycycles-g for the proof.
use super::{logpoly::log_bounds, rational_box, Rules};
use crate::api::q;
use rug::{ops::Pow, Rational as R};
use serde_json::{json, Value};

type Ends = (R, R);

fn report(p: &Ends) -> Value {
    json!([p.0.to_string(), p.1.to_string()])
}

// Both coefficients are positive. Only the logarithm may change sign.
fn weighted_log(weight: &Ends, ratio: &Ends, bits: u32) -> Ends {
    let lo = log_bounds(&ratio.0, bits).0;
    let hi = log_bounds(&ratio.1, bits).1;
    let l = if lo < 0 { &weight.1 } else { &weight.0 };
    let h = if hi < 0 { &weight.0 } else { &weight.1 };
    (lo * l, hi * h)
}

pub(crate) fn call(d: &Value) -> Result<Value, String> {
    if d.as_object().ok_or("object expected")?.keys().any(|k| !matches!(k.as_str(), "box" | "width")) {
        return Err("polycycle_bound: only box and width accepted".into());
    }
    let width = q(&d["width"])?;
    if width <= 0 || width > R::from((1, 100)) {
        return Err("expected 0 < width <= 1/100".into());
    }
    let [a, b, d0, u, v, w]: [Ends; 6] = rational_box(&d["box"], 6)?.try_into().unwrap();
    let c = (a.0.clone() + &d0.0 - &b.1, a.1.clone() + &d0.1 - &b.0);
    let z = (u.0.clone() + &v.0 - &w.1, u.1.clone() + &v.1 - &w.0);
    let speeds = [&a, &b, &c, &d0, &u, &v, &w, &z];
    let m = speeds.iter().map(|p| &p.0).min().unwrap().clone() / 2u32;
    let big = speeds.iter().map(|p| &p.1).max().unwrap().clone();
    if m <= 0 {
        return Ok(json!({"proved":false,"reason":"corner orientation"}));
    }
    let k = m.clone() / &big / 2u32;
    if width > k {
        return Ok(json!({"proved":false,"reason":"collar too wide","strip_limit":k.to_string()}));
    }
    // H = log x + right log(1-x) + bottom log y + top log(1-y).
    // H' = alpha (B-A) x(1-x) + beta (U-W) y(1-y) + G xy.
    let bottom = (a.0.clone() / &u.1, a.1.clone() / &u.0);
    let right = (bottom.0.clone() * &v.0 / &b.1, bottom.1.clone() * &v.1 / &b.0);
    let top = (d0.0.clone() / &w.1, d0.1.clone() / &w.0);
    let alpha = (right.0.clone() + 1u32, right.1.clone() + 1u32);
    let beta = (bottom.0.clone() + &top.0, bottom.1.clone() + &top.1);
    let rc = (right.0.clone() * &c.0, right.1.clone() * &c.1);
    let tz = (top.0.clone() * &z.0, top.1.clone() * &z.1);
    let g = (rc.0.clone() - &tz.1, rc.1.clone() - &tz.0);
    let ratio = (tz.0.clone() / &rc.1, tz.1.clone() / &rc.0);
    let rx = (b.0.clone() * &d0.0 / &a.1 / &c.1, b.1.clone() * &d0.1 / &a.0 / &c.0);
    let ry = (u.0.clone() * &z.0 / &v.1 / &w.1, u.1.clone() * &z.1 / &v.0 / &w.0);
    let bits = Rules::standard().log_bits;
    let hx = weighted_log(&alpha, &rx, bits);
    let hy = weighted_log(&beta, &ry, bits);
    let drift = (hx.0 + hy.0, hx.1 + hy.1);
    let mut out = json!({"proved":false,"width":width.to_string(),"ratio_product":report(&ratio),
        "corner_defect":report(&g),"weighted_drift":report(&drift),
        "speed_lower":m.to_string(),"speed_upper":big.to_string()});
    // When G=0 and the weights agree, exp(-H/alpha) is an integrating
    // factor in logit coordinates. B=A, U=W gives divergence zero directly.
    if (g.0 == 0 && g.1 == 0 && alpha.0 == beta.1 && alpha.1 == beta.0)
        || (b.0 == a.1 && b.1 == a.0 && u.0 == w.1 && u.1 == w.0)
    {
        out["proved"] = json!(true);
        out["integrable"] = json!(true);
        out["interior_isolated_cycles"] = json!(0);
        out["return_identity_near_boundary"] = json!(true);
        return Ok(out);
    }
    let (sign, floor) = if drift.0 > 0 {
        (1, drift.0)
    } else if drift.1 < 0 {
        (-1, -drift.1)
    } else {
        out["reason"] = json!("weighted drift contains zero");
        return Ok(out);
    };
    // For actual orbit width h and L=log((1-h)/h), period <= factor L.
    // h L^j increases on the collar for j=0,1,2. Evaluate only at its rim.
    let one = R::from(1);
    let l = log_bounds(&((one.clone() - &width) / &width), bits).1;
    let factor = one.clone() + big.clone() / &m;
    let period = factor.clone().pow(3u32) * 16u32 * &l / &m;
    let edge = R::from(4) / &m + big.clone() * 4u32 / m.clone().pow(2u32);
    let error = (edge.clone() + &period) * &width;
    let sum = alpha.1 + beta.1;
    let ch = sum.clone() * 2u32 * &big;
    let scale = rc.1.max(tz.1);
    let cost = (ch.clone() + scale * &period * &big * 4u32) * &error;
    out["drift_sign"] = json!(sign);
    out["period_per_log"] = json!((factor.clone().pow(3u32) * 16u32 / &m).to_string());
    out["uniqueness_margin"] = json!((floor.clone() - &cost).to_string());
    if floor <= cost {
        out["reason"] = json!("insufficient margin for the collar");
        return Ok(out);
    }
    out["proved"] = json!(true);
    out["collar_upper"] = json!(1);
    out["necessary_product_sign"] = json!(sign);
    out["if_present"] = json!(if sign > 0 { "repelling" } else { "attracting" });
    let excluded = if sign > 0 { ratio.1 <= 1 } else { ratio.0 >= 1 };
    if excluded {
        out["collar_upper"] = json!(0);
        out["collar_count"] = json!(0);
        return Ok(out);
    }
    // A trajectory entering at logit distance 3(1+M/m)^4 L crosses
    // all four sectors. Bound its time and test the sign against G.
    let power = factor.pow(4u32);
    let trial = power.clone() * 8u32 / &m * (power * 3u32 + 1u32) * l;
    let g_abs = g.0.abs().max(g.1.abs());
    let trial_cost = ch * (edge + &trial) * &width + g_abs * &trial;
    out["existence_margin"] = json!((floor.clone() - &trial_cost).to_string());
    if floor > trial_cost && sum * &width < 1 {
        out["exact_on_necessary_side"] = json!(true);
        let all = if sign > 0 { ratio.0 > 1 } else { ratio.1 < 1 };
        if all {
            out["collar_count"] = json!(1);
        }
    }
    Ok(out)
}
/// Local cyclicity in the six-parameter family with a persistent square.
/// This theorem does not give a collar of prescribed width. Each slice
/// of the ratio in one variable is monotone, possibly constant. Thus
/// successive endpoint choices suffice even when the directions vary.
pub(crate) fn cyclicity(d: &Value) -> Result<Value, String> {
    if d.as_object().ok_or("object expected")?.len() != 1 || d.get("box").is_none() {
        return Err("polycycle_cyclicity expects only box, no collar width".into());
    }
    let b = rational_box(&d["box"], 6)?;
    let mut ratios = Vec::with_capacity(64);
    for corner in 0..64 {
        let [a, b, d0, u, v, w]: [&R; 6] =
            std::array::from_fn(|i| if corner & (1 << i) == 0 { &b[i].0 } else { &b[i].1 });
        let c = a.clone() + d0 - b;
        let z = u.clone() + v - w;
        if [a, b, &c, d0, u, v, w, &z].iter().any(|x| *x <= &0) {
            return Ok(json!({"proved":false,"reason":"corner orientation"}));
        }
        ratios.push(u.clone() * b * d0 * z / (a.clone() * v * c * w));
    }
    let lo = ratios.iter().min().unwrap();
    let hi = ratios.iter().max().unwrap();
    let any = lo <= &1 && hi >= &1;
    let all = lo == &1 && hi == &1;
    Ok(json!({"proved":true,"scope":"local_cyclicity_in_full_invariant_square_family",
        "ratio_product":[lo.to_string(),hi.to_string()],
        "minimum_cyclicity":u8::from(all),"maximum_cyclicity":u8::from(any),
        "resonance_attained":any,"resonant_everywhere":all}))
}
/// Independent splittings for a single base field. The prefix signs give
/// a lower bound, never a four-break upper bound. See h3-ruptures-mixtes.
pub(crate) fn breaks(d: &Value) -> Result<Value, String> {
    if d.as_object().ok_or("object expected")?.len() != 1 {
        return Err("polycycle_breaks expects only speeds".into());
    }
    let [a, b, d0, u, v, w]: [R; 6] = d["speeds"]
        .as_array()
        .filter(|x| x.len() == 6)
        .ok_or("expected [A,B,D,U,V,W]")?
        .iter()
        .map(q)
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .unwrap();
    let c = a.clone() + &d0 - &b;
    let z = u.clone() + &v - &w;
    if [&a, &b, &c, &d0, &u, &v, &w, &z].iter().any(|x| *x <= &0) {
        return Ok(json!({"proved":false,"reason":"corner orientation"}));
    }
    let factors = [b.clone() / &v, z / &c, d0.clone() / &w, u.clone() / &a];
    let product: R = factors.iter().cloned().product();
    let resonant = product == 1;
    let alpha = R::from(1) + a.clone() * &v / &u / &b;
    let beta = a.clone() / &u + d0.clone() / &w;
    let sign = |x: R| {
        if x > 0 {
            1i32
        } else if x < 0 {
            -1
        } else {
            0
        }
    };
    // At resonance K = (alpha-beta) log(BD/(AC)). No log rounding.
    let drift = sign(alpha - beta) * sign(b.clone() * d0 - a.clone() * &c);
    let zero_traces = factors.iter().all(|r| r == &1);
    let mut best = 0;
    let mut witness = Value::Null;
    for start in 0..4 {
        let mut p = R::from(1);
        let prefix: Vec<_> = (0..4)
            .map(|k| {
                p *= &factors[(start + k) % 4];
                p.clone()
            })
            .collect();
        for first in [-1, 1] {
            if !resonant && first != sign(R::from(1) - &product) {
                continue;
            }
            let mut signs = vec![];
            if resonant {
                // Both drift signs occur arbitrarily close on the
                // resonant hypersurface at an identity return.
                signs.push(if drift == 0 { -first } else { drift });
            }
            signs.push(first);
            let mut vary_v = 0;
            for k in (0..3).rev() {
                let mut s = sign(R::from(1) - &prefix[k]);
                if k == 1 && s == 0 && start == 0 && resonant && drift != 0 && b != c {
                    // On the resonant surface sign d(p2)/dV at p2=1 is sign(B-C).
                    s = -*signs.last().unwrap();
                    vary_v = -s * sign(b.clone() - &c);
                }
                if s != 0 {
                    signs.push(s);
                }
            }
            signs.push(-*signs.last().unwrap());
            let n = signs.windows(2).filter(|v| v[0] != v[1]).count();
            if n > best {
                best = n;
                witness = json!({"start":(["bottom_right","top_right","top_left","bottom_left"][start]),
                "prefix_products":prefix.iter().map(ToString::to_string).collect::<Vec<_>>(),
                "signs_outer_to_inner":signs,"sign_after_ratio_choice":first,"resonant_v_direction":vary_v});
            }
        }
    }
    if zero_traces {
        // After a quarter turn if necessary, the explicit resonant
        // approach in h3-ruptures-mixtes has prefixes below, above, below.
        best = 5;
        witness = json!({"zero_trace_arc":true,"quarter_turn":b<a,"signs_outer_to_inner":[1,-1,1,-1,1,-1]});
    }
    Ok(json!({"proved":true,"scope":"local_cyclicity_at_invariant_square",
        "ratio_product":product.to_string(),"resonant_drift_sign":if resonant{json!(drift)}else{Value::Null},
        "seven_parameter_one_break_cyclicity":if resonant{2}else{1},
        "full_cubic_four_breaks_lower":best,"witness":witness}))
}
