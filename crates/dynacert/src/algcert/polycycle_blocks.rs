//! Local cyclicity in the six-parameter square family plus the specified
//! independent edge splittings. No statement about all cubic perturbations.
//! See h3-ruptures-blocs for the analytic reduction and realizations.
use crate::api::q;
use rug::Rational as R;
use serde_json::{json, Value};
use std::cmp::Ordering;

const SIDES: [&str; 4] = ["bottom", "right", "top", "left"];

pub(crate) fn call(d: &Value) -> Result<Value, String> {
    if d.as_object().ok_or("object expected")?.len() != 2 {
        return Err("polycycle_blocks expects only speeds and free".into());
    }
    let free = d["free"].as_array().filter(|v| (2..=3).contains(&v.len())).ok_or("two or three free sides")?;
    let mut cuts = Vec::new();
    for name in free {
        let i = SIDES.iter().position(|v| name.as_str() == Some(*v)).ok_or("unknown side")?;
        if cuts.contains(&i) {
            return Err("duplicate side".into());
        }
        cuts.push(i);
    }
    cuts.sort_unstable();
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
    let ratios = [b.clone() / &v, z / &c, d0.clone() / &w, u.clone() / &a];
    let n = cuts.len();
    let blocks: Vec<R> = (0..n)
        .map(|i| {
            let count = (cuts[(i + 1) % n] + 4 - cuts[i]) % 4;
            (0..count).map(|j| ratios[(cuts[i] + j) % 4].clone()).product()
        })
        .collect();
    let product: R = blocks.iter().cloned().product();
    let above = blocks.iter().filter(|p| **p > 1).count();
    let below = blocks.iter().filter(|p| **p < 1).count();
    let mut out = json!({"proved":false,"scope":"local_square_with_specified_breaks","dimension":6+n,
        "free":cuts.iter().map(|&i|SIDES[i]).collect::<Vec<_>>(),
        "block_products":blocks.iter().map(ToString::to_string).collect::<Vec<_>>(),
        "ratio_product":product.to_string()});
    let count = if above == n || below == n {
        1
    } else if n == 2 {
        if product != 1 {
            2
        } else if above == 0 {
            out["reason"] = json!("two unit block products");
            return Ok(out);
        } else {
            3
        }
    } else if above == 2 && below == 0 || below == 2 && above == 0 {
        // Only the unit block survives the logarithmic balance test.
        out["method"] = json!("single_unit_block");
        2
    } else {
        if above + below < n {
            out["reason"] = json!("unit block product");
            return Ok(out);
        }
        // Reverse time if necessary, then start with the two blocks
        // whose oriented products exceed one. The third exponent is 1/h.
        let reverse = below == 2;
        let mut oriented = blocks;
        if reverse {
            oriented = oriented.into_iter().rev().map(R::recip).collect();
        }
        let small = oriented.iter().position(|x| x < &1).unwrap();
        let r = &oriented[(small + 1) % 3];
        let s = &oriented[(small + 2) % 3];
        let h = oriented[small].clone().recip();
        out["reverse_time"] = json!(reverse);
        out["r_s_h"] = json!([r.to_string(), s.to_string(), h.to_string()]);
        match R::from(r * s).cmp(&h) {
            Ordering::Less => 2,
            Ordering::Greater => {
                if r <= &h || s <= &h {
                    3
                } else {
                    2
                }
            }
            Ordering::Equal => {
                // At resonance sign K = sign((alpha-beta)(BD-AC)).
                let alpha = R::from(1) + a.clone() * &v / &u / &b;
                let beta = a.clone() / &u + d0.clone() / &w;
                let mut sign = ((alpha - beta) * (b * d0 - a * c)).cmp0() as i32;
                if reverse {
                    sign = -sign;
                }
                out["oriented_drift_sign"] = json!(sign);
                if sign > 0 {
                    4
                } else {
                    5
                }
            }
        }
    };
    out["proved"] = json!(true);
    out["cyclicity"] = json!(count);
    Ok(out)
}
