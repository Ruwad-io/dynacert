//! Four independent breaks, total eigenvalue ratio different from one.
//! See h3-resonances-partielles for the logarithmic balance at Rolle
//! marks, the three-speed differential operator, and the lower bound.
use super::polycycle;
use crate::api::q;
use rug::Rational as R;
use serde_json::{json, Value};

fn product(r: &[R; 4], mask: usize) -> R {
    (0..4).filter(|i| mask & (1 << i) != 0).map(|i| r[i].clone()).product()
}

// Activate the corners in arbitrary order. A zero of a partial product
// minus one can be unfolded in either direction in the prefix chart.
fn lower(products: &[R; 16]) -> (usize, Value) {
    let mut best = 0;
    let mut witness = Value::Null;
    for i in 0..4 {
        for j in 0..4 {
            if i == j {
                continue;
            }
            for k in 0..4 {
                if k == i || k == j {
                    continue;
                }
                let a: usize = 1 << i;
                let b = a | (1 << j);
                let c = b | (1 << k);
                let masks = [15, c, b, a];
                for choices in (0usize..16).step_by(2) {
                    let mut signs: Vec<i32> = masks
                        .iter()
                        .enumerate()
                        .map(|(pos, &m)| {
                            if products[m] < 1 {
                                1
                            } else if products[m] > 1 || choices & (1 << pos) == 0 {
                                -1
                            } else {
                                1
                            }
                        })
                        .collect();
                    signs.push(-signs[3]);
                    let n = signs.windows(2).filter(|p| p[0] != p[1]).count();
                    if n > best {
                        best = n;
                        witness = json!({"masks_outer_to_inner":masks,"signs_outer_to_inner":signs});
                    }
                }
            }
        }
    }
    (best, witness)
}

pub(crate) fn call(d: &Value) -> Result<Value, String> {
    let base = polycycle::breaks(d)?;
    if base["proved"] != true {
        return Ok(base);
    }
    let [a, b, d0, u, v, w]: [R; 6] =
        d["speeds"].as_array().unwrap().iter().map(q).collect::<Result<Vec<_>, _>>()?.try_into().unwrap();
    let c = a.clone() + &d0 - &b;
    let z = u.clone() + &v - &w;
    let r = [b / &v, z / c, d0 / w, u / a];
    let products: [R; 16] = std::array::from_fn(|m| product(&r, m));
    let mut out = json!({"proved":false,"scope":"local_all_cubic_coefficients","subdivisions":0,
        "ratio_product":products[15].to_string(),"ratios":r.iter().map(ToString::to_string).collect::<Vec<_>>()});
    if products[15] == 1 {
        out["reason"] = json!("total resonance");
        return Ok(out);
    }
    let (lo, witness) = lower(&products);
    out["lower"] = json!(lo);
    out["lower_proved"] = json!(true);
    out["lower_witness"] = witness;
    let below = (0..4).filter(|&i| r[i] < 1).fold(0usize, |s, i| s | (1 << i));
    let above = (0..4).filter(|&i| r[i] > 1).fold(0usize, |s, i| s | (1 << i));
    let resonant: Vec<_> = (1usize..15).filter(|&m| products[m] == 1).collect();
    let unresolved: Vec<_> = resonant.iter().copied().filter(|&m| (m | below) != 15 && (m | above) != 15).collect();
    out["resonant_masks"] = json!(resonant);
    if !unresolved.is_empty() {
        out["unresolved_masks"] = json!(unresolved);
        out["reason"] = json!("resonant complement is not strictly one-sided");
        return Ok(out);
    }

    // At a mark, active log increments have factors r_i, the others
    // are between r_i and one. Their product is exactly one in the limit.
    let mut dp = [0usize; 16];
    let mut paths = vec![vec![]; 16];
    let mut candidates = vec![];
    for m in 1usize..15 {
        if products[m | below] > 1 || products[m | above] < 1 {
            continue;
        }
        candidates.push(m);
        let size = m.count_ones();
        let same = (m & below) == m || (m & above) == m;
        let cost = if same { 1 } else { 1usize << (size - 1) };
        dp[m] = cost;
        paths[m] = vec![m];
        for p in 1..m {
            if (p & m) != p || dp[p] == 0 {
                continue;
            }
            // One new weight: arrival at the proportional direction
            // if the new product differs from one. If it equals one,
            // a point just before arrival saves one Rolle step.
            let local = if (m ^ p).count_ones() != 1 {
                cost
            } else if products[m] != 1 {
                1
            } else {
                cost - 1
            };
            if dp[p] + local > dp[m] {
                dp[m] = dp[p] + local;
                paths[m] = paths[p].clone();
                paths[m].push(m);
            }
        }
    }
    let end = candidates.iter().copied().max_by_key(|&m| dp[m]).unwrap_or(0);
    let hi = 1 + dp[end];
    if lo > hi || hi > 6 {
        return Err("incompatible partial resonance bounds".into());
    }
    out["candidate_masks"] = json!(candidates);
    out["upper_witness"] = json!({"max_chain":paths[end],"marks_by_last_mask":&dp[1..15]});
    out["upper"] = json!(hi);
    out["proved"] = json!(true);
    if lo == hi {
        out["cyclicity"] = json!(hi);
    }
    Ok(out)
}
