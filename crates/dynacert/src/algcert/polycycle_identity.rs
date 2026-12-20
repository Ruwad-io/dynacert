//! Local finiteness at a square period annulus, conditional on the
//! analytic theorem in h3-identite-complete. A transverse cone has an
//! explicit bound even without computing the index of the return ideal.
use super::{polycycle_upper, rational_box, SPoly as P};
use crate::api::q;
use rug::Rational as R;
use serde_json::{json, Value};

// At a corner the two eigenvalues are simple and the Jacobian is
// diagonal. Include the displacement of the equilibrium in each jet.
fn log_gradient(s: &[R]) -> (Vec<R>, Vec<Value>) {
    let [a, b, d, u, v, w]: &[R; 6] = s.try_into().unwrap();
    let x = P::var(2, 0);
    let y = P::var(2, 1);
    let one = P::one(2);
    let f = [
        x.mul(&one.sub(&x))
            .mul(&P::constant(2, a.clone()).add(&x.scale(&(b.clone() - a))).sub(&y.scale(&(a.clone() + d)))),
        y.mul(&one.sub(&y))
            .mul(&P::constant(2, -u.clone()).add(&x.scale(&(u.clone() + v))).add(&y.scale(&(u.clone() - w)))),
    ];
    let mut gradient = vec![];
    let mut labels = vec![];
    for k in 0..2usize {
        for degree in 0..=3u32 {
            for i in 0..=degree {
                let j = degree - i;
                let h = x.pow(i).mul(&y.pow(j));
                let mut g = R::new();
                for (a0, b0, stable) in [(1, 0, 0), (1, 1, 1), (0, 1, 0), (0, 0, 1)] {
                    let p = [R::from(a0), R::from(b0)];
                    let diag = [f[0].deriv(0), f[1].deriv(1)];
                    let shift = -h.eval(&p) / diag[k].eval(&p);
                    for (l, entry) in diag.iter().enumerate() {
                        let mut change = entry.deriv(k).eval(&p) * &shift;
                        if k == l {
                            change += h.deriv(l).eval(&p);
                        }
                        change /= entry.eval(&p);
                        if l == stable {
                            g += change;
                        } else {
                            g -= change;
                        }
                    }
                }
                gradient.push(g);
                labels.push(json!([k, i, j]));
            }
        }
    }
    (gradient, labels)
}

pub(crate) fn call(d: &Value) -> Result<Value, String> {
    if d.as_object().ok_or("object expected")?.keys().any(|k| !matches!(k.as_str(), "speeds" | "direction_box")) {
        return Err("unsupported polycycle_identity field".into());
    }
    let directions = d.get("direction_box").map(|v| rational_box(v, 20)).transpose()?;
    let prior = polycycle_upper::call(&json!({"speeds":d["speeds"]}))?;
    let mut out = json!({"proved":false,"scope":"local_identity_all_cubic_coefficients","subdivisions":0});
    if prior.get("ten_parameter_upper").is_none() {
        out["reason"] = json!("requires an identity return with no resonant proper subproduct");
        return Ok(out);
    }
    let s = d["speeds"].as_array().unwrap().iter().map(q).collect::<Result<Vec<_>, _>>()?;
    let (gradient, labels) = log_gradient(&s);
    let bound = prior["ten_parameter_upper"].as_u64().unwrap();
    out["proved"] = json!(true);
    out["finite_cyclicity"] = json!(true);
    out["lower"] = prior["lower"].clone();
    out["ratios"] = prior["ratios"].clone();
    out["chain"] = prior["witness"].clone();
    out["chain_cost"] = json!(bound - 5);
    out["ten_parameter_upper"] = json!(bound);
    out["coefficient_order"] = json!(labels);
    out["log_product_gradient"] = json!(gradient.iter().map(ToString::to_string).collect::<Vec<_>>());
    if let Some(boxes) = directions {
        let (mut lo, mut hi) = (R::new(), R::new());
        for (g, (a, b)) in gradient.iter().zip(boxes) {
            let (x, y) = if g < &0 { (b, a) } else { (a, b) };
            lo += x * g;
            hi += y * g;
        }
        let ok = lo > 0 || hi < 0;
        out["directional_derivative"] = json!([lo.to_string(), hi.to_string()]);
        out["cone_proved"] = json!(ok);
        if ok {
            out["cone_upper"] = json!(bound);
        }
    }
    Ok(out)
}
