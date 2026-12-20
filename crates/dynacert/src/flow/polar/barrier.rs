//! Exclude a first loss of positive angular speed or a first contact with
//! a bounding circle along a continuous family of regular return arcs.
//! This is a continuation criterion. Existence and continuity of the family
//! are separate obligations, as is matching the section and coefficients.
use super::super::{
    jet::{div, pt},
    two_pi, Rules,
};
use crate::api::{affine_terms, q};
use crate::arith::{Iv, Num};
use serde_json::{json, Value};

pub(crate) fn call(input: &Value) -> Result<Value, String> {
    if input["m"] != 1 || input["box"].as_array().map(Vec::len) != Some(1) {
        return Err("one distinguished parameter required".into());
    }
    let parameter = super::branch::pair(&input["box"][0])?;
    let lambda = super::branch::bounds(&parameter);
    let radius = q(&input["radius"])?;
    let seed = q(&input["seed"])?;
    let ray = super::branch::pair(&input["ray"])?;
    if !(ray.0 > 0 && ray.0 < seed && seed < ray.1 && ray.1 < radius) {
        return Err("require 0 < ray start < seed < ray end < radius".into());
    }
    let epsilon = q(&input["coefficient_radius"])?;
    if epsilon < 0 {
        return Err("negative perturbation radius".into());
    }
    let eps = Iv::from_q(&epsilon).hi;
    let mut field = [[[Iv::zero(); 4]; 4]; 2];
    for (axis, name) in ["P", "Q"].iter().enumerate() {
        for ((i, j), a, b) in affine_terms(&input[*name])? {
            if !(1..=3).contains(&(i + j)) {
                return Err("expected degrees one to three".into());
            }
            field[axis][i][j] = field[axis][i][j].add(&Iv::from_q(&a).add(&lambda.mul(&Iv::from_q(&b))));
        }
        // Every one of the nine coefficients, including absent monomials.
        for k in 1..=3 {
            for i in 0..=k {
                field[axis][i][k - i] = field[axis][i][k - i].add(&Iv { lo: -eps, hi: eps });
            }
        }
    }
    let span = super::branch::bounds(&ray);
    let normal = field[1][1][0].add(&span.mul(&field[1][2][0].add(&span.mul(&field[1][3][0]))));
    let r = Iv::from_q(&radius);
    let r2 = r.mul(&r);
    let u0 = div(&pt(1.0), &Iv::from_q(&seed)).ok_or("seed too small")?;
    let uh = pt(0.5).mul(&u0);
    let u = Iv { lo: uh.lo, hi: pt(1.5).mul(&u0).hi };
    let band = div(&pt(1.0), &u).ok_or("seed band too close to zero")?;
    let mut margin = f64::INFINITY;
    let mut seed_speed = f64::INFINITY;
    let mut slope = 0.0f64;
    let mut counts = [0usize; 3];
    // Two rational charts (c,s) = ±(1-t²,2t)/(1+t²), each covering
    // a closed semicircle. The dyadic grid has exact shared endpoints.
    let cells = Rules::standard().steps_per_turn * 8;
    if !cells.is_power_of_two() || cells as u64 > (1u64 << 52) {
        return Err("invalid dyadic mesh".into());
    }
    let confinement = if let Some(spec) = input.get("half_turn") {
        let pair = super::branch::pair(spec)?;
        if pair.0 <= 0 {
            return Err("positive disk radius required".into());
        }
        let ring = super::branch::bounds(&pair);
        let inv = div(&pt(1.0), &ring).ok_or("disk radius too small")?;
        let gap = div(&pt(1.0), &Iv::from_q(&pair.0))
            .ok_or("disk too small")?
            .sub(&div(&pt(1.0), &Iv::from_q(&pair.1)).ok_or("wall too small")?);
        Some((ring, inv, gap))
    } else {
        None
    };
    let mut budget = vec![0.0f64; cells];
    let mut disk_speed = f64::INFINITY;
    for sign in [pt(1.0), pt(-1.0)] {
        for cell in 0..cells {
            let node = |i: usize| 2.0 * i as f64 / cells as f64 - 1.0;
            let t = Iv { lo: node(cell), hi: node(cell + 1) };
            let t2 = t.mul(&t);
            let d = pt(1.0).add(&t2);
            let c = div(&pt(1.0).sub(&t2), &d).unwrap().mul(&sign);
            let s = div(&pt(2.0).mul(&t), &d).unwrap().mul(&sign);
            let mut radial = [Iv::zero(); 3];
            let mut angular = radial;
            let mut derivative = radial;
            for k in 1..=3 {
                for i in 0..=k {
                    let j = k - i;
                    let mut a = pt(1.0);
                    let mut da = pt(0.0);
                    for l in 0..k {
                        let (x, dx) = if l < i { (c, s.neg()) } else { (s, c) };
                        da = da.mul(&x).add(&a.mul(&dx));
                        a = a.mul(&x);
                    }
                    let (p, q) = (field[0][i][j], field[1][i][j]);
                    let h = p.mul(&c).add(&q.mul(&s));
                    let w = q.mul(&c).sub(&p.mul(&s));
                    radial[k - 1] = radial[k - 1].add(&a.mul(&h));
                    angular[k - 1] = angular[k - 1].add(&a.mul(&w));
                    derivative[k - 1] = derivative[k - 1].add(&da.mul(&h).add(&a.mul(&w)));
                }
            }
            let eval = |a: [Iv; 3], x: Iv| a[0].add(&x.mul(&a[1].add(&x.mul(&a[2]))));
            // Group the two cs terms before evaluating the linear radial
            // component. This preserves cancellation of a rigid rotation.
            radial[0] = field[0][1][0]
                .mul(&c.mul(&c))
                .add(&field[1][0][1].mul(&s.mul(&s)))
                .add(&field[0][0][1].add(&field[1][1][0]).mul(&c.mul(&s)));
            if let Some((ring, inv, _)) = confinement {
                disk_speed = disk_speed.min(eval(angular, Iv { lo: 0.0, hi: ring.hi }).lo);
                if disk_speed <= 0.0 {
                    return Ok(json!({"proved":false,"reason":"disk speed"}));
                }
                let du = div(&inv.mul(&radial[0]).add(&radial[1]).add(&ring.mul(&radial[2])), &eval(angular, ring))
                    .ok_or("disk speed too small")?;
                // Any half-turn visits each direction modulo pi exactly once.
                // Integrate the larger of the two antipodal majorants.
                let arc = div(&pt(4.0 / cells as f64), &d).unwrap();
                budget[cell] = budget[cell].max(arc.mul(&pt(du.lo.abs().max(du.hi.abs()))).hi);
            }
            // W=0 and W_r=0 together require w0 = r² w2.
            margin = margin.min(angular[0].lo).min(angular[0].sub(&r2.mul(&angular[2])).lo);
            let h = eval(radial, r);
            let w = eval(angular, r);
            let dh = eval(derivative, r);
            // At a first bounding maximum h=0, w>0, dh<=0.
            if h.lo > 0.0 || h.hi < 0.0 {
                counts[0] += 1;
            } else if w.hi < 0.0 {
                counts[1] += 1;
            } else if dh.lo > 0.0 {
                counts[2] += 1;
            } else {
                return Ok(json!({"proved":false,"reason":"possible boundary maximum","chart":sign.lo,"cell":cell}));
            }
            let ws = eval(angular, band);
            seed_speed = seed_speed.min(ws.lo);
            if ws.lo <= 0.0 {
                return Ok(json!({"proved":false,"reason":"seed speed"}));
            }
            let du = div(&u.mul(&radial[0]).add(&radial[1]).add(&band.mul(&radial[2])), &ws)
                .ok_or("seed speed too small")?;
            slope = slope.max(du.lo.abs()).max(du.hi.abs());
        }
    }
    let variation = pt(slope).mul(&two_pi());
    let proved = margin > 0.0
        && normal.lo > 0.0
        && variation.hi < uh.lo
        && band.lo > Iv::from_q(&ray.0).hi
        && band.hi < Iv::from_q(&ray.1).lo;
    let mut result = json!({"proved":proved,"arcs":2*cells,"boundary_alternatives":counts,"double_root_gap":margin,
        "normal_over_radius":normal.lo,"seed_speed":seed_speed,"seed_u_slope":slope,"seed_u_change":variation.hi,
        "seed_radius_band":[band.lo,band.hi],"hypothesis":"Continuous family of regular first returns on the specified ray, connected to the seed."});
    if let Some((_, _, gap)) = confinement {
        let sum = budget.iter().fold(Iv::zero(), |a, &b| a.add(&pt(b)));
        result["half_turn"] = json!({"proved":sum.hi<gap.lo,"radii":input["half_turn"],"speed_lower":disk_speed,"variation_upper":sum.hi,"gap_lower":gap.lo});
        result["proved"] = json!(proved && sum.hi < gap.lo);
    }
    Ok(result)
}
