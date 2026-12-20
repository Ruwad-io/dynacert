//! Signed return derivatives for Rolle counts. The fundamental matrix of
//! a scalar flow on truncated jets is convolution with a single series.
//! Store a point jet plus a transported error in that moving basis.
use super::*;

const N: usize = 23;
const K: usize = N - 1;
type Rad = Jet<N, false>;
type Series = Jet<K, false>;

fn mid(v: Iv) -> Iv {
    pt(0.5 * v.lo + 0.5 * v.hi)
}
fn derivative(row: &[Iv]) -> Series {
    Jet(std::array::from_fn(|i| row[i + 1].mul(&pt((i + 1) as f64))))
}
fn propagate(field: &SparseField<Rad>, x: &[Iv], step: &Iv, rules: &Rules) -> Option<Vec<Iv>> {
    let (end, tube) = picard::step_with(x, step, rules, |u| rhs(field, u), |u, p| coeffs(field, u, p), None)?;
    if end.iter().any(|a| a.lo > a.hi) {
        return None;
    }
    let mut omega = Iv::zero();
    for (powers, a) in field.den[2].as_ref()? {
        let mut t = a.0[0];
        for i in 0..3 {
            for _ in 0..powers[i] {
                t = mul(t, tube[i]);
            }
        }
        omega = add(omega, t);
    }
    (omega.lo > 0.).then_some(end)
}

struct Chart {
    center: Series,
    basis: Series,
    error: Series,
}
impl Chart {
    fn enclosure(&self) -> Series {
        self.center.plus(&self.basis.times(&self.error))
    }
    fn update(&mut self, field: &SparseField<Rad>, cs: [Iv; 2], step: &Iv, rules: &Rules) -> Option<()> {
        // Add an arbitrary (zero) coefficient of degree K so we can
        // differentiate a degree K time map in the formal variable.
        let mut y = cs.to_vec();
        y.extend(self.center.0);
        y.push(Iv::zero());
        let at = propagate(field, &y, step, rules)?;
        let value: Series = Jet(at[2..2 + K].try_into().ok()?);
        let full = self.enclosure();
        for i in 0..K {
            y[i + 2] = full.0[i].hull(&self.center.0[i]);
        }
        let whole = propagate(field, &y, step, rules)?;
        // D Phi_h(y(X)) = (Phi_h(y(X)))' / y'(X) modulo X^K.
        let jac = derivative(&whole[2..]).quotient(&derivative(&y[2..]))?;
        let transported = jac.times(&self.basis);
        let new_basis = Jet(transported.0.map(mid));
        let inv = Series::of_f64(1.).quotient(&new_basis)?;
        let new_center = Jet(value.0.map(mid));
        let shifted = inv.times(&value.minus(&new_center));
        self.error = shifted.plus(&inv.times(&transported).times(&self.error));
        self.center = new_center;
        self.basis = new_basis;
        Some(())
    }
}

fn turn(field: &SparseField<Rad>, j: Iv, steps: usize, rules: &Rules) -> Option<(Vec<Iv>, Iv)> {
    if steps < 2 || steps % 2 != 0 {
        return None;
    }
    let m = mid(j);
    let scale = pt(1. / 16.);
    let delta = div(&j.sub(&m), &scale)?;
    let mut chart = Chart { center: Series::scalar(m), basis: Series::of_f64(1.), error: Series::zero_() };
    chart.center.0[1] = scale;
    let mut cs = [pt(1.), pt(0.)];
    let mut wide = vec![Iv::zero(); N + 2];
    wide[2] = j;
    wide[3] = scale;
    let duration = two_pi();
    let h = pt((duration.lo / steps as f64).next_down());
    let mut half = Iv::zero();
    let pi = pt(0.5).mul(&duration);
    for i in 0..steps {
        let k = i % (steps / 2);
        let last = k + 1 == steps / 2;
        let step = if last { pi.sub(&h.mul(&pt(k as f64))) } else { h };
        let time = if last { pi } else { h.mul(&pt((k + 1) as f64)) };
        if step.lo < 0. {
            return None;
        }
        wide[..2].copy_from_slice(&cs);
        wide = propagate(field, &wide, &step, rules)?;
        chart.update(field, cs, &step, rules)?;
        let (c, s) = cos_sin(&time);
        cs = if i < steps / 2 { [c, s] } else { [c.neg(), s.neg()] };
        recenter(&chart.enclosure().0, &mut wide[2..], delta)?;
        if i + 1 == steps / 2 {
            half = wide[2];
            cs = [pt(-1.), pt(0.)];
        }
    }
    let mut out = wide[2..].to_vec();
    out[1] = out[1].sub(&scale);
    let mut center = chart.enclosure();
    center.0[0] = center.0[0].sub(&m);
    center.0[1] = center.0[1].sub(&scale);
    out[0] = out[0].sub(&j);
    recenter(&center.0, &mut out, delta)?;
    let mut power = pt(1.);
    for a in &mut out {
        *a = div(a, &power)?;
        power = power.mul(&scale);
    }
    Some((out, half))
}
pub(crate) fn call(input: &Value) -> Result<Value, String> {
    if input["m"] != 1 || input["box"].as_array().map(Vec::len) != Some(1) {
        return Err("one parameter expected".into());
    }
    let order = match input.get("order") {
        None => 13,
        Some(v) => {
            v.as_u64().filter(|n| (1..=13).contains(n) && n % 2 == 1).ok_or("odd order from 1 through 13 expected")?
                as usize
        }
    };
    let sign = match input.get("sign") {
        None => 1,
        Some(v) => v.as_i64().filter(|n| *n == 1 || *n == -1).ok_or("sign must be 1 or -1")?,
    };
    let lambda = bounds(&pair(&input["box"][0])?);
    let eps = q(&input["coefficient_radius"])?;
    if eps < 0 {
        return Err("negative coefficient radius".into());
    }
    let hi = Iv::from_q(&eps).hi;
    let (p, v) = (affine_terms(&input["P"])?, affine_terms(&input["Q"])?);
    if p.iter().chain(&v).any(|((i, j), _, _)| !(1..=3).contains(&(i + j))) {
        return Err("expected degrees one to three".into());
    }
    let mut field = polar::<N, false, Iv>([&p, &v], lambda);
    add_errors(&mut field, Iv { lo: -hi, hi });
    let segments =
        input["segments"].as_array().ok_or("segments expected")?.iter().map(pair).collect::<Result<Vec<_>, _>>()?;
    if segments.is_empty() {
        return Err("empty segments".into());
    }
    let rules = Rules::standard();
    let results: Vec<_> = segments
        .par_iter()
        .map(|seg| {
            let mut report = json!({"segment":[seg.0.to_string(),seg.1.to_string()],"proved":false});
            let steps = rules.steps_per_turn;
            if let Some((row, half)) = turn(&field, bounds(seg), steps, &rules) {
                report["half_turn"] = json!([half.lo, half.hi]);
                report["steps"] = json!(steps);
                report["jet"] = json!(row.iter().map(|a| [a.lo, a.hi]).collect::<Vec<_>>());
                report["proved"] = json!(if sign > 0 { row[order].lo > 0. } else { row[order].hi < 0. });
                let end = bounds(seg).add(&row[0]);
                report["endpoint"] = json!([end.lo, end.hi]);
            }
            report
        })
        .collect();
    let connected = segments.windows(2).all(|s| s[0].1 == s[1].0);
    let proved = connected && results.iter().all(|s| s["proved"] == true);
    // A positive starting point must be paired with the negative section
    // of the same orbit. The signed value of the half map is -r(pi;x).
    // Only the last positive endpoint is needed, by scalar comparison.
    let mut out = json!({"proved":proved,"connected":connected,"order":order,"sign":sign,
       "coefficient_radius":input["coefficient_radius"],"cycle_bound":null,"box":input["box"]});
    let left = &segments[0].0;
    let right = &segments.last().unwrap().1;
    if proved && left < &0 && right > &0 {
        let stop = results.iter().map(|r| r["endpoint"][1].as_f64().unwrap()).fold(Iv::from_q(right).hi, f64::max);
        let radius = Iv { lo: 0., hi: stop };
        let mut normal = Iv::zero();
        for (powers, a) in field.den[2].as_ref().unwrap() {
            if powers[1] != 0 {
                continue;
            }
            let mut t = a.0[0];
            for _ in 0..powers[2] {
                t = mul(t, radius);
            }
            normal = normal.add(&t);
        }
        let opposite = -results.last().unwrap()["half_turn"][1].as_f64().unwrap();
        let gap = pt(opposite).sub(&Iv::from_q(left));
        out["paired_margin"] = json!(gap.lo);
        out["normal_lower"] = json!(normal.lo);
        out["positive_ray_stop"] = json!(stop);
        if gap.lo > 0. && normal.lo > 0. {
            out["cycle_bound"] = json!((order - 1) / 2);
            out["positive_cutoff"] = json!(right.to_string());
        }
    }
    out["segments"] = Value::Array(results);
    Ok(out)
}

/// Extend the signed count across a monotone outer graph. Only cycles
/// meeting the positive segment are counted. A separate geometric proof
/// is required to upgrade this to a count on the entire plane.
pub(crate) fn count(input: &Value) -> Result<Value, String> {
    let mut outer = input["outer"].clone();
    let map = outer.as_object_mut().ok_or("outer graph required")?;
    if map.keys().any(|k| !matches!(k.as_str(), "ray" | "box" | "lambda0" | "alpha" | "segments")) {
        return Err("only outer graph geometry and parameter bounds expected".into());
    }
    for k in ["P", "Q", "m", "coefficient_radius"] {
        map.insert(k.into(), input[k].clone());
    }
    let small = pair(&input["box"][0])?;
    let large = pair(&outer["box"][0])?;
    if large.0 > small.0 || small.1 > large.1 {
        return Err("outer parameter interval must cover inner interval".into());
    }
    let end = |v: &Value| {
        v["segments"]
            .as_array()
            .and_then(|a| a.last())
            .ok_or("missing segments".to_string())
            .and_then(pair)
            .map(|p| p.1)
    };
    let joint = end(input)?;
    if joint <= 0 || joint != pair(&outer["segments"][0])?.0 {
        return Err("positive exact joint expected".into());
    }
    let cutoff = end(&outer)?;
    let focal = if input.get("slice").is_some() {
        if small.0 >= 0 || small.1 <= 0 {
            return Err("zero must be interior for unfolding".into());
        }
        let n = input["slice"].as_array().ok_or("slice expected")?.len();
        if input["order"] != 2 * n + 3 {
            return Err("order must equal twice the slice dimension plus three".into());
        }
        crate::focal::submersion::call(input)?
    } else {
        Value::Null
    };
    let wall = call(input)?;
    let mut result = json!({"proved":false,"cycle_bound":null,"sharp":false,"positive_cutoff":cutoff.to_string(),
        "joint":joint.to_string(),"box":input["box"],"focal":focal});
    if !wall["cycle_bound"].is_null() {
        let graph = super::call(&outer)?;
        // At saturation the nodal polynomial at the joint is positive
        // if there is an exterior zero. The Hermite remainder then gives
        // sign(d(joint)) = sign(d^(order)), ruling out that exterior zero.
        let required = if wall["sign"] == 1 { "repelling" } else { "attracting" };
        if graph["proved"] == true && graph["stability"] == required {
            result["proved"] = json!(true);
            result["cycle_bound"] = wall["cycle_bound"].clone();
            result["sharp"] = json!(result["focal"]["proved"] == true);
        }
        result["outer"] = graph;
    }
    result["wall"] = wall;
    Ok(result)
}
