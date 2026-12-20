//! A single polar turn, differentiated in initial radius and a field parameter.
//! Reuse the flow's Picard step and sparse time jets over two coefficient rings.
//! Spatial jets store Taylor coefficients (including the factorial divisor).
//! Mixed jets are in R[X,L]/(X^m,L²), m = 2 or 3, with X varying fastest.
use super::compensated::C;
use super::potential::Potential;
use super::{cos_sin, intersect, picard, two_pi, Rules};
use crate::api::{affine_terms, q, AffineTerm};
use crate::arith::{Iv, Num};
use crate::flow::{
    jet::{div, pt},
    prim::Prim,
    taylor_sparse, JetNum, SparseField,
};
use rayon::prelude::*;
use rug::Rational;
use serde_json::{json, Value};

#[derive(Clone, Copy, Debug)]
struct Jet<const N: usize, const MIX: bool, T = Iv>([T; N]);

trait Coef: JetNum {
    fn exact_zero(self) -> bool;
    fn rational(x: &Rational) -> Self;
    fn negative(self) -> Self;
}
impl Coef for Iv {
    fn exact_zero(self) -> bool {
        zero(self)
    }
    fn rational(x: &Rational) -> Self {
        Iv::from_q(x)
    }
    fn negative(self) -> Self {
        self.neg()
    }
}
impl Coef for C {
    fn exact_zero(self) -> bool {
        self.is_zero()
    }
    fn rational(x: &Rational) -> Self {
        C::rational(x)
    }
    fn negative(self) -> Self {
        self.neg()
    }
}

fn zero(a: Iv) -> bool {
    a.lo == 0.0 && a.hi == 0.0
}
fn add<T: Coef>(a: T, b: T) -> T {
    if a.exact_zero() {
        b
    } else if b.exact_zero() {
        a
    } else {
        a.plus(&b)
    }
}
fn mul<T: Coef>(a: T, b: T) -> T {
    if a.exact_zero() || b.exact_zero() {
        T::zero_()
    } else {
        a.times(&b)
    }
}

impl<const N: usize, const MIX: bool, T: Coef> Jet<N, MIX, T> {
    fn scalar(x: T) -> Self {
        let mut v = Self::zero_();
        v.0[0] = x;
        v
    }
    // Coefficient of a*b, optionally dropping b[0] for formal division.
    fn prod(a: &[T; N], b: &[T; N], k: usize, skip: usize) -> T {
        let mut s = T::zero_();
        for j in skip..=k {
            if !MIX || j % (N / 2) <= k % (N / 2) {
                s = add(s, mul(a[k - j], b[j]));
            }
        }
        s
    }
}
impl<const N: usize, const MIX: bool, T: Coef> JetNum for Jet<N, MIX, T> {
    fn zero_() -> Self {
        Self([T::zero_(); N])
    }
    fn of_f64(x: f64) -> Self {
        Self::scalar(T::of_f64(x))
    }
    fn plus(&self, b: &Self) -> Self {
        Self(std::array::from_fn(|i| add(self.0[i], b.0[i])))
    }
    fn minus(&self, b: &Self) -> Self {
        Self(std::array::from_fn(|i| add(self.0[i], b.0[i].negative())))
    }
    fn times(&self, b: &Self) -> Self {
        // Time series for the angle have no spatial coefficients.
        if N > 9 {
            if self.0[1..].iter().all(|v| v.exact_zero()) {
                return Self(b.0.map(|x| mul(self.0[0], x)));
            }
            if b.0[1..].iter().all(|v| v.exact_zero()) {
                return Self(self.0.map(|x| mul(x, b.0[0])));
            }
        }
        Self(std::array::from_fn(|i| Self::prod(&self.0, &b.0, i, 0)))
    }
    fn quotient(&self, b: &Self) -> Option<Self> {
        let mut q = Self::zero_();
        for i in 0..N {
            let v = add(self.0[i], Self::prod(&q.0, &b.0, i, 1).negative());
            q.0[i] = v.quotient(&b.0[0])?;
        }
        Some(q)
    }
    fn prim(_: Prim, _: &Self) -> Option<Self> {
        None
    }
}

fn polar<const N: usize, const MIX: bool, T: Coef>(
    terms: [&[AffineTerm]; 2],
    lambda: T,
) -> SparseField<Jet<N, MIX, T>> {
    let mut radial = vec![];
    let mut angular = vec![];
    for (axis, component) in terms.iter().enumerate() {
        for ((i, j), a, b) in *component {
            let d = i + j;
            let slope = T::rational(b);
            let mut c = Jet::scalar(add(T::rational(a), mul(lambda, slope)));
            if MIX {
                c.0[N / 2] = slope;
            }
            let x = usize::from(axis == 0);
            radial.push((vec![i + x, j + axis, d], c));
            angular.push((vec![i + axis, j + x, d - 1], if axis == 0 { Jet::zero_().minus(&c) } else { c }));
        }
    }
    SparseField {
        n: 3,
        num: vec![vec![(vec![0, 1, 0], Jet::of_f64(-1.0))], vec![(vec![1, 0, 0], Jet::of_f64(1.0))], radial],
        den: vec![None, None, Some(angular)],
        aux: vec![],
    }
}

// The angle coordinates have no dependence on either initial data or parameter.
// Flatten just the radius jet and the two scalar angle coordinates.
fn coeffs<const N: usize, const MIX: bool>(
    field: &SparseField<Jet<N, MIX>>,
    u: &[Iv],
    p: usize,
) -> Option<Vec<Vec<Iv>>> {
    let r = Jet(u[2..].try_into().ok()?);
    let s = taylor_sparse(field, &[Jet::scalar(u[0]), Jet::scalar(u[1]), r], p)?;
    Some(
        (0..N + 2)
            .map(|i| {
                let (axis, k) = if i < 2 { (i, 0) } else { (2, i - 2) };
                s[axis].iter().map(|a| a.0[k]).collect()
            })
            .collect(),
    )
}
fn rhs<const N: usize, const MIX: bool>(field: &SparseField<Jet<N, MIX>>, u: &[Iv]) -> Option<Vec<Iv>> {
    let r = Jet(u[2..].try_into().ok()?);
    let mut powers = [Jet::of_f64(1.0); 4];
    for i in 1..=3 {
        powers[i] = powers[i - 1].times(&r);
    }
    let eval = |terms: &crate::flow::Sparse<Jet<N, MIX>>| {
        let mut sum = Jet::zero_();
        for (e, v) in terms {
            let mut val = *v;
            for i in 0..2 {
                for _ in 0..e[i] {
                    for x in &mut val.0 {
                        *x = mul(*x, u[i]);
                    }
                }
            }
            sum = sum.plus(&val.times(&powers[e[2]]));
        }
        sum
    };
    let g = eval(&field.num[2]).quotient(&eval(field.den[2].as_ref()?))?;
    let mut result = vec![u[1].neg(), u[0]];
    result.extend(g.0);
    Some(result)
}
fn advance<const N: usize, const MIX: bool>(
    field: &SparseField<Jet<N, MIX>>,
    u: &[Iv],
    h: &Iv,
    c: Iv,
    s: Iv,
    rules: &Rules,
) -> Option<(Vec<Iv>, Vec<Iv>, Iv, Iv)> {
    // Each lifted radius equation has diagonal derivative g_r. Center just
    // that variable for the first two time coefficients, leaving higher
    // orders evaluated on the full input box.
    let mut tmp = u.to_vec();
    tmp[3] = pt(1.0);
    let diagonal = pt(1.0).add(&h.mul(&rhs(field, &tmp)?[3]));
    tmp[3] = u[3];
    let mut linear = vec![u[0].sub(&h.mul(&u[1])), u[1].add(&h.mul(&u[0]))];
    for i in 2..u.len() {
        let m = pt(0.5 * (u[i].lo + u[i].hi));
        tmp[i] = m;
        linear.push(m.add(&h.mul(&rhs(field, &tmp)?[i])).add(&diagonal.mul(&u[i].sub(&m))));
        tmp[i] = u[i];
    }
    let (mut out, tube) = picard::step_with(u, h, rules, |x| rhs(field, x), |x, p| coeffs(field, x, p), Some(&linear))?;
    let mut angular = Iv::zero();
    let mut wr = Iv::zero();
    for (e, v) in field.den[2].as_ref()? {
        let mut t = v.0[0];
        for i in 0..2 {
            for _ in 0..e[i] {
                t = mul(t, tube[i]);
            }
        }
        let mut dr = pt(0.0);
        for _ in 0..e[2] {
            dr = dr.mul(&tube[2]).add(&t);
            t = mul(t, tube[2]);
        }
        wr = wr.add(&dr);
        angular = add(angular, t);
    }
    if angular.lo <= 0.0 || out.iter().any(|a| a.lo > a.hi) {
        return None;
    }
    out[0] = intersect(&out[0], &c)?;
    out[1] = intersect(&out[1], &s)?;
    Some((out, tube, angular, wr))
}

// Taylor's theorem on the initial segment bounds every lower derivative
// by the point jet at its midpoint and the top coefficient over the segment.
fn recenter(center: &[Iv], wide: &mut [Iv], delta: Iv) -> Option<()> {
    let k = wide.len() - 1;
    if k > 24 {
        return None;
    }
    for j in 0..k {
        let mut choose = 1;
        let mut sum = center[j];
        let mut pow = pt(1.0);
        for i in j + 1..=k {
            choose = choose * i / (i - j);
            pow = pow.mul(&delta);
            let coeff = if i == k { wide[k] } else { center[i] };
            sum = sum.add(&coeff.mul(&pt(choose as f64)).mul(&pow));
        }
        wide[j] = intersect(&wide[j], &sum)?;
    }
    Some(())
}
#[derive(Debug)]
struct Enclosure {
    d: Iv,
    dx: Iv,
    dl: Iv,
    dxl: Iv,
    second: Option<(Iv, Iv)>,
    focal: bool,
}

// A second pass when the ordinary reference displacement does not
// separate from zero. The first four normalized spatial coefficients
// use compensated time jets. Their remainder comes from the matching
// projection of the ordinary center tube (the jet system is triangular).
fn sharpen(
    field: &SparseField<Jet<4, false, C>>,
    coarse: &SparseField<Jet<4, false>>,
    state: &mut [C; 6],
    tube: &[Iv],
    step: C,
    rules: &Rules,
) -> Option<()> {
    let order = rules.order + 7;
    let input = [Jet::scalar(state[0]), Jet::scalar(state[1]), Jet(state[2..].try_into().ok()?)];
    let jets = taylor_sparse(field, &input, order - 1)?;
    let rem = coeffs(coarse, &tube[..6], order)?;
    for i in 0..6 {
        let mut a = C::error(rem[i][order]);
        for k in (0..order).rev() {
            a = a.times(&step).plus(&jets[i.min(2)][k].0[i.saturating_sub(2)]);
        }
        state[i] = a;
    }
    Some(())
}
// Independent errors in all nonconstant cubic coefficients of P and Q.
// Projection onto the radial and tangential axes gives each outer
// monomial once and each interior monomial twice. Enclose both sums
// independently, even when the nominal monomial is absent.
fn add_errors<const N: usize, const MIX: bool>(field: &mut SparseField<Jet<N, MIX>>, eps: Iv) {
    if zero(eps) {
        return;
    }
    for d in 1..=3 {
        for i in 0..=d + 1 {
            let err = if i == 0 || i == d + 1 { eps } else { eps.add(&eps) };
            for (list, r) in [(&mut field.num[2], d), (field.den[2].as_mut().unwrap(), d - 1)] {
                let powers = vec![i, d + 1 - i, r];
                if let Some((_, a)) = list.iter_mut().find(|(e, _)| e == &powers) {
                    a.0[0] = a.0[0].add(&err);
                } else {
                    list.push((powers, Jet::scalar(err)));
                }
            }
        }
    }
}
fn turn<const N: usize, const M: usize>(
    terms: [&[AffineTerm]; 2],
    j: Iv,
    base: Iv,
    lambda: Iv,
    rules: &Rules,
    steps: usize,
    potential: Option<&Potential>,
    precise: Option<&Rational>,
    eps: Iv,
) -> Option<Enclosure> {
    let mut radial = polar::<N, false, Iv>(terms, base);
    let mut mixed = polar::<M, true, Iv>(terms, lambda);
    if !zero(eps) && (precise.is_some() || potential.is_some()) {
        return None;
    }
    add_errors(&mut radial, eps);
    add_errors(&mut mixed, eps);
    let m = pt(j.lo + 0.5 * (j.hi - j.lo));
    let offset = j.sub(&m);
    // Scale the formal variable by the half-width to keep the lifted state small.
    let scale = pt(offset.lo.abs().max(offset.hi.abs()));
    let delta = div(&offset, &scale)?;
    let dl = lambda.sub(&base);
    let mut center = vec![Iv::zero(); N + 2];
    center[0] = pt(1.0);
    center[2] = m;
    center[3] = scale;
    let fine = precise.map(|l| (polar::<4, false, C>(terms, C::rational(l)), polar::<4, false, Iv>(terms, base)));
    let mut state: [C; 6] = std::array::from_fn(|i| C::of_f64(center[i].lo));
    let mut wide = center.clone();
    wide[2] = j;
    let mut both = vec![pt(0.0); M + 2];
    both[0] = pt(1.0);
    both[2] = j;
    both[3] = pt(1.0);
    let duration = two_pi();
    let h = pt((duration.lo / steps as f64).next_down());
    let mut integrals = [Iv::zero(); 2];
    for i in 0..steps {
        let (step, time) = if i + 1 == steps {
            (duration.sub(&h.mul(&pt(i as f64))), duration)
        } else {
            (h, h.mul(&pt((i + 1) as f64)))
        };
        if step.lo < 0.0 {
            return None;
        }
        let (c, s) = cos_sin(&time);
        let (new_center, ct, _, _) = advance(&radial, &center, &step, c, s, rules)?;
        center = new_center;
        if let Some((f, g)) = &fine {
            let hs = C::of_f64(h.lo);
            let dt = if i + 1 == steps { C::duration().minus(&hs.times(&C::of_f64(i as f64))) } else { hs };
            sharpen(f, g, &mut state, &ct, dt, rules)?;
            for k in 0..6 {
                center[k] = intersect(&center[k], &state[k].interval())?;
            }
        }
        let (next, tube, w, wr) = advance(&radial, &wide, &step, c, s, rules)?;
        wide = next;
        if let Some(h) = potential {
            let a = h.integrand(tube[2], div(&tube[3], &scale)?, w, wr)?;
            for k in 0..2 {
                integrals[k] = integrals[k].add(&step.mul(&a[k]));
            }
        }
        recenter(&center[2..], &mut wide[2..], delta)?;
        both = advance(&mixed, &both, &step, c, s, rules)?.0;
        let mut factor = pt(1.0);
        for k in 0..M / 2 {
            both[2 + k] = intersect(&both[2 + k], &div(&wide[2 + k], &factor)?.add(&dl.mul(&both[2 + M / 2 + k])))?;
            factor = factor.mul(&scale);
        }
    }
    let mut dx = div(&wide[3], &scale)?.sub(&pt(1.0));
    let mut dc = center[2].sub(&m);
    if fine.is_some() {
        dc = intersect(&dc, &state[2].minus(&C::of_f64(m.lo)).interval())?;
        let mut shifted = center[2..].to_vec();
        shifted[1] = state[3].minus(&C::of_f64(scale.lo)).interval();
        let mut bounds = wide[2..].to_vec();
        bounds[0] = bounds[0].add(&pt(1.0).neg().mul(&scale).mul(&delta));
        bounds[1] = bounds[1].sub(&scale);
        recenter(&shifted, &mut bounds, delta)?;
        dx = intersect(&dx, &div(&bounds[1], &scale)?)?;
    }
    let d = dc.add(&offset.mul(&dx));
    let mut enc = Enclosure { d, dx, dl: both[2 + M / 2], dxl: both[3 + M / 2], focal: false, second: None };
    if M == 6 {
        let two = pt(2.);
        enc.second = Some((div(&wide[4].mul(&two), &scale.mul(&scale))?, both[7].mul(&two)));
    }
    if let Some((a, b)) = potential.and_then(|h| h.endpoint(j, wide[2], integrals)) {
        enc.d = intersect(&d, &a)?;
        enc.dx = intersect(&dx, &b)?;
        enc.focal = true;
    }
    Some(enc)
}
pub(super) fn pair(x: &Value) -> Result<(Rational, Rational), String> {
    if x.as_array().map(Vec::len) != Some(2) {
        return Err("ordered pair expected".into());
    }
    let (a, b) = (q(&x[0])?, q(&x[1])?);
    if a >= b {
        return Err("strictly ordered bounds expected".into());
    }
    Ok((a, b))
}
pub(super) fn bounds(p: &(Rational, Rational)) -> Iv {
    Iv { lo: Iv::from_q(&p.0).lo, hi: Iv::from_q(&p.1).hi }
}
pub(crate) fn call(input: &Value) -> Result<Value, String> {
    let width = input.get("coefficient_radius").map(q).transpose()?.unwrap_or_default();
    if width < 0 {
        return Err("negative coefficient radius".into());
    }
    let radius = Iv::from_q(&width).hi;
    let eps = Iv { lo: -radius, hi: radius };
    if input["m"] != 1 || input["box"].as_array().map(Vec::len) != Some(1) {
        return Err("one parameter expected".into());
    }
    let graph = input.get("criterion").is_some_and(|v| v == "graph");
    let fold = match input.get("criterion") {
        None => false,
        Some(v) if v == "monotone" || v == "graph" => false,
        Some(v) if v == "one_maximum" => true,
        _ => return Err("expected graph, monotone or one_maximum".into()),
    };
    let par = pair(&input["box"][0])?;
    let lambda0 = q(&input["lambda0"])?;
    if !(par.0 < lambda0 && lambda0 < par.1) {
        return Err("interior reference required".into());
    }
    let alpha = q(&input["alpha"])?;
    if alpha <= 0 {
        return Err("positive parameter margin required".into());
    }
    let ray = pair(&input["ray"])?;
    if ray.0 <= 0 {
        return Err("positive ray expected".into());
    }
    let (p, v) = (affine_terms(&input["P"])?, affine_terms(&input["Q"])?);
    if p.iter().chain(&v).any(|((i, j), _, _)| !(1..=3).contains(&(i + j))) {
        return Err("expected degrees one to three".into());
    }
    let segments =
        input["segments"].as_array().ok_or("segments expected")?.iter().map(pair).collect::<Result<Vec<_>, _>>()?;
    if segments.is_empty() || segments.iter().any(|(a, b)| a <= &ray.0 || b >= &ray.1) {
        return Err("interior segments required".into());
    }
    let rules = Rules::standard();
    let lambda = bounds(&par);
    let base = Iv::from_q(&lambda0);
    let l = Iv::from_q(&par.0).sub(&base);
    let r = Iv::from_q(&par.1).sub(&base);
    let mut normal = Iv::zero();
    for ((i, j), a, b) in &v {
        if *j != 0 {
            continue;
        }
        let mut t = Iv::from_q(a).add(&Iv::from_q(b).mul(&lambda));
        for _ in 1..*i {
            t = t.mul(&bounds(&ray));
        }
        normal = normal.add(&t);
    }
    if width != 0 {
        let span = bounds(&ray);
        normal = normal.add(&eps).add(&eps.mul(&span)).add(&eps.mul(&span).mul(&span));
    }
    if normal.lo <= 0.0 {
        return Err("positive transversality required on the ray".into());
    }
    let iv = |x: Iv| json!([x.lo, x.hi]);
    let potential = if width == 0 { Potential::build([&p, &v], &lambda0) } else { None };
    let results: Vec<_> = segments
        .par_iter()
        .map(|seg| {
            let j = bounds(seg);
            let mut out = json!({"segment":[seg.0.to_string(),seg.1.to_string()],"proved":false});
            // Retry only in time. No spatial subdivision, even on failure.
            let mut precise = false;
            for round in 0..=rules.refinements {
                let level = round.saturating_sub(usize::from(precise));
                if level >= rules.refinements {
                    break;
                }
                let steps = rules.steps_per_turn << level;
                let driver = if (precise || width != 0) && fold {
                    turn::<9, 6>
                } else if precise {
                    turn::<9, 4>
                } else {
                    turn::<6, 4>
                };
                let Some(enc) = driver(
                    [&p, &v],
                    j,
                    base,
                    lambda,
                    &rules,
                    steps,
                    potential.as_ref(),
                    precise.then_some(&lambda0),
                    eps,
                ) else {
                    continue;
                };
                out = json!({"segment":[seg.0.to_string(),seg.1.to_string()],"proved":false,"steps":steps});
                let Enclosure { d, dx, dl, dxl, focal, second } = enc;
                out["compensated"] = json!(precise);
                out["focal_intersection"] = json!(focal);
                let endpoint = j.add(&d).add(&lambda.sub(&base).mul(&dl));
                let left = d.add(&l.mul(&dl));
                let right = d.add(&r.mul(&dl));
                out["reference"] = iv(d);
                out["dx_reference"] = iv(dx);
                out["dl"] = iv(dl);
                out["dxl"] = iv(dxl);
                out["endpoint"] = iv(endpoint);
                out["left"] = iv(left);
                out["right"] = iv(right);
                if dl.lo <= Iv::from_q(&alpha).hi
                    || endpoint.lo <= Iv::from_q(&ray.0).hi
                    || endpoint.hi >= Iv::from_q(&ray.1).lo
                {
                    continue;
                }
                if left.hi >= 0. || right.lo <= 0. {
                    // A tiny parameter window can hide both face signs.
                    if width == 0 && !precise && d.lo <= 0. && d.hi >= 0. {
                        precise = true;
                    }
                    continue;
                }
                let Some(shift) = div(&d.neg(), &dl) else {
                    return out;
                };
                let dx_zero = dx.add(&shift.mul(&dxl));
                out["at_root"] = iv(dx_zero);
                out["lambda"] = iv(base.add(&shift));
                if graph {
                    out["proved"] = json!(true);
                    break;
                }
                if let Some((dxx, dxxl)) = second {
                    let xx = dxx.add(&shift.mul(&dxxl));
                    out["dxx_at_root"] = iv(xx);
                    out["dxx_reference"] = iv(dxx);
                    out["dxxl"] = iv(dxxl);
                    if dx_zero.lo <= 0. && dx_zero.hi >= 0. && xx.lo > 0. {
                        out["positive_curvature"] = json!(true);
                        out["proved"] = json!(true);
                        break;
                    }
                }
                if dx_zero.lo > 0.0 || dx_zero.hi < 0.0 {
                    out["slope"] = iv(div(&dx_zero.neg(), &dl).unwrap());
                    out["proved"] = json!(true);
                    break;
                }
                if width == 0 && !precise {
                    precise = true;
                    continue;
                }
                // Bound the time-refinement cost of a possible fold.
                if level >= rules.doublings.min(2) {
                    break;
                }
            }
            out
        })
        .collect();
    let connected = segments.windows(2).all(|s| s[0].1 == s[1].0);
    if graph {
        let proved = connected && results.iter().all(|r| r["proved"] == true);
        return Ok(json!({"proved":proved,"segments":results,"normal":iv(normal),"connected":connected,
            "coefficient_radius":input.get("coefficient_radius").cloned().unwrap_or(json!(0)),"criterion":"graph"}));
    }
    if fold {
        // For f(x)=d_x(x,Lambda(x)), each zero satisfies f'=d_xx>0.
        // Opposite endpoint signs imply exactly one zero, a simple fold.
        let proved = connected
            && results[0]["at_root"][1].as_f64().is_some_and(|x| x < 0.)
            && results[results.len() - 1]["at_root"][0].as_f64().is_some_and(|x| x > 0.)
            && results.iter().all(|r| r["proved"] == true);
        return Ok(json!({"proved":proved,"segments":results,"normal":iv(normal),"connected":connected,
            "coefficient_radius":input.get("coefficient_radius").cloned().unwrap_or(json!(0)),"criterion":"one_maximum"}));
    }
    let repelling = results.iter().all(|x| x["at_root"][0].as_f64().is_some_and(|v| v > 0.0));
    let attracting = results.iter().all(|x| x["at_root"][1].as_f64().is_some_and(|v| v < 0.0));
    let proved = connected && (repelling || attracting) && results.iter().all(|x| x["proved"] == true);
    Ok(json!({"proved":proved,"segments":results,"normal":iv(normal),"connected":connected,
         "coefficient_radius":input.get("coefficient_radius").cloned().unwrap_or(json!(0)),"stability":if !proved{"unresolved"}else if repelling{"repelling"}else{"attracting"}}))
}

pub(crate) mod wall;
