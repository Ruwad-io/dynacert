//! Orthant families from THEORIE-BANAJI-GENERALE, section 6. Reconstruct the
//! certificate from the factored normalized equations, never from a grid.
mod common;
use dynacert::algebra::{compact, constant, difference as sub, product_ as mul, sum_ as add, variable, P};
use dynacert::nonexistence::monomials;
use serde_json::{json, Value};

const OPEN: &str = "positive";
const CLOSED: &str = "nonnegative";

fn polynomial(p: &P) -> Value {
    let p = compact(p);
    let mon: Vec<_> = monomials(&p).into_iter().map(|(e, c)| json!([e, c.to_string()])).collect();
    json!({"deg":p.deg,"monomials":mon})
}
fn sq(p: &P) -> P {
    mul(p, p)
}

fn input(params: &[&str], field: [P; 4], mode: &str, weight: Option<(P, P)>) -> Value {
    let [p, q, r, s] = field.each_ref().map(polynomial);
    let mut v = json!({"parameters":params,"P":p,"Q":q,"R":r,"S":s,"mode":mode});
    if let Some((a, b)) = weight {
        v["weight_num"] = polynomial(&a);
        v["weight_den"] = polynomial(&b);
    }
    v
}

fn shifted_source(stable: bool) -> Value {
    let [s, a, b, d] = [0, 1, 2, 3].map(|i| variable(4, i));
    let one = constant(4, 1.into());
    let u = add(&one, &a);
    let ab = add(&one, &b);
    let base = sub(&sq(&u), &one);
    let (p0, s0) = if stable { (ab.clone(), mul(&base, &add(&one, &d))) } else { (add(&ab, &d), base) };
    let v = sq(&add(&mul(&u, &s), &one));
    let field = [mul(&p0, &v), mul(&p0, &s), mul(&s0, &mul(&ab, &v)), mul(&s0, &add(&one, &mul(&b, &s)))];
    if stable {
        let num = add(&add(&sq(&u), &one), &add(&b, &b));
        input(&[OPEN, CLOSED, CLOSED], field, "dulac", Some((num, mul(&s0, &sq(&add(&u, &one))))))
    } else {
        input(&[OPEN, CLOSED, OPEN], field, "energy", None)
    }
}

fn zero_offset(stable: bool) -> Value {
    let [s, u, d] = [0, 1, 2].map(|i| variable(3, i));
    let one = constant(3, 1.into());
    let (a, b) = if stable { (one.clone(), add(&one, &d)) } else { (add(&one, &d), one.clone()) };
    let field = [mul(&a, &sq(&s)), mul(&a, &s), mul(&b, &sq(&s)), mul(&b, &sub(&u, &mul(&sub(&u, &one), &s)))];
    if stable {
        input(&[OPEN, CLOSED], field, "dulac", Some((one.clone(), one)))
    } else {
        input(&[OPEN, OPEN], field, "monotone", None)
    }
}

fn constant_source(stable: bool) -> Value {
    let [s, v, w, d] = [0, 1, 2, 3].map(|i| variable(4, i));
    let one = constant(4, 1.into());
    let (a, l) = if stable { (add(&one, &v), add(&v, &d)) } else { (add(&one, &add(&v, &d)), v) };
    let u = add(&one, &w);
    let q = mul(&u, &s);
    let field = [
        mul(&u, &add(&mul(&a, &sq(&s)), &one)),
        q.clone(),
        mul(&l, &add(&mul(&add(&mul(&u, &a), &one), &sq(&s)), &w)),
        mul(&l, &q),
    ];
    if stable {
        input(&[OPEN, CLOSED, CLOSED], field, "dulac", Some((u, l)))
    } else {
        input(&[OPEN, CLOSED, OPEN], field, "monotone", None)
    }
}

#[test]
fn six_symbolic_domains() {
    for (name, make) in
        [("shifted", shifted_source as fn(bool) -> Value), ("zero", zero_offset), ("constant", constant_source)]
    {
        for stable in [false, true] {
            let d = make(stable);
            let result = common::call("lienard", &d).unwrap();
            let side = if stable { "stable" } else { "unstable" };
            let file = format!("banaji-cycle/sorties/lienard/{name}-{side}.json");
            if let Some(path) = common::data_root(&file) {
                let saved: Value = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
                assert_eq!(saved, d);
            }
            if !stable {
                assert_eq!(result["if_present"], "hyperbolic_attracting");
            }
            assert_eq!(result["verdict"], "proved", "{name} stable={stable} {result}");
            assert_eq!(result["conclusion"], if stable { "no_periodic_orbit" } else { "at_most_one_periodic_orbit" });
        }
    }
}

#[test]
fn failure_of_sufficient_conditions_is_inconclusive() {
    let mut d = shifted_source(false);
    d["mode"] = json!("monotone");
    let r = common::call("lienard", &d).unwrap();
    assert_eq!(r["failed"], "decreasing_H_below_one");
    d["mode"] = json!("energy");
    d["parameters"][2] = json!(CLOSED);
    let r = common::call("lienard", &d).unwrap();
    assert_eq!(r["failed"], "source");
    let mut d = shifted_source(false);
    d["R"]["monomials"][0][1] = json!(100);
    assert_eq!(common::call("lienard", &d).unwrap()["failed"], "simple_restoring_zero");
    let mut d = zero_offset(true);
    d["weight_num"]["monomials"][0][1] = json!(2);
    assert_eq!(common::call("lienard", &d).unwrap()["verdict"], "not_concluded");
}

#[test]
fn malformed_inputs_are_refused() {
    let mut d = zero_offset(true);
    d["weight_num"] = d["Q"].clone();
    assert!(common::call("lienard", &d).is_err());
    let mut d = constant_source(false);
    d["P"]["monomials"][0][0][0] = json!(1u64 << 32);
    assert!(common::call("lienard", &d).is_err());
    let mut d = constant_source(false);
    d["P"]["deg"][0] = json!(u64::MAX);
    assert!(common::call("lienard", &d).is_err());
    let mut d = shifted_source(false);
    d["parameters"] = json!([OPEN]);
    assert!(common::call("lienard", &d).is_err());
    let mut d = shifted_source(false);
    d["unknown"] = json!(true);
    assert!(common::call("lienard", &d).is_err());
    assert!(common::call("lienard", &json!({})).is_err());
}

#[test]
fn no_parameters_and_a_zero_at_the_join() {
    // s' = s^2 - sy, y' = s^2 - y. The tilted damping is (s-1)^2.
    let s = variable(1, 0);
    let one = constant(1, 1.into());
    let d = input(&[], [sq(&s), s.clone(), sq(&s), one.clone()], "dulac", Some((one.clone(), one)));
    assert_eq!(common::call("lienard", &d).unwrap()["conclusion"], "no_periodic_orbit");
}

#[test]
fn constant_source_time_scaling_must_preserve_the_equilibrium() {
    let mut d = constant_source(false);
    d["Q"] = d["S"].clone();
    assert_eq!(common::call("lienard", &d).unwrap()["failed"], "simple_restoring_zero");
}
