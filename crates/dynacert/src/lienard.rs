//! Exact cycle tests for s' = P(s)-Q(s)y, y' = R(s)-S(s)y on the positive quadrant.
//! Parameters occupy the remaining axes. All inequalities are uniform on the
//! specified open or closed parameter half-lines. See LIENARD.md for the proof.
use crate::algebra::{compact, derivative, difference as sub, product_ as mul, scale, sum_, P};
use crate::bernstein::Prepare;
use crate::poly::substitute_affine;
use rug::Rational;
use serde_json::{json, Value};

/// Resource limits for dense tensor products, not numerical tolerances.
pub struct Rules {
    max_parameters: usize,
    max_degree: usize,
}

impl Rules {
    pub fn standard() -> Self {
        // Four axes of input degree <= 4 keep even products of eight
        // factors at or below 33^4 rational coefficients per intermediate tensor.
        Self { max_parameters: 3, max_degree: 4 }
    }
}

fn neg(p: &P) -> P {
    scale(p, &Rational::from(-1))
}

// Numerator of -(a/b)' over b^2. The caller must establish b != 0.
fn falling(a: &P, b: &P) -> P {
    sub(&mul(a, &derivative(b, 0)), &mul(&derivative(a, 0), b))
}

fn coefficient(p: &P, k: usize) -> P {
    let width = p.step(0);
    let mut deg = p.deg.clone();
    deg[0] = 0;
    P { deg, c: p.c[k * width..(k + 1) * width].to_vec() }
}

// Polynomial quotient by 1-s. The last cumulative coefficient is the remainder at 1.
fn restoring(b: &P) -> Option<P> {
    let mut c = b.clone();
    let width = c.step(0);
    for i in width..c.c.len() {
        let v = c.c[i - width].clone();
        c.c[i] += v;
    }
    c.c[c.c.len() - width..].iter().all(|v| *v == 0).then(|| compact(&c))
}

fn shifted(p: &P) -> P {
    let mut x = p.clone();
    x.per_axis(0, &|a| substitute_affine(a, &Rational::from(1), &Rational::from(1)));
    x
}

// Bernstein in s on (0,1), ordinary powers on the parameter orthant.
fn unit(p: &P) -> P {
    Prepare::<Rational>::new(p).prefix_coefficients(&[(Rational::new(), Rational::from(1))])
}

fn nonnegative(p: &P) -> bool {
    p.c.iter().all(|a| *a >= 0)
}

struct Domain {
    closed: Vec<bool>,
}

impl Domain {
    // All basis functions of the first axis are strictly positive in
    // the open chart. A term must survive with ALL closed parameters zero.
    fn strict(&self, p: &P) -> bool {
        nonnegative(p)
            && p.c.iter().enumerate().any(|(i, a)| {
                *a > 0
                    && self
                        .closed
                        .iter()
                        .enumerate()
                        .all(|(j, &closed)| !closed || (i / p.step(j + 1)) % (p.deg[j + 1] + 1) == 0)
            })
    }

    fn read(&self, d: &Value, name: &str, rules: &Rules) -> Result<P, String> {
        let data = &d[name];
        if data.as_object().is_none_or(|o| o.len() != 2) {
            return Err(format!("{name}: expected deg and monomials"));
        }
        let deg = data["deg"].as_array().ok_or_else(|| format!("missing {name}.deg"))?;
        if deg.len() != self.closed.len() + 1
            || deg.iter().any(|x| x.as_u64().is_none_or(|k| k > rules.max_degree as u64))
        {
            return Err(format!("{name}: expected one degree per axis, each <= {}", rules.max_degree));
        }
        let terms = data["monomials"].as_array().ok_or_else(|| format!("missing {name}.monomials"))?;
        for t in terms {
            if t.as_array().is_none_or(|a| a.len() != 2) {
                return Err(format!("{name}: expected [exponents, coefficient]"));
            }
            // Validate before the shared parser converts exponents to usize.
            let exponents = t[0].as_array().ok_or("lienard: missing exponents")?;
            if exponents.len() != deg.len()
                || exponents.iter().any(|k| k.as_u64().is_none_or(|v| v > rules.max_degree as u64))
            {
                return Err(format!("{name}: invalid exponents"));
            }
        }
        crate::scale::poly_json(data).map(|p| compact(&p))
    }
}

/// Check one of the three sufficient conditions. Failure of an inequality
/// is never interpreted as existence of a cycle or failure of uniqueness.
pub fn call_json(d: &Value, rules: &Rules) -> Result<Value, String> {
    let mode = d["mode"].as_str().ok_or("lienard: mode missing")?;
    for key in d.as_object().ok_or("lienard: object expected")?.keys() {
        if !(matches!(key.as_str(), "mode" | "parameters" | "P" | "Q" | "R" | "S")
            || mode == "dulac" && matches!(key.as_str(), "weight_num" | "weight_den"))
        {
            return Err(format!("lienard: unexpected field {key}"));
        }
    }
    let params = d["parameters"].as_array().ok_or("lienard: parameters missing")?;
    if params.len() > rules.max_parameters {
        return Err(format!("lienard: at most {} parameters", rules.max_parameters));
    }
    let closed = params
        .iter()
        .map(|p| match p.as_str() {
            Some("positive") => Ok(false),
            Some("nonnegative") => Ok(true),
            _ => Err("lienard: expected positive or nonnegative"),
        })
        .collect::<Result<Vec<_>, _>>()?;
    let domain = Domain { closed };
    let read = |k| domain.read(d, k, rules);
    let (p, q, r, s) = (read("P")?, read("Q")?, read("R")?, read("S")?);
    let weight = match mode {
        "dulac" => {
            let (a, b) = (read("weight_num")?, read("weight_den")?);
            if a.deg[0] != 0 || b.deg[0] != 0 || b.c.iter().all(|v| *v == 0) {
                return Err("lienard: weight must depend on parameters only, with nonzero denominator".into());
            }
            Some((a, b))
        }
        "monotone" | "energy" => None,
        _ => return Err("lienard: expected dulac, monotone or energy".into()),
    };
    let mut checks = vec![];
    macro_rules! check {
        ($name:literal,$test:expr) => {
            if !$test {
                return Ok(json!({"verdict":"not_concluded","mode":mode,"failed":$name,"checks":checks}));
            }
            checks.push($name);
        }
    }
    let strict = |p: &P| domain.strict(p);
    check!("positive_P_Q_R", strict(&p) && strict(&q) && strict(&r));
    let n = sum_(&mul(&s, &q), &falling(&p, &q));
    let b = compact(&sub(&mul(&s, &p), &mul(&q, &r)));
    if let Some((num, den)) = weight {
        check!("positive_denominator", strict(&den));
        let k = compact(&sub(&mul(&den, &n), &mul(&num, &b)));
        check!("weighted_divergence", strict(&unit(&k)) && strict(&shifted(&k)));
        return Ok(json!({"verdict":"proved","mode":mode,"conclusion":"no_periodic_orbit","checks":checks}));
    }
    let restoring = restoring(&b);
    check!("simple_restoring_zero", restoring.as_ref().is_some_and(strict));
    let n_right = shifted(&n);
    check!("source", strict(&neg(&coefficient(&n_right, 0))));
    let h_sign = falling(&n, &b);
    check!("decreasing_H_above_one", strict(&shifted(&h_sign)));
    if mode == "monotone" {
        check!("decreasing_H_below_one", strict(&unit(&h_sign)));
    } else {
        check!("negative_damping_above_one", strict(&neg(&n_right)));
        let c = restoring.expect("restoring factor was checked");
        check!("potential_weight", nonnegative(&falling(&c, &mul(&q, &q))));
        let (num, den) = (coefficient(&n, 0), coefficient(&b, 0));
        check!("positive_tilt", strict(&num) && strict(&den));
        let k = compact(&sub(&mul(&den, &n), &mul(&num, &b)));
        let mut weights = vec![0; k.nvars()];
        weights[0] = 1;
        let order = crate::scale::order(&k, &weights).unwrap_or(0);
        check!("quadratic_after_deflation", k.deg[0] == order + 2);
        let reduced = shifted(&crate::scale::chart(&k, &weights, 0, true, order).q);
        check!(
            "asymmetric_roots",
            strict(&neg(&coefficient(&reduced, 0)))
                && strict(&coefficient(&reduced, 1))
                && strict(&coefficient(&reduced, 2))
        );
        let denominator = mul(&b, &q);
        check!("decreasing_M_zero", strict(&unit(&falling(&mul(&n, &p), &denominator))));
        check!("decreasing_M_tilt", strict(&unit(&falling(&mul(&k, &p), &denominator))));
    }
    Ok(
        json!({"verdict":"proved","mode":mode,"conclusion":"at_most_one_periodic_orbit","if_present":"hyperbolic_attracting","checks":checks}),
    )
}
