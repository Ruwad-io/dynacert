//! Strict polynomial barriers for scalar shooting equations and two normalized
//! planar families. Only rational inequalities authorize conclusions. See SHOOTING.md.
use crate::algebra::{derivative, difference as sub, embed, product_ as mul, scale, sum_ as add, P};
use crate::api::q;
use crate::arith::binom;
use crate::bernstein::Prepare;
use crate::lp::{solve_lp, Engine, Form, LpProblem, Status};
use rug::Rational as Q;
use serde_json::{json, Value};
use std::cmp::Ordering::{self, Greater, Less};

pub struct Rules {
    degrees: &'static [usize],
    steps: usize,
    rounds: usize,
}

impl Rules {
    pub fn standard() -> Self {
        // Geometric degree ladder and a bounded number of relinearizations.
        // This only limits discovery. A supplied proof may have any degree.
        Self { degrees: &[2, 4, 8, 16], steps: 5, rounds: u32::BITS as usize }
    }
}

fn vector(d: &Value) -> Result<Vec<Q>, String> {
    let xs = d.as_array().filter(|v| !v.is_empty()).ok_or("nonempty coefficient array required")?;
    xs.iter().map(q).collect()
}

fn poly(c: Vec<Q>) -> P {
    P { deg: vec![c.len() - 1], c }
}

fn basis(n: usize) -> Vec<P> {
    (0..=n)
        .map(|i| {
            let mut c = vec![Q::new(); n + 1];
            for j in i..=n {
                c[j] = Q::from(binom(n, i) * binom(n - i, j - i));
                if (j - i) % 2 == 1 {
                    c[j] *= -1;
                }
            }
            poly(c)
        })
        .collect()
}

/// w(x) p p' = f0(x) + f1(x) p + f2(x) p².
struct Equation {
    f0: P,
    f1: P,
    f2: P,
    weight: P,
}

impl Equation {
    fn residual(&self, p: &P) -> P {
        let drift = add(&self.f1, &mul(&self.f2, p));
        add(&self.f0, &mul(p, &sub(&drift, &mul(&self.weight, &derivative(p, 0)))))
    }
    fn variation(&self, p: &P, h: &P) -> P {
        let drift = add(&self.f1, &scale(&mul(&self.f2, p), &2.into()));
        sub(&mul(&drift, h), &mul(&self.weight, &derivative(&mul(p, h), 0)))
    }
    fn degree(&self, n: usize) -> usize {
        self.f0.deg[0]
            .max(self.f1.deg[0] + n)
            .max(self.f2.deg[0] + 2 * n)
            .max((self.weight.deg[0] + 2 * n).saturating_sub(1))
    }
}

fn coefficients(p: &P, d: usize) -> Vec<Q> {
    Prepare::<Q>::new(&embed(p, &[d])).coefficients(&vec![(0.into(), 1.into())]).c
}

fn combine(base: &[P], controls: &[Q]) -> P {
    base.iter().zip(controls).fold(poly(vec![Q::new()]), |p, (b, v)| add(&p, &scale(b, v)))
}

// Extra tail constraint for the normalized phase portrait. Together with
// Q(p(1)) > 0, 2 p(1) < ell selects the component below the smaller root.
fn judge(eq: &Equation, p: &P, controls: &[Q], lower: bool, ell: Option<&Q>) -> Option<Value> {
    let n = controls.len() - 1;
    let last = &controls[n];
    if controls.iter().any(|c| c <= &0) || (!lower && ell.is_some_and(|l| last.clone() * 2i32 >= *l)) {
        return None;
    }
    let signed = if lower { eq.residual(p) } else { scale(&eq.residual(p), &(-1).into()) };
    let pre = Prepare::<Q>::new(&embed(&signed, &[eq.degree(n)]));
    let unit = vec![(0.into(), 1.into())];
    if crate::verdict::cell(&pre, &unit) != crate::Issue::Proved {
        return None;
    }
    let margin = pre.coefficients(&unit).c.into_iter().min()?;
    Some(
        json!({"side":if lower {"lower"}else{"upper"},"controls":controls.iter().map(ToString::to_string).collect::<Vec<_>>(),
        "degree":n,"residual_degree":eq.degree(n),"margin":margin.to_string()}),
    )
}

fn replay(eq: &Equation, proof: &Value, ell: Option<&Q>) -> Result<Option<Value>, String> {
    let controls = vector(&proof["controls"])?;
    let lower = match proof["side"].as_str() {
        Some("lower") => true,
        Some("upper") => false,
        _ => return Err("side must be lower or upper".into()),
    };
    let p = combine(&basis(controls.len() - 1), &controls);
    Ok(judge(eq, &p, &controls, lower, ell))
}

fn attempt(
    eq: &Equation,
    ell: &Q,
    start: &Q,
    end: &Q,
    n: usize,
    steps: usize,
    lower: bool,
    log: &mut Vec<Value>,
) -> Option<Value> {
    let base = basis(n);
    let mut controls: Vec<Q> =
        (0..=n).map(|i| (start.clone() * (n - i) as u32 + end.clone() * i as u32) / n as u32).collect();
    let d = eq.degree(n);
    let sign = if lower { 1.0 } else { -1.0 };
    for k in 0..=steps {
        let p = combine(&base, &controls);
        if let Some(proof) = judge(eq, &p, &controls, lower, Some(ell)) {
            return Some(proof);
        }
        if k == steps {
            break;
        }
        let mut psi: Vec<_> = coefficients(&eq.residual(&p), d).iter().map(|q| sign * q.to_f64()).collect();
        psi.extend(controls.iter().map(Q::to_f64));
        if !lower {
            psi.push(ell.to_f64() - 2.0 * controls[n].to_f64());
        }
        let mut l = Vec::new();
        for (i, h) in base.iter().enumerate() {
            for (j, a) in coefficients(&eq.variation(&p, h), d).into_iter().enumerate() {
                if a != 0 {
                    l.push((j, i, sign * a.to_f64()));
                }
            }
            l.push((d + 1 + i, i, 1.0));
        }
        if !lower {
            l.push((psi.len() - 1, n, -2.0));
        }
        if psi.iter().any(|v| !v.is_finite()) || l.iter().any(|t| !t.2.is_finite()) {
            return None;
        }
        let sol =
            solve_lp(&LpProblem { n_rows: psi.len(), n_base: n + 1, l, psi, c: 0.0, form: Form::Margin }, Engine::Auto);
        log.push(json!({"degree":n,"lower":lower,"engine":sol.engine,"fallback":sol.fallback}));
        if sol.status != Status::Optimal || sol.primal.len() != controls.len() {
            return None;
        }
        for (c, step) in controls.iter_mut().zip(sol.primal) {
            *c = Q::from_f64(c.to_f64() + step)?;
        }
    }
    None
}

// Sign of t + u alpha where 2 alpha = ell - sqrt(discriminant).
fn sign(t: Q, u: Q, ell: &Q, disc: &Q) -> Ordering {
    let h = t * 2i32 + u.clone() * ell;
    if disc == &0 || u == 0 || h.cmp0() != u.cmp0() {
        return (if h == 0 && disc > &0 { -u } else { h }).cmp0();
    }
    let cmp = (h.clone() * h).cmp(&(u.clone() * &u * disc));
    if u > 0 {
        cmp
    } else {
        cmp.reverse()
    }
}

fn count(one: bool, reason: &str) -> Value {
    json!({"status":"proved","cycles":if one{1}else{0},"reason":reason})
}

fn report(proof: Option<Value>, family: bool) -> Value {
    if let Some(p) = proof {
        let mut r = if family { count(p["side"] == "upper", "barrier") } else { json!({"status":"proved"}) };
        r["proof"] = p;
        r
    } else {
        json!({"status":"not_concluded"})
    }
}

pub fn call_json(d: &Value, rules: &Rules) -> Result<Value, String> {
    let family = d["family"].as_str().ok_or("family required")?;
    let threshold = match d.get("task") {
        None => false,
        Some(v) if v == "threshold" && family != "scalar" && d.get("mu").is_none() && d.get("proof").is_none() => true,
        _ => return Err("threshold requires just a planar family and its shape parameters".into()),
    };
    let proof = d.get("proof");
    if family == "scalar" {
        let read = |k: &str| vector(&d[k]).map(poly);
        let eq = Equation { f0: read("f0")?, f1: read("f1")?, f2: read("f2")?, weight: read("weight")? };
        // Nonnegative Bernstein coefficients, at least one positive,
        // suffice for strict positivity on the open interval.
        let w = coefficients(&eq.weight, eq.weight.deg[0]);
        if w.iter().any(|c| c < &0) || w.iter().all(|c| c == &0) {
            return Err("weight must have nonnegative Bernstein coefficients with at least one positive".into());
        }
        return Ok(report(replay(&eq, proof.ok_or("proof required")?, None)?, false));
    }
    let one = Q::from(1);
    let (a, b, hopf) = match family {
        "shifted" => {
            let a = q(&d["a"])?;
            let b = q(&d["b"])?;
            if !(0..1).contains(&a) || b <= -1 || (a > 0 && b < 0) {
                return Err("invalid shifted parameters".into());
            }
            let hopf = (one.clone() - a.clone() * &a) / (one.clone() + &b);
            (a, b, hopf)
        }
        "constant" => {
            let a2 = q(&d["a_squared"])?;
            let g = q(&d["gamma"])?;
            if g <= 0 || g > a2 || a2 >= 1 {
                return Err("require 0 < gamma <= a_squared < 1".into());
            }
            let hopf = one.clone() - &a2;
            (a2, g, hopf)
        }
        _ => return Err("unknown shooting family".into()),
    };
    if threshold {
        return bracket(d, hopf, rules);
    }
    let mu = q(&d["mu"])?;
    if mu <= 0 {
        return Err("mu must be positive".into());
    }
    let (b, ell, k) = if family == "constant" {
        (Q::new(), one.clone() - &mu, mu.clone() * b)
    } else {
        let ell = one.clone() - mu.clone() * &b;
        (b, ell, mu.clone())
    };
    let disc = ell.clone() * &ell - k * 4i32;
    let roots = ell > 0 && ell < 2 && disc >= 0;
    if proof.is_some() && (mu >= hopf || !roots || a == 0 || b == 0) {
        return Err("barrier replay requires the positive shifted family below Hopf with physical roots".into());
    }
    if mu >= hopf {
        return Ok(count(false, "trace"));
    }
    if !roots {
        return Ok(count(true, "no_escape_direction"));
    }
    // For the constant family a stores a_squared, the comparison target.
    let cmp = |t: Q, u: Q| sign(t, u, &ell, &disc);
    let ca = cmp(ell.clone() - &a, (-1).into());
    let z = one.clone() - &a;
    if proof.is_none() {
        if b == 0 || a == 0 || ca != Less {
            return Ok(count(ca == Less, "larger_root"));
        }
        if cmp(z.clone(), (-1).into()) != Greater {
            return Ok(count(true, "smaller_root"));
        }
        // H = a² - C(1-alpha); reduce alpha² = ell alpha - mu.
        let h = a.clone() * &a + &mu - &ell;
        if cmp(h.clone(), one.clone()) != Greater {
            return Ok(count(false, "rational_lower"));
        }
        let diff = z.clone() - &ell;
        if cmp(h - mu.clone() * (z * 2i32 - &ell), one.clone() + &mu - diff.clone() * diff) != Less {
            return Ok(count(true, "rational_upper"));
        }
    }
    let m = mu.clone() / &a;
    let eq = Equation {
        f0: poly(vec![m.clone(), -m.clone() - &mu]),
        f1: poly(vec![(-1).into(), Q::from(2) - &m, ell.clone() + &m - 1i32]),
        f2: poly(vec![0.into(), 0.into(), (-1).into()]),
        weight: poly(vec![0.into(), 0.into(), 1.into(), (-1).into()]),
    };
    if let Some(p) = proof {
        return Ok(report(replay(&eq, p, Some(&ell))?, true));
    }
    let mut log = vec![];
    let mut found = None;
    // Seed near the smaller root. No rounded root enters a test.
    let end = (ell.clone() - Q::from_f64(disc.to_f64().sqrt()).unwrap_or_default()) / 2i32;
    'search: for &n in rules.degrees {
        for lower in [true, false] {
            found = attempt(&eq, &ell, &m, &end, n, rules.steps, lower, &mut log);
            if found.is_some() {
                break 'search;
            }
        }
    }
    let mut result = report(found, true);
    result["search"] = json!({"degrees":rules.degrees,"steps":rules.steps,"calls":log});
    Ok(result)
}

// Endpoints start at the analytic bounds 0 < mu_g < hopf. Interior
// updates use only proved counts. The fallback probes avoid equality.
fn bracket(d: &Value, hopf: Q, rules: &Rules) -> Result<Value, String> {
    let mut point = d.clone();
    point.as_object_mut().ok_or("object required")?.remove("task");
    let (mut lo, mut hi) = (Q::new(), hopf.clone());
    let mut lower = json!({"reason":"positive_threshold"});
    let mut upper = json!({"reason":"below_hopf"});
    let mut probes = 0;
    let mut calls = 0;
    for _ in 0..rules.rounds {
        let mid = (lo.clone() + &hi) / 2i32;
        let mut changed = false;
        for mu in [mid.clone(), (lo.clone() + &mid) / 2i32, (hi.clone() + &mid) / 2i32] {
            point["mu"] = json!(mu.to_string());
            let r = call_json(&point, rules)?;
            probes += 1;
            calls += r["search"]["calls"].as_array().map_or(0, Vec::len);
            match r["cycles"].as_u64() {
                Some(0) => {
                    lo = mu;
                    lower = r;
                }
                Some(1) => {
                    hi = mu;
                    upper = r;
                }
                _ => continue,
            }
            changed = true;
            break;
        }
        if !changed {
            break;
        }
    }
    Ok(json!({"status":"proved","lo":lo.to_string(),"hi":hi.to_string(),"hopf":hopf.to_string(),
        "lower":lower,"upper":upper,"probes":probes,"lp_calls":calls,"rounds_limit":rules.rounds,
        "degrees":rules.degrees,"steps":rules.steps}))
}
