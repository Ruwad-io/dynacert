//! Exact square completion and univariate profiles, including rational
//! curves witnessing a negative value. See g-contact-profils.
use super::{array, domain_and_f, list, poly, Domain, Matrix, SPoly as P};
use rug::Rational as R;
use serde_json::{json, Value};

mod residual;
mod scalar;
mod search;

// Proposal and replay limits for sparse products and dense Sturm chains.
// Passing the limits gives no conclusion about positivity.
const MAX_DEGREE: u32 = 64;
const MAX_TERMS: usize = 512;
const MAX_VARIABLES: usize = 7;
const MAX_BITS: u32 = 4096;
const MAX_PRODUCT: usize = 65_536;

fn small(p: &P) -> bool {
    p.t.len() <= MAX_TERMS
        && p.t.iter().all(|(e, c)| {
            e.iter().map(|&v| u64::from(v)).sum::<u64>() <= u64::from(MAX_DEGREE)
                && c.numer().significant_bits().max(c.denom().significant_bits()) <= MAX_BITS
        })
}
fn product(a: &P, b: &P) -> Option<P> {
    if a.t.len().saturating_mul(b.t.len()) > MAX_PRODUCT {
        return None;
    }
    let p = a.mul(b);
    small(&p).then_some(p)
}
fn compose(q: &P, h: &P) -> Option<P> {
    let mut r = P::zero(h.nv);
    for i in (0..=q.degree_in(0)).rev() {
        r = product(&r, h)?;
        if let Some(c) = q.t.get(&vec![i]) {
            r = r.add(&P::constant(h.nv, c.clone()));
        }
    }
    small(&r).then_some(r)
}

// [diagonal index, polynomial in t, polynomial in the domain variables].
// Even an invalid term is subtracted so that its sign and the identity
// are verified separately. Both must pass.
pub(super) fn subtract_profiles(target: &mut Matrix, proof: &Value, domain: &Domain) -> Result<Vec<Value>, String> {
    let Some(raw) = proof.get("profiles") else { return Ok(vec![]) };
    let mut reports = vec![];
    for item in array(raw, "profiles")? {
        let [index, formula, arg] = array(item, "profile")? else {
            return Err("profile requires index, polynomial in t, argument".into());
        };
        let i = index
            .as_u64()
            .and_then(|v| usize::try_from(v).ok())
            .filter(|&j| j < target.len())
            .ok_or("profile diagonal index")?;
        let q = poly(formula, &["t".to_string()])?;
        let h = poly(arg, &domain.vars)?;
        if !small(&q) || !small(&h) {
            return Err("profile input budget".into());
        }
        let term = compose(&q, &h).ok_or("profile expansion budget")?;
        target[i][i] = target[i][i].sub(&term);
        let mut report = scalar::split(&q, &scalar::Range::infer(&h, &domain.g))?.report();
        report["index"] = json!(i);
        reports.push(report);
    }
    Ok(reports)
}

fn restrict(p: &P, curve: &[P]) -> Option<P> {
    let mut result = P::zero(1);
    for (e, c) in &p.t {
        let mut term = P::constant(1, c.clone());
        for (&degree, v) in e.iter().zip(curve) {
            for _ in 0..degree {
                term = product(&term, v)?;
            }
        }
        result = result.add(&term);
        if !small(&result) {
            return None;
        }
    }
    Some(result)
}

fn curve_judge(domain: &Domain, f: &P, curve: &[P]) -> Result<Option<Value>, String> {
    if curve.len() != f.nv || !curve.iter().all(small) {
        return Err("expected one bounded polynomial in t per variable".into());
    }
    for e in &domain.e {
        if !restrict(e, curve).is_some_and(|p| p.is_zero()) {
            return Ok(None);
        }
    }
    let Some(constraints) = domain.g.iter().skip(1).map(|g| restrict(g, curve)).collect::<Option<Vec<_>>>() else {
        return Ok(None);
    };
    let range = scalar::Range::infer(&P::var(1, 0), &constraints);
    if range.empty() {
        return Ok(None);
    }
    for g in &constraints {
        if !scalar::split(g, &range)?.nonnegative {
            return Ok(None);
        }
    }
    let Some(v) = restrict(f, curve) else { return Ok(None) };
    let split = scalar::split(&v, &range)?;
    if split.nonnegative {
        return Ok(None);
    }
    let names = ["t".to_string()];
    Ok(Some(json!({"restriction":v.to_json(&names),"sign":split.report(),
 "negative_curve":curve.iter().map(|p|p.to_json(&names)).collect::<Vec<_>>(),
 "statement":"The curve over the reported interval lies in the domain and f is negative somewhere on it."})))
}

fn refutation(d: &Value, report: Value) -> Value {
    let witness = json!({"vars":d["vars"],"f":d["f"],"inequalities":d["inequalities"],"equalities":d["equalities"],
 "negative_curve":report["negative_curve"]});
    json!({"outcome":"refuted","subdivisions":0,"counterexample":witness,"judge":report})
}

pub(super) fn run(d: &Value) -> Result<Value, String> {
    for k in d.as_object().ok_or("object expected")?.keys() {
        if !matches!(
            k.as_str(),
            "vars" | "f" | "inequalities" | "equalities" | "completion" | "negative_curve" | "completion_proof"
        ) {
            return Err(format!("unsupported completion field {k}"));
        }
    }
    let (domain, f) = domain_and_f(d)?;
    let replay = d.get("negative_curve");
    let proof = d.get("completion_proof");
    if !matches!(
        (d.get("completion"), replay, proof),
        (None, Some(_), None) | (Some(Value::Bool(true)), None, None) | (None, None, Some(_))
    ) {
        return Err("supply completion=true or one replay witness".into());
    }
    if f.nv > MAX_VARIABLES || !small(&f) || !domain.g.iter().chain(&domain.e).all(small) {
        return Ok(json!({"outcome":"not_concluded","subdivisions":0,"reason":"completion input budget"}));
    }
    if let Some(proof) = proof {
        return residual::check(&domain, &f, proof);
    }
    if let Some(raw) = replay {
        let curve = list(raw, &["t".to_string()], "negative_curve")?;
        return Ok(match curve_judge(&domain, &f, &curve)? {
            Some(report) => refutation(d, report),
            None => {
                json!({"outcome":"not_concluded","subdivisions":0,"reason":"invalid negative curve or expansion budget"})
            }
        });
    }
    search::run(d, &domain, &f)
}
