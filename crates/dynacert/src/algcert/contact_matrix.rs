//! Exact contact certificates on {g_i >= 0, e_j = 0}. Check the supplied
//! sigma*f = h^T A h modulo (e), then the two strict lower bounds on sigma
//! and A by weighted polynomial outer products modulo (e). No numerical
//! positivity test is used on f, whose zeros on the domain are exactly h=0.
use super::{names_json, poly_json, q_str, verdict_json, SPoly};
use crate::input::q;
use serde_json::{json, Value};

mod basis;
mod completion;
mod discover;

pub(crate) fn auto(d: &Value) -> Result<Value, String> {
    basis::auto::run(d)
}

pub(crate) fn basis(d: &Value) -> Result<Value, String> {
    basis::run(d)
}

pub(crate) fn discover(d: &Value) -> Result<Value, String> {
    discover::run(d)
}

type Matrix = Vec<Vec<SPoly>>;

fn array<'a>(v: &'a Value, label: &str) -> Result<&'a [Value], String> {
    v.as_array().map(Vec::as_slice).ok_or_else(|| format!("{label}: array expected"))
}

fn poly(v: &Value, vars: &[String]) -> Result<SPoly, String> {
    if let Some(terms) = v.as_array() {
        for t in terms {
            if array(t, "monomial")?.len() != 2 {
                return Err("monomial: [exponents, coefficient] expected".into());
            }
        }
    }
    poly_json(v, vars)
}

fn list(v: &Value, vars: &[String], label: &str) -> Result<Vec<SPoly>, String> {
    array(v, label)?.iter().map(|p| poly(p, vars)).collect()
}

fn symmetric(v: &Value, vars: &[String], n: usize) -> Result<Matrix, String> {
    let rows = array(v, "matrix")?;
    if rows.len() != n {
        return Err(format!("matrix: expected {n} rows"));
    }
    let mut m: Matrix = Vec::with_capacity(n);
    for (i, row) in rows.iter().enumerate() {
        let r = list(row, vars, "matrix row")?;
        if r.len() != n {
            return Err(format!("matrix: expected {n} columns"));
        }
        if m.iter().enumerate().any(|(j, prev)| r[j] != prev[i]) {
            return Err("matrix is not symmetric".into());
        }
        m.push(r);
    }
    Ok(m)
}

struct Domain {
    vars: Vec<String>,
    g: Vec<SPoly>, // starts at g_0 = 1
    e: Vec<SPoly>,
}

impl Domain {
    // All terms are symmetric. Subtract the claimed expansion in the
    // upper triangle only and report every nonzero residual there.
    fn check(&self, mut target: Matrix, proof: &Value) -> Result<(bool, Value), String> {
        let n = target.len();
        let margin = q(&proof["margin"])?;
        let shift = SPoly::constant(self.vars.len(), margin.clone());
        for (i, row) in target.iter_mut().enumerate() {
            row[i] = row[i].sub(&shift);
        }
        let squares = array(&proof["squares"], "squares")?;
        let mut negatives = vec![];
        for (k, term) in squares.iter().enumerate() {
            let [index, weight, vector] = array(term, "square")? else {
                return Err("square: [index, weight, vector] expected".into());
            };
            let g = index
                .as_u64()
                .and_then(|i| usize::try_from(i).ok())
                .and_then(|i| self.g.get(i))
                .ok_or("square: index 0 for 1, or 1..=number of inequalities")?;
            let c = q(weight)?;
            if c < 0 {
                negatives.push(k);
            }
            let v = list(vector, &self.vars, "square vector")?;
            if v.len() != n {
                return Err(format!("square: expected vector of length {n}"));
            }
            let cg = g.scale(&c);
            for (i, row) in target.iter_mut().enumerate() {
                if v[i].is_zero() {
                    continue;
                }
                let factor = cg.mul(&v[i]);
                for (entry, p) in row[i..].iter_mut().zip(&v[i..]) {
                    *entry = entry.sub(&factor.mul(p));
                }
            }
        }
        let cof = array(&proof["cofactors"], "cofactors")?;
        if cof.len() != self.e.len() {
            return Err("cofactors: one symmetric matrix per equality".into());
        }
        for (b, e) in cof.iter().zip(&self.e) {
            let b = symmetric(b, &self.vars, n)?;
            for (i, row) in target.iter_mut().enumerate() {
                for (entry, p) in row[i..].iter_mut().zip(&b[i][i..]) {
                    *entry = entry.sub(&p.mul(e));
                }
            }
        }
        // Optional diagonal additions q(h) with q nonnegative on the
        // range implied by the domain. These use exact Sturm checks, independent of discovery.
        let sturm = completion::subtract_profiles(&mut target, proof, self)?;
        let mut residuals = vec![];
        for (i, row) in target.iter().enumerate() {
            for (j, p) in row.iter().enumerate().skip(i) {
                if !p.is_zero() {
                    residuals.push(json!({"row":i,"col":j,"residual":p.to_json(&self.vars)}));
                }
            }
        }
        let ok = margin > 0
            && negatives.is_empty()
            && residuals.is_empty()
            && sturm.iter().all(|v| v["nonnegative"] == true);
        let mut report = json!({"ok":ok,"margin":q_str(&margin),"negative_weights":negatives,
                       "squares":squares.len(),"residuals":residuals});
        if !sturm.is_empty() {
            report["profiles"] = json!(sturm);
        }
        Ok((ok, report))
    }
}

fn identifiers(d: &Value, key: &str) -> Result<Vec<String>, String> {
    let vars = names_json(d, key)?;
    for (i, name) in vars.iter().enumerate() {
        if name.is_empty()
            || name.as_bytes()[0].is_ascii_digit()
            || !name.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_')
            || vars[..i].contains(name)
        {
            return Err(format!("{key}: distinct polynomial identifiers expected"));
        }
    }
    Ok(vars)
}

fn domain_and_f(d: &Value) -> Result<(Domain, SPoly), String> {
    let vars = identifiers(d, "vars")?;
    let mut g = vec![SPoly::one(vars.len())];
    g.extend(list(&d["inequalities"], &vars, "inequalities")?);
    let e = list(&d["equalities"], &vars, "equalities")?;
    let f = poly(&d["f"], &vars)?;
    Ok((Domain { vars, g, e }, f))
}

fn inputs(d: &Value) -> Result<(Domain, Vec<SPoly>, SPoly), String> {
    let (domain, f) = domain_and_f(d)?;
    let h = list(&d["h"], &domain.vars, "h")?;
    if h.is_empty() {
        return Err("h: nonempty vector expected".into());
    }
    Ok((domain, h, f))
}

fn difference(sigma: &SPoly, f: &SPoly, h: &[SPoly], a: &Matrix) -> SPoly {
    let mut residual = sigma.mul(f);
    for (hi, row) in h.iter().zip(a) {
        let mut product = SPoly::zero(f.nv);
        for (aij, hj) in row.iter().zip(h) {
            product = product.add(&aij.mul(hj));
        }
        residual = residual.sub(&hi.mul(&product));
    }
    residual
}

pub(crate) fn call(d: &Value) -> Result<Value, String> {
    let (domain, h, f) = inputs(d)?;
    let a = symmetric(&d["matrix"], &domain.vars, h.len())?;
    let sigma = poly(&d["multiplier"], &domain.vars)?;
    let mut residual = difference(&sigma, &f, &h, &a);
    let cof = list(&d["identity_cofactors"], &domain.vars, "identity_cofactors")?;
    if cof.len() != domain.e.len() {
        return Err("identity_cofactors: one polynomial per equality".into());
    }
    for (p, eq) in cof.iter().zip(&domain.e) {
        residual = residual.sub(&p.mul(eq));
    }
    let identity = json!({"ok":residual.is_zero(),"residual":residual.to_json(&domain.vars),
                          "residual_terms":residual.t.len()});
    let (positive_sigma, multiplier) = domain.check(vec![vec![sigma]], &d["multiplier_proof"])?;
    let (positive_a, matrix) = domain.check(a, &d["matrix_proof"])?;
    let ok = residual.is_zero() && positive_sigma && positive_a;
    Ok(verdict_json(
        ok,
        if ok {
            "On the supplied domain, sigma > 0, A is positive definite, sigma*f = h^T A h, f >= 0 and f = 0 iff h = 0."
        } else {
            "The supplied contact certificate did not pass all checks."
        },
        json!({"identity":identity,"multiplier":multiplier,"matrix":matrix}),
    ))
}
