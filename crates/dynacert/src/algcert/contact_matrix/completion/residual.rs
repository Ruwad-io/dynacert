//! Non-matrix fallback for endpoint zeros and circuit polynomials.
//! Recheck the decomposition, or the full AM-GM inequality, from scratch.
use super::{array, compose, poly, product, scalar, small, Domain, MAX_BITS, MAX_VARIABLES, P, R};
use crate::{input::q, witness::independent_rows};
use rug::{ops::Pow, Integer};
use serde_json::{json, Value};

// The power comparison uses at most this many copies of any input
// coefficient in each product. The witness cannot raise the limit.
const MAX_DENOM: u32 = 4096;

struct Circuit<'a> {
    outer: Vec<(&'a Vec<u32>, &'a R)>,
    inner: (&'a Vec<u32>, &'a R),
}

impl<'a> Circuit<'a> {
    fn read(f: &'a P) -> Option<Self> {
        if !(3..=f.nv + 2).contains(&f.t.len()) {
            return None;
        }
        let mut inner = None;
        let mut outer = vec![];
        for (e, c) in &f.t {
            if c < &0 {
                if inner.replace((e, c)).is_some() {
                    return None;
                }
            } else {
                if e.iter().any(|k| k % 2 == 1) {
                    return None;
                }
                outer.push((e, c));
            }
        }
        Some(Self { outer, inner: inner? })
    }

    fn weights(&self) -> Option<Vec<R>> {
        let n = self.inner.0.len();
        let m = self.outer.len();
        let mut a = vec![vec![R::from(1); m]];
        for i in 0..n {
            a.push(self.outer.iter().map(|(e, _)| R::from(e[i])).collect());
        }
        let b = std::iter::once(R::from(1)).chain(self.inner.0.iter().copied().map(R::from)).collect::<Vec<_>>();
        let (rows, rhs) = independent_rows(&a, &b)?;
        if rows.len() != m {
            return None;
        }
        let w: Vec<R> = rhs.into_iter().enumerate().map(|(i, x)| x / &rows[i][i]).collect();
        w.iter().all(|v| v > &0).then_some(w)
    }

    fn check(&self, w: &[R], vars: &[String], h: &mut Vec<Value>) -> Option<Value> {
        if w.len() != self.outer.len()
            || w.iter().any(|v| v <= &0 || v.denom().significant_bits() > MAX_BITS)
            || w.iter().cloned().sum::<R>() != 1
        {
            return None;
        }
        let den = w.iter().fold(Integer::from(1), |d, v| d.lcm(v.denom())).to_u32()?;
        if den > MAX_DENOM {
            return None;
        }
        let (beta, negative) = self.inner;
        let b = P { nv: vars.len(), t: [(beta.clone(), -negative.clone())].into_iter().collect() };
        let mut exponent = vec![0u32; vars.len()];
        let mut lhs = R::from(1);
        let mut atoms = vec![];
        for ((e, c), lambda) in self.outer.iter().zip(w) {
            let k = (lambda.clone() * den).numer().to_u32()?;
            for (x, y) in exponent.iter_mut().zip(*e) {
                *x += k * y;
            }
            let coeff = (*c).clone() / lambda;
            lhs *= coeff.clone().pow(k);
            atoms.push(P { nv: vars.len(), t: [((*e).clone(), coeff)].into_iter().collect() });
        }
        if exponent.iter().zip(beta).any(|(x, y)| *x != den * y) {
            return None;
        }
        let rhs = (-negative.clone()).pow(den);
        if lhs < rhs {
            return None;
        }
        // Tight: all A_i must equal the signed B, not just |B|.
        // Strict: equality requires every A_i to vanish.
        for a in atoms {
            h.push(if lhs == rhs { a.sub(&b) } else { a }.to_json(vars));
        }
        Some(json!({"method":"weighted_am_gm","denominator":den,"tight":lhs==rhs,
 "inner_exponent":beta,"outer_exponents":self.outer.iter().map(|(e,_)|e).collect::<Vec<_>>() }))
    }
}

pub(super) fn propose(f: &P) -> Option<Value> {
    let w = Circuit::read(f)?.weights()?;
    Some(json!({"circuit_weights":w.iter().map(ToString::to_string).collect::<Vec<_>>()}))
}

pub(super) fn check(domain: &Domain, f: &P, proof: &Value) -> Result<Value, String> {
    let no = || json!({"outcome":"not_concluded","subdivisions":0,"reason":"invalid completion proof"});
    let vars = &domain.vars;
    let obj = proof.as_object().ok_or("completion proof object expected")?;
    if obj.len() != 2 {
        return Ok(no());
    }
    let mut h = vec![];
    let mut r = f.clone();
    let squares = array(&proof["squares"], "squares")?;
    if squares.len() > MAX_VARIABLES {
        return Ok(no());
    }
    for pair in squares {
        let [weight, entry] = array(pair, "square")? else { return Ok(no()) };
        let c = q(weight)?;
        let p = poly(entry, vars)?;
        if c <= 0 || !small(&p) {
            return Ok(no());
        }
        let Some(s) = product(&p, &p) else { return Ok(no()) };
        r = r.sub(&s.scale(&c));
        if !small(&r) {
            return Ok(no());
        }
        h.push(p.to_json(vars));
    }
    let parts = if let Some(row) = proof.get("profile") {
        let [formula, arg] = array(row, "profile")? else { return Ok(no()) };
        let q = poly(formula, &["t".to_string()])?;
        let a = poly(arg, vars)?;
        if !small(&q) || !small(&a) || compose(&q, &a).as_ref() != Some(&r) {
            return Ok(no());
        }
        let range = scalar::Range::infer(&a, &domain.g);
        if range.empty() {
            return Ok(no());
        }
        let split = scalar::split(&q, &range)?;
        if !split.nonnegative {
            return Ok(no());
        }
        h.push(r.to_json(vars));
        json!({"method":"scalar_profile","sign":split.report()})
    } else if let Some(row) = proof.get("circuit_weights") {
        let Some(circuit) = Circuit::read(&r) else { return Ok(no()) };
        let w = array(row, "weights")?.iter().map(q).collect::<Result<Vec<_>, _>>()?;
        let Some(report) = circuit.check(&w, vars, &mut h) else { return Ok(no()) };
        report
    } else {
        return Ok(no());
    };
    Ok(json!({"outcome":"proved","subdivisions":0,"h":h,"parts":parts,
 "statement":"On the supplied domain f is nonnegative and f=0 iff all entries of h vanish."}))
}
