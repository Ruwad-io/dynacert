//! Triangular square extraction, with a final scalar composition.
use super::{compose, curve_judge, product, refutation, scalar, small, Domain, P, R};
use serde_json::{json, Value};

// Bound the whole search, including dead ends caused by an unfortunate
// pivot order. No step splits a spatial cell.
const MAX_ATTEMPTS: usize = 512;
const MAX_CORRECTIONS: usize = 64;
const MAX_MARGIN_SHIFT: u32 = 4096;

type Squares = Vec<(P, R, Option<usize>)>;

// None uses graded lexicographic order, without an elimination pivot.
fn degree(e: &[u32], i: Option<usize>) -> u32 {
    i.map_or_else(|| e.iter().sum(), |j| e[j])
}

fn leading(p: &P, i: Option<usize>) -> Option<(&Vec<u32>, &R)> {
    p.t.iter().max_by_key(|(e, _)| (degree(e, i), *e))
}
fn term(e: Vec<u32>, c: R) -> P {
    P { nv: e.len(), t: [(e, c)].into_iter().collect() }
}
fn power(h: &P, n: u32) -> Option<P> {
    let mut r = P::one(h.nv);
    for _ in 0..n {
        r = product(&r, h)?;
    }
    Some(r)
}

// Match the leading terms of f = c h^m + lower terms. For a square
// pivot, absorb all terms of pivot degree >= deg_i(h). For a general
// composition F(h), fix the additive ambiguity by setting h(0)=0.
fn peel(f: &P, i: Option<usize>, m: u32, square: bool) -> Option<(P, P, R)> {
    let (top, c) = leading(f, i)?;
    if degree(top, i) == 0 || c <= &0 || top.iter().any(|e| e % m != 0) {
        return None;
    }
    let root: Vec<_> = top.iter().map(|e| e / m).collect();
    let cutoff: Vec<_> = root.iter().map(|e| e * (m - 1)).collect();
    let denom = c.clone() * m;
    let mut h = term(root, R::from(1));
    for _ in 0..MAX_CORRECTIONS {
        let r = f.sub(&power(&h, m)?.scale(c));
        if !small(&r) {
            return None;
        }
        let Some((e, a)) = leading(&r, i) else { return Some((h, r, c.clone())) };
        let stop = match (i, square) {
            (None, _) => degree(e, None) <= degree(&cutoff, None),
            (Some(j), true) => e[j] == 0,
            (Some(j), false) => (e[j], e) <= (cutoff[j], &cutoff),
        };
        if stop {
            return Some((h, r, c.clone()));
        }
        let diff = e.iter().zip(&cutoff).map(|(x, y)| x.checked_sub(*y)).collect::<Option<Vec<_>>>()?;
        h = h.add(&term(diff, a.clone() / &denom));
        if !small(&h) {
            return None;
        }
    }
    None
}

fn decomposition(f: &P, i: usize, m: u32) -> Option<(P, P)> {
    let (h, mut r, c) = peel(f, Some(i), m, false)?;
    let lead = leading(&h, Some(i))?.0;
    let mut profile = term(vec![m], c);
    for j in (0..m).rev() {
        let e: Vec<_> = lead.iter().map(|k| k * j).collect();
        if let Some(a) = r.t.get(&e).cloned() {
            profile = profile.add(&term(vec![j], a.clone()));
            r = r.sub(&power(&h, j)?.scale(&a));
            if !small(&r) {
                return None;
            }
        }
    }
    (r.is_zero() && small(&profile)).then_some((profile, h))
}

// Positive certificate: weighted squares c_i h_i² and possibly one
// nonconstant coefficient q(argument). Propose a strict rational slack.
fn certificate(
    d: &Value,
    domain: &Domain,
    squares: &Squares,
    tail: Option<(P, P, P)>,
) -> Result<Option<Value>, String> {
    let nv = domain.vars.len();
    let mut h = squares.iter().map(|(p, _, _)| p.to_json(&domain.vars)).collect::<Vec<_>>();
    let mut weights = squares.iter().map(|(_, c, _)| c.clone()).collect::<Vec<_>>();
    let mut extra = None;
    if let Some((p, q, arg)) = tail {
        h.push(p.to_json(&domain.vars));
        if let Some(c) = q.as_constant() {
            weights.push(c);
        } else {
            extra = Some((q, arg));
        }
    }
    if h.is_empty() {
        h.push(json!(0));
        weights.push(R::from(1));
    }
    let m = h.len();
    let mut matrix = vec![vec![json!(0); m]; m];
    let mut margin = weights.iter().min().cloned().unwrap_or_else(|| R::from(1));
    let mut profiles = vec![];
    if let Some((q, arg)) = extra {
        let Some(a) = compose(&q, &arg) else { return Ok(None) };
        matrix[m - 1][m - 1] = a.to_json(&domain.vars);
        let range = scalar::Range::infer(&arg, &domain.g);
        // A zero of the cofactor on the boundary precludes strict slack.
        if range.lower.iter().chain(&range.upper).any(|t| q.eval(std::slice::from_ref(t)) <= 0) {
            return Ok(None);
        }
        let mut shift = 1u32;
        loop {
            if shift > MAX_MARGIN_SHIFT {
                return Ok(None);
            }
            let trial = margin.clone() >> shift;
            let remainder = q.sub(&P::constant(1, trial.clone()));
            if small(&remainder) && scalar::split(&remainder, &range)?.nonnegative {
                margin = trial;
                profiles.push(json!([m - 1, remainder.to_json(&["t".to_string()]), arg.to_json(&domain.vars)]));
                break;
            }
            shift *= 2;
        }
    }
    let mut terms = vec![];
    for (i, c) in weights.into_iter().enumerate() {
        matrix[i][i] = json!(c.to_string());
        if c > margin {
            let mut v = vec![0; m];
            v[i] = 1;
            terms.push(json!([0, (c - &margin).to_string(), v]));
        }
    }
    let ne = domain.e.len();
    let mut proof = json!({"margin":margin.to_string(),"squares":terms,"cofactors":vec![vec![vec![0;m];m];ne]});
    if !profiles.is_empty() {
        proof["profiles"] = json!(profiles);
    }
    let cert = json!({"vars":domain.vars,"f":d["f"],"h":h,"inequalities":d["inequalities"],"equalities":d["equalities"],
 "identity_cofactors":vec![0;ne],"matrix":matrix,"multiplier":1,"matrix_proof":proof,
 "multiplier_proof":{"margin":1,"squares":[],"cofactors":vec![[[0]];ne]}});
    let judge = super::super::call(&cert)?;
    if judge["outcome"] != "proved" {
        return Ok(None);
    }
    let pivots = squares.iter().map(|(_, _, i)| *i).collect::<Vec<_>>();
    Ok(Some(json!({"outcome":"proved","h":h,"certificate":cert,"judge":judge,"subdivisions":0,
 "extraction":{"method":"square_completion","pivots":pivots,"variables":nv}})))
}

// For a quartic f = c h² + r, put Q_a = r + 2ca h - ca².
// At a zero with h(x) = a and Q_a globally nonnegative, the augmented
// matrix kills (x,1) and its derivative vanishes on that vector as a
// quadratic form. Thus the determinant and its derivative vanish.
// A unique root of highest multiplicity >= 2 gives a rational shift.
fn determinant_shift(h: &P, r: &P, c: &R, active: &[usize]) -> Option<R> {
    if degree(leading(h, None)?.0, None) != 2 {
        return None;
    }
    let n = active.len();
    let mut m = vec![vec![P::zero(1); n + 1]; n + 1];
    let linear = P::var(1, 0).scale(&(c.clone() * 2));
    for (p, scalar) in [(r, P::one(1)), (h, linear)] {
        for (e, v) in &p.t {
            let mut ids = active.iter().enumerate().flat_map(|(j, &k)| std::iter::repeat_n(j, e[k] as usize));
            let i = ids.next().unwrap_or(n);
            let j = ids.next().unwrap_or(n);
            if ids.next().is_some() {
                return None;
            }
            let value = if i == j { v.clone() } else { v.clone() / 2 };
            m[i][j] = m[i][j].add(&scalar.scale(&value));
            m[j][i] = m[i][j].clone();
        }
    }
    m[n][n] = m[n][n].sub(&term(vec![2], c.clone()));
    let mut d = crate::algcert::det(&m, 1);
    if !small(&d) {
        return None;
    }
    while d.degree_in(0) > 1 {
        d = scalar::gcd(d.clone(), d.deriv(0));
        if d.degree_in(0) == 1 {
            return Some(-d.eval(&[R::new()]));
        }
    }
    None
}

fn section_shift(f: &P, h: &P, axis: Option<usize>) -> Option<R> {
    let line =
        (0..f.nv).map(|j| if axis.is_none_or(|i| i == j) { P::var(1, 0) } else { P::zero(1) }).collect::<Vec<_>>();
    let v = super::restrict(f, &line)?;
    let u = super::restrict(h, &line)?;
    let g = scalar::gcd(v.clone(), v.deriv(0));
    if g.degree_in(0) == 0 {
        return None;
    }
    u.divrem_in(&g, 0).1.as_constant()
}

struct Search<'a> {
    data: &'a Value,
    domain: &'a Domain,
    original: &'a P,
    attempts: usize,
}

impl Search<'_> {
    fn residual(&self, squares: &Squares, mut proof: Value) -> Result<Option<Value>, String> {
        proof["squares"] = json!(squares
            .iter()
            .map(|(p, c, _)| json!([c.to_string(), p.to_json(&self.domain.vars)]))
            .collect::<Vec<_>>());
        let mut cert = self.data.clone();
        cert.as_object_mut().unwrap().remove("completion");
        cert["completion_proof"] = proof;
        let judge = super::run(&cert)?;
        if judge["outcome"] != "proved" {
            return Ok(None);
        }
        Ok(Some(json!({"outcome":"proved","subdivisions":0,"h":judge["h"],"judge":judge,"certificate":cert,
        "judge_command":"contact_auto","extraction":{"method":"square_completion"}})))
    }

    fn finish(&self, squares: &Squares, q: &P, arg: &P) -> Result<Option<Value>, String> {
        let range = scalar::Range::infer(arg, &self.domain.g);
        if range.empty() {
            return Ok(None);
        }
        let split = scalar::split(q, &range)?;
        if !split.nonnegative {
            return Ok(None);
        }
        let Some(p) = compose(&split.h, arg) else { return Ok(None) };
        let mut out = certificate(self.data, self.domain, squares, Some((p, split.q.clone(), arg.clone())))?;
        if out.is_none() {
            out = self
                .residual(squares, json!({"profile":[q.to_json(&["t".to_string()]),arg.to_json(&self.domain.vars)]}))?;
        }
        if let Some(v) = &mut out {
            v["extraction"]["profile"] = q.to_json(&["t".to_string()]);
            v["extraction"]["argument"] = arg.to_json(&self.domain.vars);
            v["extraction"]["factorization"] = split.report();
        }
        Ok(out)
    }

    fn visit(&mut self, f: &P, squares: &mut Squares) -> Result<Option<Value>, String> {
        let mut active = (0..f.nv).filter(|&i| f.degree_in(i) > 0).collect::<Vec<_>>();
        if f.is_zero() {
            return certificate(self.data, self.domain, squares, None);
        }
        if active.len() <= 1 {
            let arg = active.first().map_or_else(|| P::zero(f.nv), |&i| P::var(f.nv, i));
            let q = f.remap(1, &vec![0; f.nv]);
            if let Some(v) = self.finish(squares, &q, &arg)? {
                return Ok(Some(v));
            }
            // If all removed equations are monic affine in their pivot,
            // lift the line of the remaining variable back to the full space.
            let mut curve = vec![P::zero(1); f.nv];
            if let Some(&i) = active.first() {
                curve[i] = P::var(1, 0);
            }
            for (h, _, i) in squares.iter().rev() {
                let Some(i) = i else { return Ok(None) };
                if h.deriv(*i).as_constant() != Some(R::from(1)) {
                    return Ok(None);
                }
                let Some(value) = super::restrict(h, &curve) else { return Ok(None) };
                curve[*i] = value.neg();
            }
            return Ok(curve_judge(self.domain, self.original, &curve)?.map(|v| refutation(self.data, v)));
        }
        if let Some(proof) = super::residual::propose(f) {
            if let Some(found) = self.residual(squares, proof)? {
                return Ok(Some(found));
            }
        }
        active.sort_by_key(|&i| f.degree_in(i));
        for &i in &active {
            if self.attempts >= MAX_ATTEMPTS {
                return Ok(None);
            }
            self.attempts += 1;
            if let Some((h, r, c)) = peel(f, Some(i), 2, true) {
                squares.push((h, c, Some(i)));
                let found = self.visit(&r, squares)?;
                squares.pop();
                if found.is_some() {
                    return Ok(found);
                }
            }
        }
        // Any composition has a leading monomial whose exponents are
        // multiples of its outer degree, in this fixed lexicographic order.
        let i = active[0];
        for m in (2..=f.degree_in(i)).step_by(2) {
            if self.attempts >= MAX_ATTEMPTS {
                return Ok(None);
            }
            self.attempts += 1;
            if let Some((profile, arg)) = decomposition(f, i, m) {
                if let Some(v) = self.finish(squares, &profile, &arg)? {
                    return Ok(Some(v));
                }
            }
        }
        // A degree-D square may share every variable with the residual.
        // Recover its nonconstant part from degrees > D. On a test line
        // repeated roots of f suggest a shift via reduction modulo gcd.
        // The gcd need not have real roots: the shift is only a proposal.
        if squares.len() < super::MAX_VARIABLES && degree(leading(f, None).unwrap().0, None) >= 4 {
            if let Some((h, remainder, c)) = peel(f, None, 2, false) {
                let mut seen = std::collections::BTreeSet::new();
                // If a term of h is absent from the true residual, its
                // coefficient determines the shift even in higher degree.
                let ratios = h.t.iter().map(|(e, u)| {
                    let v = remainder.t.get(e).cloned().unwrap_or_default();
                    ("coefficient", Some(-v / (u.clone() * &c * 2)))
                });
                let candidates = active
                    .iter()
                    .copied()
                    .map(Some)
                    .chain([None])
                    .map(|axis| ("section", section_shift(f, &h, axis)))
                    .chain(std::iter::once_with(|| ("determinant", determinant_shift(&h, &remainder, &c, &active))))
                    .chain(ratios);
                for (source, candidate) in candidates {
                    if self.attempts >= MAX_ATTEMPTS {
                        break;
                    }
                    self.attempts += 1;
                    let Some(a) = candidate else { continue };
                    if !seen.insert(a.clone()) {
                        continue;
                    }
                    let shifted = h.sub(&P::constant(f.nv, a.clone()));
                    let Some(s) = product(&shifted, &shifted) else { continue };
                    let r = f.sub(&s.scale(&c));
                    if !small(&shifted) || !small(&r) {
                        continue;
                    }
                    squares.push((shifted, c.clone(), None));
                    let found = self.visit(&r, squares)?;
                    squares.pop();
                    if let Some(mut out) = found {
                        if out["outcome"] == "proved" {
                            let mut shifts = out["extraction"]["shifts"].take();
                            let row = json!({"square":squares.len(),"source":source,"value":a.to_string()});
                            if let Some(list) = shifts.as_array_mut() {
                                list.insert(0, row);
                            } else {
                                shifts = json!([row]);
                            }
                            out["extraction"]["shifts"] = shifts;
                        }
                        return Ok(Some(out));
                    }
                }
            }
        }
        Ok(None)
    }
}

pub(super) fn run(d: &Value, domain: &Domain, f: &P) -> Result<Value, String> {
    let mut search = Search { data: d, domain, original: f, attempts: 0 };
    if let Some(mut out) = search.visit(f, &mut vec![])? {
        if out["outcome"] == "proved" && out.get("judge_command").is_none() {
            out["judge_command"] = json!("contact_matrix");
        }
        out["attempts"] = json!(search.attempts);
        return Ok(out);
    }
    // Independent negative search on the coordinate axes and at the
    // origin and signed unit vectors. Every proposal rechecks the domain.
    for i in 0..f.nv {
        for t in [P::zero(1), P::one(1), P::one(1).neg(), P::var(1, 0)] {
            let mut curve = vec![P::zero(1); f.nv];
            curve[i] = t;
            if let Some(v) = curve_judge(domain, f, &curve)? {
                return Ok(refutation(d, v));
            }
        }
    }
    // The full signed corners also catch excessive inner coefficients
    // of circuits that are harmless on every coordinate axis.
    for mask in 0..(1usize << f.nv) {
        let x = (0..f.nv).map(|i| if mask & (1 << i) == 0 { R::from(1) } else { R::from(-1) }).collect::<Vec<_>>();
        if f.eval(&x) < 0 {
            let curve = x.into_iter().map(|c| P::constant(1, c)).collect::<Vec<_>>();
            if let Some(v) = curve_judge(domain, f, &curve)? {
                return Ok(refutation(d, v));
            }
        }
    }
    let reason = if search.attempts >= MAX_ATTEMPTS {
        "completion search budget"
    } else {
        "no verified completion or negative curve"
    };
    Ok(json!({"outcome":"not_concluded","reason":reason,"attempts":search.attempts,"subdivisions":0}))
}
