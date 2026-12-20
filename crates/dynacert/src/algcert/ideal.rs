//! Radical ideals and the Bautin ideal (THEORIE-CERTIFICATS-ALGEBRIQUES §5, statements CA-GB, CA-RAD).
//!
//! The proposer (msolve, sympy) computes; this judge only checks finite identities and finite reductions.
//!
//! * CA-GB (Buchberger's criterion). G is a Gröbner basis of (G) for a monomial order ≺ iff every S-polynomial
//!   S(g_i, g_j) reduces to 0 by G; pairs with coprime leading monomials may be skipped (product criterion).
//! * CA-RAD-G (graph component). P = (λ_{p_1} − φ_1, …, λ_{p_s} − φ_s), the pivots p_i distinct and absent from
//!   every φ_j: Q[λ]/P ≅ Q[non-pivots], a domain, so P is prime. Membership f ∈ P ⇔ f(λ_p := φ_p) = 0.
//! * CA-RAD-J (smooth complete intersection). P = (g_1, …, g_c) with 1 = Σ a_i g_i + Σ_S b_S Δ_S, Δ_S the c × c
//!   minors of the Jacobian matrix. At every point of V_C(P) the Jacobian has rank c, so the embedding dimension of
//!   the local ring is n − c ≤ its Krull dimension (Krull's height theorem): the local rings are regular, hence
//!   domains, and P is radical (over C, hence over Q).
//! * CA-RAD (intersection). If I ⊆ P_j for all j (memberships) and P_1 ∩ … ∩ P_r ⊆ I, then I = ∩ P_j, radical as
//!   an intersection of radical ideals. For r ≥ 2 the second inclusion is checked through the elimination ideal:
//!   M = (t_j P_j (j ≤ r), 1 − Σ t_j) ⊂ Q[t, λ] satisfies M ∩ Q[λ] = ∩ P_j. If G is a Gröbner basis for a block
//!   order t ≫ λ (CA-GB) with M ⊆ (G) (each generator of M reduces to 0), then every f ∈ ∩ P_j lies in
//!   (G) ∩ Q[λ] = (G ∩ Q[λ]); and each element of G ∩ Q[λ] lies in I by exact cofactors. For r = 1, P_1 ⊆ I by
//!   cofactors.
//! * Bautin. If CA-BN gives V_k ∈ rad(V_1..V_N) for every k and CA-RAD gives rad(V_1..V_N) = (V_1..V_N), then every
//!   focal value lies in the Bautin ideal (V_1, …, V_N) itself, with polynomial cofactors.
use super::{det, display, names_json, poly_json, SPoly};
use rug::Rational;
use serde_json::{json, Value};
use std::cmp::Ordering;

/// Monomial orders. `Block(k)`: grevlex on the first k variables, ties broken by grevlex on the others
/// (an elimination order for the first block).
#[derive(Clone, Copy, Debug)]
pub enum Order {
    Lex,
    Grevlex,
    Block(usize),
}

fn grevlex(a: &[u32], b: &[u32]) -> Ordering {
    let (da, db): (u64, u64) = (a.iter().map(|&e| e as u64).sum(), b.iter().map(|&e| e as u64).sum());
    if da != db {
        return da.cmp(&db);
    }
    for i in (0..a.len()).rev() {
        if a[i] != b[i] {
            return b[i].cmp(&a[i]);
        }
    }
    Ordering::Equal
}

impl Order {
    pub fn cmp(&self, a: &[u32], b: &[u32]) -> Ordering {
        match *self {
            Order::Lex => a.cmp(b),
            Order::Grevlex => grevlex(a, b),
            Order::Block(k) => grevlex(&a[..k], &b[..k]).then_with(|| grevlex(&a[k..], &b[k..])),
        }
    }
    pub fn from_json(v: &Value) -> Result<Self, String> {
        match v {
            Value::Null => Ok(Order::Grevlex),
            Value::String(s) if s == "lex" => Ok(Order::Lex),
            Value::String(s) if s == "grevlex" => Ok(Order::Grevlex),
            _ => match v["block"].as_u64() {
                Some(k) => Ok(Order::Block(k as usize)),
                None => Err("order: \"lex\", \"grevlex\" or {\"block\": k}".into()),
            },
        }
    }
}

fn lead(p: &SPoly, o: Order) -> Option<(Vec<u32>, Rational)> {
    p.t.iter().max_by(|a, b| o.cmp(a.0, b.0)).map(|(m, c)| (m.clone(), c.clone()))
}

fn divides(a: &[u32], b: &[u32]) -> bool {
    a.iter().zip(b).all(|(x, y)| x <= y)
}

fn term(nv: usize, m: Vec<u32>, c: Rational) -> SPoly {
    let mut p = SPoly::zero(nv);
    if c != 0 {
        p.t.insert(m, c);
    }
    p
}

/// Full reduction of f by the list g (leading data precomputed); returns the remainder.
pub fn reduce(f: &SPoly, g: &[SPoly], o: Order) -> SPoly {
    let leads: Vec<(Vec<u32>, Rational)> = g.iter().filter_map(|p| lead(p, o)).collect();
    let gs: Vec<&SPoly> = g.iter().filter(|p| !p.is_zero()).collect();
    let mut p = f.clone();
    let mut rem = SPoly::zero(f.nv);
    while let Some((m, c)) = lead(&p, o) {
        match leads.iter().position(|(lm, _)| divides(lm, &m)) {
            Some(i) => {
                let (lm, lc) = &leads[i];
                let q: Vec<u32> = m.iter().zip(lm).map(|(a, b)| a - b).collect();
                p = p.sub(&term(f.nv, q, Rational::from(&c / lc)).mul(gs[i]));
            }
            None => {
                p.t.remove(&m);
                rem.t.insert(m, c);
            }
        }
    }
    rem
}

/// CA-GB: every S-polynomial reduces to 0 (product criterion used). Returns the first failing pair, if any.
pub fn is_groebner(g: &[SPoly], o: Order) -> Result<usize, (usize, usize)> {
    let g: Vec<SPoly> = g.iter().filter(|p| !p.is_zero()).cloned().collect();
    let leads: Vec<(Vec<u32>, Rational)> = g.iter().map(|p| lead(p, o).unwrap()).collect();
    let mut checked = 0;
    for i in 0..g.len() {
        for j in i + 1..g.len() {
            let (a, ca) = &leads[i];
            let (b, cb) = &leads[j];
            if a.iter().zip(b).all(|(x, y)| *x == 0 || *y == 0) {
                continue;
            }
            let l: Vec<u32> = a.iter().zip(b).map(|(x, y)| *x.max(y)).collect();
            let ua: Vec<u32> = l.iter().zip(a).map(|(x, y)| x - y).collect();
            let ub: Vec<u32> = l.iter().zip(b).map(|(x, y)| x - y).collect();
            let nv = g[i].nv;
            let s = term(nv, ua, Rational::from(1) / ca.clone())
                .mul(&g[i])
                .sub(&term(nv, ub, Rational::from(1) / cb.clone()).mul(&g[j]));
            checked += 1;
            if !reduce(&s, &g, o).is_zero() {
                return Err((i, j));
            }
        }
    }
    Ok(checked)
}

fn poly_list(v: &Value, names: &[String], what: &str) -> Result<Vec<SPoly>, String> {
    v.as_array().ok_or(format!("{what}: list of polynomials"))?.iter().map(|p| poly_json(p, names)).collect()
}

/// f = Σ c_l g_l exactly.
fn combination(f: &SPoly, cof: &[SPoly], g: &[SPoly]) -> bool {
    if cof.len() != g.len() {
        return false;
    }
    let mut rest = f.clone();
    for (c, gi) in cof.iter().zip(g) {
        rest = rest.sub(&c.mul(gi));
    }
    rest.is_zero()
}

/// A component with its kind and generators.
struct Component {
    gens: Vec<SPoly>,
    graph: Option<Vec<(usize, SPoly)>>, // (pivot, φ)
}

/// Checks a component's radicality; returns (component, ok, report).
fn component(c: &Value, names: &[String], ci: usize) -> Result<(Component, bool, Value), String> {
    let nv = names.len();
    let gens = poly_list(&c["generators"], names, "component generators")?;
    if gens.is_empty() {
        return Err(format!("component {ci}: at least one generator"));
    }
    match c["kind"].as_str() {
        Some("graph") => {
            let pivots = names_json(c, "pivots")?;
            if pivots.len() != gens.len() {
                return Err(format!("component {ci}: one pivot per generator"));
            }
            let idx: Vec<usize> = pivots
                .iter()
                .map(|p| names.iter().position(|n| n == p).ok_or(format!("component {ci}: unknown pivot {p}")))
                .collect::<Result<_, _>>()?;
            let mut ok = true;
            let mut why = vec![];
            let mut graph = vec![];
            for (g, &p) in gens.iter().zip(&idx) {
                // g = λ_p − φ with φ free of every pivot
                let phi = SPoly::var(nv, p).sub(g);
                if idx.iter().any(|&q| phi.degree_in(q) > 0) {
                    ok = false;
                    why.push(format!(
                        "generator {} is not {} − φ with φ free of the pivots",
                        display(g, names),
                        names[p]
                    ));
                }
                graph.push((p, phi));
            }
            let mut sorted = idx.clone();
            sorted.sort();
            sorted.dedup();
            if sorted.len() != idx.len() {
                ok = false;
                why.push("pivots are not distinct".into());
            }
            Ok((
                Component { gens, graph: Some(graph) },
                ok,
                json!({"component": ci, "kind": "graph (prime)", "ok": ok, "why": why}),
            ))
        }
        Some("smooth") => {
            let c_n = gens.len();
            if c_n > 8 {
                return Err(format!("component {ci}: at most 8 generators for a smooth complete intersection"));
            }
            let unit_g = poly_list(&c["unit"]["generators"], names, "unit.generators")?;
            let mut rest = SPoly::one(nv);
            if unit_g.len() != c_n {
                return Err(format!("component {ci}: unit.generators: one cofactor per generator"));
            }
            for (a, g) in unit_g.iter().zip(&gens) {
                rest = rest.sub(&a.mul(g));
            }
            let jac: Vec<Vec<SPoly>> = gens.iter().map(|g| (0..nv).map(|v| g.deriv(v)).collect()).collect();
            if let Some(m) = c["unit"]["minors"].as_object() {
                for (key, b) in m {
                    let cols: Vec<usize> = key
                        .split(',')
                        .map(|s| s.trim().parse::<usize>().map_err(|_| format!("minor key {key}")))
                        .collect::<Result<_, _>>()?;
                    if cols.len() != c_n || cols.iter().any(|&j| j >= nv) || cols.windows(2).any(|w| w[0] >= w[1]) {
                        return Err(format!("component {ci}: minor key {key}: {c_n} increasing column indices"));
                    }
                    let sub: Vec<Vec<SPoly>> =
                        jac.iter().map(|row| cols.iter().map(|&j| row[j].clone()).collect()).collect();
                    rest = rest.sub(&poly_json(b, names)?.mul(&det(&sub, nv)));
                }
            }
            let ok = rest.is_zero();
            Ok((
                Component { gens, graph: None },
                ok,
                json!({"component": ci, "kind": "smooth complete intersection (radical, CA-RAD-J)", "ok": ok,
                       "unit_identity_residual_terms": rest.t.len()}),
            ))
        }
        _ => Err(format!("component {ci}: \"kind\": graph | smooth")),
    }
}

impl Component {
    /// f ∈ P: substitution for a graph, cofactors otherwise.
    fn contains(&self, f: &SPoly, cof: Option<&Value>, names: &[String]) -> Result<bool, String> {
        if let Some(g) = &self.graph {
            let mut h = f.clone();
            for (p, phi) in g {
                h = h.compose(*p, phi);
            }
            return Ok(h.is_zero());
        }
        let cof = poly_list(cof.ok_or("membership cofactors missing for a smooth component")?, names, "membership")?;
        Ok(combination(f, &cof, &self.gens))
    }
}

/// CA-RAD on parsed data: I = (gens) equals ∩ P_j, all radical. `names` are the ring variables.
pub fn radical_check(names: &[String], gens: &[SPoly], cert: &Value) -> Result<(bool, Value), String> {
    let comps_v = cert["components"].as_array().ok_or("radical: \"components\"")?;
    if comps_v.is_empty() {
        return Err("radical: at least one component".into());
    }
    let mut ok = true;
    let mut parts = vec![];
    let mut comps = vec![];
    for (ci, c) in comps_v.iter().enumerate() {
        let (comp, o, rep) = component(c, names, ci)?;
        ok &= o;
        parts.push(rep);
        // I ⊆ P_j
        let mut bad = vec![];
        for (k, g) in gens.iter().enumerate() {
            let cof = c["membership"].get(k);
            if !comp.contains(g, cof, names)? {
                bad.push(k + 1);
            }
        }
        ok &= bad.is_empty();
        parts.push(json!({"check": format!("I ⊆ P_{ci}"), "ok": bad.is_empty(), "failed_generators": bad}));
        comps.push(comp);
    }
    let nv = names.len();
    let r = comps.len();
    if r == 1 {
        let cl =
            cert["contained"].as_array().ok_or("radical: \"contained\": cofactors of each generator of P_0 on I")?;
        let mut bad = vec![];
        for (i, g) in comps[0].gens.iter().enumerate() {
            let cof =
                poly_list(cl.get(i).ok_or("radical: one cofactor list per generator of P_0")?, names, "contained")?;
            if !combination(g, &cof, gens) {
                bad.push(i);
            }
        }
        ok &= bad.is_empty();
        parts.push(json!({"check": "P_0 ⊆ I", "ok": bad.is_empty(), "failed": bad}));
    } else {
        // elimination: ring [t_0..t_{r−1}, names…]
        let el = &cert["elimination"];
        let mut enames: Vec<String> = (0..r).map(|j| format!("t{j}")).collect();
        if names.iter().any(|n| enames.contains(n)) {
            return Err("radical: the names t0, t1, … are reserved for the elimination variables".into());
        }
        enames.extend(names.iter().cloned());
        let ne = enames.len();
        let lift = |p: &SPoly| p.remap(ne, &(r..ne).collect::<Vec<_>>());
        let g = poly_list(&el["basis"], &enames, "elimination.basis")?;
        let o = Order::Block(r);
        let gb = is_groebner(&g, o);
        let gb_ok = gb.is_ok();
        ok &= gb_ok;
        parts.push(json!({"check": "elimination basis is a Gröbner basis for the block order t ≫ λ (CA-GB)",
                          "ok": gb_ok, "s_pairs": gb.as_ref().ok(), "failing_pair": gb.err()}));
        // M ⊆ (G)
        let mut mgens = vec![];
        let mut sum_t = SPoly::zero(ne);
        for (j, comp) in comps.iter().enumerate() {
            let tj = SPoly::var(ne, j);
            sum_t = sum_t.add(&tj);
            for p in &comp.gens {
                mgens.push(tj.mul(&lift(p)));
            }
        }
        mgens.push(SPoly::one(ne).sub(&sum_t));
        let m_ok = mgens.iter().all(|m| reduce(m, &g, o).is_zero());
        ok &= m_ok;
        parts.push(json!({"check": "M = (t_j P_j, 1 − Σ t_j) ⊆ (G)", "ok": m_ok}));
        // G ∩ Q[λ] ⊆ I
        let cofs = el["cofactors"].as_object().ok_or("elimination.cofactors: {index of G: cofactors on I}")?;
        let mut bad = vec![];
        let mut n_lambda = 0;
        for (i, p) in g.iter().enumerate() {
            if (0..r).any(|j| p.degree_in(j) > 0) {
                continue;
            }
            n_lambda += 1;
            // the t-exponents are 0: sending them to variable 0 adds nothing
            let back = p.remap(nv, &vec![0; r].into_iter().chain(0..nv).collect::<Vec<_>>());
            let good = match cofs.get(&i.to_string()) {
                Some(c) => combination(&back, &poly_list(c, names, "elimination cofactors")?, gens),
                None => false,
            };
            if !good {
                bad.push(i);
            }
        }
        ok &= bad.is_empty();
        parts.push(json!({"check": "G ∩ Q[λ] ⊆ I (cofactors)", "ok": bad.is_empty(), "eliminated": n_lambda,
                          "failed": bad}));
    }
    Ok((ok, json!(parts)))
}

/// `ideal_radical` command.
pub fn radical_json(d: &Value) -> Result<Value, String> {
    let names = names_json(d, "vars")?;
    let gens = poly_list(&d["generators"], &names, "generators")?;
    if gens.is_empty() {
        return Err("ideal_radical: at least one generator".into());
    }
    let (ok, parts) = radical_check(&names, &gens, d)?;
    Ok(json!({"outcome": if ok { "proved" } else { "not_concluded" },
              "statement": "I = (generators) is the intersection of the given components, each prime (graph) or \
                 radical (smooth complete intersection); hence I is radical: rad(I) = I (CA-RAD)",
              "parts": parts}))
}

/// `groebner_check` command: CA-GB for a given basis and order, with optional memberships by reduction.
pub fn groebner_json(d: &Value) -> Result<Value, String> {
    let names = names_json(d, "vars")?;
    let g = poly_list(&d["basis"], &names, "basis")?;
    let o = Order::from_json(&d["order"])?;
    if let Order::Block(k) = o {
        if k > names.len() {
            return Err("groebner_check: block size larger than the number of variables".into());
        }
    }
    let gb = is_groebner(&g, o);
    let ok = gb.is_ok();
    let mut members = vec![];
    if let Some(fs) = d["reduce"].as_array() {
        for f in fs {
            let r = reduce(&poly_json(f, &names)?, &g, o);
            // membership is decided by the normal form only when the basis is a Gröbner basis
            members.push(json!({"normal_form": display(&r, &names), "in_ideal": if ok { json!(r.is_zero()) } else { Value::Null }}));
        }
    }
    Ok(json!({"outcome": if ok { "proved" } else { "false" },
              "statement": "the basis is a Gröbner basis of the ideal it generates for the order (CA-GB); \
                 normal forms are exact",
              "s_pairs": gb.as_ref().ok(), "failing_pair": gb.err(), "reduce": members}))
}
