//! Search a finite cone of weighted polynomial squares. The LP only proposes
//! the free coordinates of an exact affine space. An answer is published
//! only after the standalone contact_matrix judge checks the emitted JSON.
use super::{array, difference, inputs, list, poly, symmetric, Domain, Matrix, SPoly};
use crate::lp::{self, Engine, Form, LpProblem, Status};
use crate::witness::{independent_rows, nearest_rational, Rules};
use rug::{Integer, Rational as R};
use serde_json::{json, Value};
use std::collections::BTreeMap;

struct Atom {
    index: usize,
    vector: Vec<SPoly>,
    scalar: bool,
}

fn indexed<'a>(item: &'a Value, domain: &Domain) -> Result<(usize, &'a Value), String> {
    let [index, v] = array(item, "basis or vectors term")? else {
        return Err("expected [inequality index, polynomial or vector]".into());
    };
    let i = index
        .as_u64()
        .and_then(|i| usize::try_from(i).ok())
        .filter(|&i| i < domain.g.len())
        .ok_or("invalid inequality index (0 stands for 1)")?;
    Ok((i, v))
}

// For each scalar p generate p, p e_i and p (e_i ± e_j). User-provided
// polynomial directions need not be multiples of constant vectors.
fn dictionary(d: &Value, domain: &Domain, m: usize) -> Result<Vec<Atom>, String> {
    let mut atoms = vec![];
    for term in array(&d["basis"], "basis")? {
        let (index, p) = indexed(term, domain)?;
        let p = poly(p, &domain.vars)?;
        atoms.push(Atom { index, vector: vec![p.clone()], scalar: true });
        for i in 0..m {
            let mut v = vec![SPoly::zero(p.nv); m];
            v[i] = p.clone();
            atoms.push(Atom { index, vector: v.clone(), scalar: false });
            for j in i + 1..m {
                for sign in [p.clone(), p.neg()] {
                    let mut pair = v.clone();
                    pair[j] = sign;
                    atoms.push(Atom { index, vector: pair, scalar: false });
                }
            }
        }
    }
    if let Some(extra) = d.get("vectors") {
        for term in array(extra, "vectors")? {
            let (index, v) = indexed(term, domain)?;
            let vector = list(v, &domain.vars, "vector")?;
            if vector.len() != m {
                return Err("vectors: expected one entry per component of h".into());
            }
            atoms.push(Atom { index, vector, scalar: false });
        }
    }
    Ok(atoms)
}

struct Pair {
    sigma: SPoly,
    a: Matrix,
}

impl Pair {
    fn zero(n: usize, m: usize) -> Self {
        Self { sigma: SPoly::zero(n), a: vec![vec![SPoly::zero(n); m]; m] }
    }

    fn add(&mut self, atom: &Atom, domain: &Domain, c: &R) {
        let g = domain.g[atom.index].scale(c);
        let v = &atom.vector;
        if atom.scalar {
            self.sigma = self.sigma.add(&g.mul(&v[0]).mul(&v[0]));
        } else {
            for (i, p) in v.iter().enumerate().filter(|(_, p)| !p.is_zero()) {
                let gp = g.mul(p);
                for (j, q) in v.iter().enumerate().filter(|(_, q)| !q.is_zero()) {
                    self.a[i][j] = self.a[i][j].add(&gp.mul(q));
                }
            }
        }
    }

    fn shifts(&mut self, ds: &R, da: &R) {
        let n = self.sigma.nv;
        self.sigma = self.sigma.add(&SPoly::constant(n, ds.clone()));
        for (i, row) in self.a.iter_mut().enumerate() {
            row[i] = row[i].add(&SPoly::constant(n, da.clone()));
        }
    }
}

// One row per (identity number, monomial). No point sampling.
type Rows = BTreeMap<(usize, Vec<u32>), Vec<R>>;

struct Equations<'a> {
    f: &'a SPoly,
    h: &'a [SPoly],
    sigma: Option<SPoly>,
    a: Option<Matrix>,
    correction: SPoly,
    count: usize,
}

impl Equations<'_> {
    fn column(&self, rows: &mut Rows, k: usize, item: &Pair) {
        let mut block = 0;
        let mut append = |p: &SPoly, target: &SPoly| {
            let diff;
            let value = if k == 0 {
                diff = p.sub(target);
                &diff
            } else {
                p
            };
            for (exponent, c) in &value.t {
                rows.entry((block, exponent.clone())).or_insert_with(|| vec![R::new(); self.count])[k] = c.clone();
            }
            block += 1;
        };
        append(&difference(&item.sigma, self.f, self.h, &item.a), &self.correction);
        if let Some(s) = &self.sigma {
            append(&item.sigma, s);
        }
        if let Some(a) = &self.a {
            for (i, row) in a.iter().enumerate() {
                for (j, p) in row.iter().enumerate().skip(i) {
                    append(&item.a[i][j], p);
                }
            }
        }
    }
}

// The first three columns correspond to the common scale r and both
// scaled margins. Substitute 1+x for each of those three variables.
// Now every variable x must merely be nonnegative, even on a face.
fn propose(rows: Rows, n: usize) -> (Option<Vec<R>>, Value) {
    let a: Vec<_> = rows.into_values().collect();
    let b: Vec<R> = a.iter().map(|row| -row[0].clone() - &row[1] - &row[2]).collect();
    let mut report = json!({"equations":a.len(),"unknowns":n,"engine":"none"});
    let Some((reduced, rhs)) = independent_rows(&a, &b) else {
        report["status"] = json!("inconsistent_equalities");
        return (None, report);
    };
    // independent_rows eliminates both above and below each pivot, but
    // does not normalise pivot rows. Express all x as psi + L z over Q.
    let mut pivot = vec![None; n];
    for (row, v) in reduced.iter().enumerate() {
        let k = v.iter().position(|c| c != &0).expect("independent row");
        pivot[k] = Some(row);
    }
    let free: Vec<_> = (0..n).filter(|&i| pivot[i].is_none()).collect();
    let mut psi = vec![R::new(); n];
    let mut l = vec![vec![R::new(); free.len()]; n];
    for (i, p) in pivot.iter().enumerate() {
        if let Some(k) = *p {
            let row = &reduced[k];
            psi[i] = rhs[k].clone() / &row[i];
            for (j, &col) in free.iter().enumerate() {
                l[i][j] = -row[col].clone() / &row[i];
            }
        }
    }
    for (j, &i) in free.iter().enumerate() {
        l[i][j] = R::from(1);
    }
    report["free"] = json!(free.len());
    if free.is_empty() {
        let ok = psi.iter().all(|x| x >= &0);
        report["status"] = json!(if ok { "exact" } else { "negative_coordinate" });
        return (ok.then_some(psi), report);
    }

    // Positive row scaling preserves the feasibility question and avoids
    // huge LP entries. Cap the auxiliary margin by 1, since only its sign
    // is relevant and the homogenised problem allows arbitrary scaling.
    let mut problem =
        LpProblem { n_rows: n + 1, n_base: free.len(), l: vec![], psi: vec![], c: 0., form: Form::Margin };
    for (i, row) in l.iter().enumerate() {
        let scale = row.iter().chain([&psi[i]]).map(|p| p.clone().abs()).fold(R::from(1), std::cmp::max);
        problem.psi.push((psi[i].clone() / &scale).to_f64());
        for (j, c) in row.iter().enumerate().filter(|(_, c)| *c != &0) {
            problem.l.push((i, j, (c.clone() / &scale).to_f64()));
        }
    }
    problem.psi.push(1.);
    let sol = lp::solve_lp(&problem, Engine::Auto);
    report["engine"] = json!(sol.engine);
    report["fallback"] = json!(sol.fallback);
    if sol.status != Status::Optimal || sol.primal.len() != free.len() || !sol.primal.iter().all(|p| p.is_finite()) {
        report["status"] = json!("no_numeric_proposal");
        return (None, report);
    }
    // Never use the LP margin as proof. Round only free coordinates, lift
    // the rest exactly, then check nonnegativity including the scale shifts.
    for bits in Rules::standard().denominators_log2.into_iter().map(Some).chain([None]) {
        let limit = bits.map(|k| Integer::from(1) << k);
        let z: Vec<R> = sol
            .primal
            .iter()
            .map(|&p| match &limit {
                Some(bound) => nearest_rational(p, bound),
                None => R::from_f64(p).expect("finite LP coordinate"),
            })
            .collect();
        let mut x = psi.clone();
        for (xi, row) in x.iter_mut().zip(&l) {
            for (c, v) in row.iter().zip(&z) {
                *xi += c.clone() * v;
            }
        }
        if x.iter().all(|p| p >= &0) {
            report["status"] = json!("reconstructed");
            report["denominator_log2"] = json!(bits);
            return (Some(x), report);
        }
    }
    report["status"] = json!("no_nonnegative_reconstruction");
    (None, report)
}

fn cofactor_sum(v: &Value, domain: &Domain, m: usize) -> Result<Matrix, String> {
    let entries = array(v, "proof cofactors")?;
    if entries.len() != domain.e.len() {
        return Err("expected one cofactor matrix per equality".into());
    }
    let mut out = vec![vec![SPoly::zero(domain.vars.len()); m]; m];
    for (term, eq) in entries.iter().zip(&domain.e) {
        let matrix = symmetric(term, &domain.vars, m)?;
        for (r, row) in out.iter_mut().zip(&matrix) {
            for (p, c) in r.iter_mut().zip(row) {
                *p = p.add(&c.mul(eq));
            }
        }
    }
    Ok(out)
}

pub(super) fn run(d: &Value) -> Result<Value, String> {
    // Missing targets mean synthesis. A misspelled target must never
    // convert a prescribed factorisation into a different search problem.
    for key in d.as_object().ok_or("contact_discover: object expected")?.keys() {
        match key.as_str() {
            "vars"
            | "inequalities"
            | "equalities"
            | "h"
            | "f"
            | "multiplier"
            | "matrix"
            | "identity_cofactors"
            | "multiplier_cofactors"
            | "matrix_cofactors"
            | "basis"
            | "vectors" => {}
            _ => return Err(format!("contact_discover: unknown field {key}")),
        }
    }
    let (domain, h, f) = inputs(d)?;
    let names = &domain.vars;
    let m = h.len();
    let atoms = dictionary(d, &domain, m)?;
    let empty = json!([]);
    let mc = d.get("multiplier_cofactors").unwrap_or(&empty);
    let ac = d.get("matrix_cofactors").unwrap_or(&empty);
    let ic = d.get("identity_cofactors").unwrap_or(&empty);
    let cof = list(ic, names, "identity_cofactors")?;
    if cof.len() != domain.e.len() {
        return Err("identity_cofactors: one polynomial per equality".into());
    }
    let correction = cof.iter().zip(&domain.e).fold(SPoly::zero(f.nv), |s, (p, e)| s.add(&p.mul(e)));
    let equations = Equations {
        f: &f,
        h: &h,
        sigma: d.get("multiplier").map(|v| poly(v, names)).transpose()?,
        a: d.get("matrix").map(|v| symmetric(v, names, m)).transpose()?,
        correction,
        count: atoms.len() + 3,
    };
    let mut pair = Pair { sigma: cofactor_sum(mc, &domain, 1)?[0][0].clone(), a: cofactor_sum(ac, &domain, m)? };
    let mut rows = Rows::new();
    equations.column(&mut rows, 0, &pair);
    for k in 1..=2 {
        let mut unit = Pair::zero(f.nv, m);
        unit.shifts(&R::from((k == 1) as u32), &R::from((k == 2) as u32));
        equations.column(&mut rows, k, &unit);
    }
    for (i, atom) in atoms.iter().enumerate() {
        let mut direction = Pair::zero(f.nv, m);
        direction.add(atom, &domain, &R::from(1));
        equations.column(&mut rows, i + 3, &direction);
    }
    let (answer, report) = propose(rows, equations.count);
    let Some(x) = answer else {
        return Ok(json!({"outcome":"not_concluded","search":report,
          "statement":"No certificate recovered with this dictionary and reconstruction."}));
    };
    let scale = x[0].clone() + 1u32;
    let ds = (x[1].clone() + 1u32) / &scale;
    let da = (x[2].clone() + 1u32) / &scale;
    pair.shifts(&ds, &da);
    let mut scalar = vec![];
    let mut matrix = vec![];
    for (atom, weight) in atoms.iter().zip(&x[3..]) {
        if weight == &0 {
            continue;
        }
        let c = weight.clone() / &scale;
        pair.add(atom, &domain, &c);
        let squares = if atom.scalar { &mut scalar } else { &mut matrix };
        squares.push(json!([
            atom.index,
            c.to_string(),
            atom.vector.iter().map(|p| p.to_json(names)).collect::<Vec<_>>()
        ]));
    }
    let sigma = d.get("multiplier").cloned().unwrap_or_else(|| pair.sigma.to_json(names));
    let a = d.get("matrix").cloned().unwrap_or_else(|| {
        json!(pair.a.iter().map(|row| row.iter().map(|p| p.to_json(names)).collect::<Vec<_>>()).collect::<Vec<_>>())
    });
    let certificate = json!({
        "vars":names,"inequalities":d["inequalities"],"equalities":d["equalities"],
        "f":d["f"],"h":d["h"],"multiplier":sigma,"matrix":a,"identity_cofactors":ic,
        "multiplier_proof":{"margin":ds.to_string(),"squares":scalar,"cofactors":mc},
        "matrix_proof":{"margin":da.to_string(),"squares":matrix,"cofactors":ac}
    });
    let judge = super::call(&certificate)?;
    let mut result = json!({"outcome":judge["outcome"],"search":report,"judge":judge});
    if result["outcome"] == "proved" {
        result["certificate"] = certificate;
    }
    Ok(result)
}
