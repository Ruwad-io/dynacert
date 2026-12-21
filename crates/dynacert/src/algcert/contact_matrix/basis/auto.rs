//! Find all families x_i = s_i t^w_i, s_i in {-1,0,1}, t > 0,
//! on which the supplied polynomial vanishes identically. Work with
//! rational linear equations on w, never a bounded search for exponents.
//! The rows on candidate monomials come from exponent coincidences on
//! each solution space. Only the standalone contact judge can certify f.
use super::{certify, domain_and_f, independent_rows, monomials, relations, SPoly, R};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

mod dilations;

type Constraints = Vec<Vec<R>>;
const MAX_VARIABLES: usize = 7;
const MAX_STATES: usize = 4096;
const MAX_ENTRIES: usize = 1_000_000;

fn sign(e: &[u32], anchor: &[i8]) -> i8 {
    let mut s = 1;
    for (&k, &a) in e.iter().zip(anchor) {
        if k == 0 {
            continue;
        }
        if a == 0 {
            return 0;
        }
        if k % 2 != 0 {
            s *= a;
        }
    }
    s
}

// Canonical representatives of exponent vectors modulo the equations.
// Independent rows eliminate both above and below each pivot.
fn reduce(e: &[u32], rows: &Constraints) -> Vec<R> {
    let mut v = e.iter().copied().map(R::from).collect::<Vec<_>>();
    for row in rows {
        let j = row.iter().position(|x| x != &0).expect("independent row");
        if v[j] != 0 {
            let k = v[j].clone();
            for (p, a) in v.iter_mut().zip(row) {
                *p -= k.clone() * a;
            }
        }
    }
    v
}

fn impose(rows: &Constraints, left: &[R], right: &[R]) -> Constraints {
    let mut a = rows.clone();
    a.push(left.iter().zip(right).map(|(x, y)| R::from(x - y)).collect());
    let (mut out, _) = independent_rows(&a, &vec![R::new(); a.len()]).expect("homogeneous system");
    for row in &mut out {
        let p = row.iter().find(|x| **x != 0).expect("independent row").clone();
        for v in row {
            *v /= &p;
        }
    }
    out
}

#[derive(Default)]
struct Families {
    anchors: usize,
    states: usize,
    pieces: usize,
    largest: usize,
    example: Value,
    // Coefficients in a row are ±1 and duplicate rows can be dropped.
    equations: BTreeSet<Vec<(usize, i8)>>,
}

impl Families {
    fn record(&mut self, anchor: &[i8], constraints: &Constraints, mon: &[Vec<u32>]) -> Result<(), &'static str> {
        let dim = anchor.iter().filter(|s| **s != 0).count() - constraints.len();
        if self.pieces == 0 || dim > self.largest {
            self.largest = dim;
            let rows =
                constraints.iter().map(|r| r.iter().map(ToString::to_string).collect::<Vec<_>>()).collect::<Vec<_>>();
            self.example = json!({"anchor":anchor,"weight_equations":rows});
        }
        self.pieces += 1;
        let mut blocks = BTreeMap::<Vec<R>, Vec<(usize, i8)>>::new();
        for (j, e) in mon.iter().enumerate() {
            let s = sign(e, anchor);
            if s != 0 {
                blocks.entry(reduce(e, constraints)).or_default().push((j, s));
            }
        }
        for mut row in blocks.into_values() {
            if row[0].1 < 0 {
                for (_, s) in &mut row {
                    *s = -*s;
                }
            }
            self.equations.insert(row);
            if self.equations.len() * mon.len() > MAX_ENTRIES {
                return Err("relation matrix budget");
            }
        }
        Ok(())
    }

    fn visit(
        &mut self,
        terms: &[(&[u32], R)],
        anchor: &[i8],
        rows: Constraints,
        mon: &[Vec<u32>],
        visited: &mut BTreeSet<Constraints>,
    ) -> Result<(), &'static str> {
        if !visited.insert(rows.clone()) {
            return Ok(());
        }
        if self.states >= MAX_STATES {
            return Err("weight system budget");
        }
        self.states += 1;
        let mut blocks = BTreeMap::<Vec<R>, R>::new();
        for (e, c) in terms {
            *blocks.entry(reduce(e, &rows)).or_default() += c;
        }
        blocks.retain(|_, c| *c != 0);
        if blocks.is_empty() {
            return self.record(anchor, &rows, mon);
        }
        // A nonzero block must collide with at least one opposite block.
        // Choose from the more numerous sign to reduce the branching.
        let positive = blocks.values().filter(|c| **c > 0).count() * 2 >= blocks.len();
        let first = blocks.iter().find(|(_, c)| (**c > 0) == positive).expect("nonempty majority").0;
        for (other, c) in &blocks {
            if (*c > 0) != positive {
                let more = impose(&rows, first, other);
                self.visit(terms, anchor, more, mon, visited)?;
            }
        }
        Ok(())
    }

    fn collect(&mut self, f: &SPoly, mon: &[Vec<u32>]) -> Result<(), &'static str> {
        if f.nv > MAX_VARIABLES {
            return Err("sign pattern budget");
        }
        for mut index in 0..3_usize.pow(f.nv as u32) {
            let mut anchor = vec![];
            for _ in 0..f.nv {
                anchor.push([0, 1, -1][index % 3]);
                index /= 3;
            }
            let terms =
                f.t.iter()
                    .filter_map(|(e, c)| {
                        let s = sign(e, &anchor);
                        (s != 0).then(|| (e.as_slice(), if s > 0 { c.clone() } else { -c.clone() }))
                    })
                    .collect::<Vec<_>>();
            // At t=1 the image is the anchor for every possible weight.
            if terms.iter().map(|(_, c)| c.clone()).sum::<R>() != 0 {
                continue;
            }
            self.anchors += 1;
            self.visit(&terms, &anchor, vec![], mon, &mut BTreeSet::new())?;
        }
        Ok(())
    }
}

pub(in crate::algcert::contact_matrix) fn run(d: &Value) -> Result<Value, String> {
    if d.get("completion").is_some() || d.get("negative_curve").is_some() || d.get("completion_proof").is_some() {
        return super::super::completion::run(d);
    }
    for k in d.as_object().ok_or("contact_auto: object expected")?.keys() {
        if !matches!(k.as_str(), "vars" | "inequalities" | "equalities" | "f" | "dilations") {
            return Err(format!("contact_auto: unknown field {k}"));
        }
    }
    let (domain, f) = domain_and_f(d)?;
    let dilations = match d.get("dilations") {
        None => false,
        Some(v) => v.as_bool().ok_or("contact_auto: dilations must be a boolean")?,
    };
    let mut info = json!({"method":if dilations {"scaled_laurent_families"} else {"signed_monomial_families"}});
    let Some(mon) = monomials(&f, &mut info) else {
        return certify(d, &domain, &[], info);
    };
    if dilations {
        let h = dilations::extract(&f, &mon, &mut info)?;
        return certify(d, &domain, &h, info);
    }
    let mut families = Families::default();
    let result = families.collect(&f, &mon);
    info["anchors"] = json!(families.anchors);
    info["systems"] = json!(families.states);
    info["pieces"] = json!(families.pieces);
    info["rows"] = json!(families.equations.len());
    if let Err(message) = result {
        info["reason"] = json!(message);
        return certify(d, &domain, &[], info);
    }
    if families.pieces == 0 {
        info["reason"] = json!("no signed anchor");
        return certify(d, &domain, &[], info);
    }
    info["max_dimension"] = json!(families.largest);
    info["example"] = families.example;
    let rows = families
        .equations
        .into_iter()
        .map(|equation| {
            let mut row = vec![R::new(); mon.len()];
            for (j, s) in equation {
                row[j] = R::from(s);
            }
            row
        })
        .collect::<Vec<_>>();
    let h = relations(&mon, &rows, &mut info)?;
    certify(d, &domain, &h, info)
}
