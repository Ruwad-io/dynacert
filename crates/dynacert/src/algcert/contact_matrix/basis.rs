//! Produce h and a finite dictionary for contact_discover. Neither the
//! completeness of the charts nor a radical-ideal assertion is trusted:
//! the final claim on the whole domain comes from contact_matrix.
use super::{array, discover, domain_and_f, identifiers, list, Domain, SPoly};
use crate::{pde_thresholds::exponents, witness::independent_rows};
use rug::Rational as R;
use serde_json::{json, Value};
use std::collections::BTreeMap;

pub(super) mod auto;

// Both affine eliminations work on dense rational matrices. These are
// proposal budgets only. Exhaustion gives no mathematical obstruction.
const MAX_COLUMNS: usize = 512;

fn divides(a: &[u32], b: &[u32]) -> bool {
    a.iter().zip(b).all(|(i, j)| i <= j)
}

fn monomial(e: &[u32]) -> SPoly {
    let mut p = SPoly::zero(e.len());
    p.t.insert(e.to_vec(), R::from(1));
    p
}

// All monomials vanish individually iff a point lies on a coordinate
// subspace on which f vanishes identically. Keep minimal supports only.
fn coordinate(f: &SPoly) -> Vec<SPoly> {
    let mut supports: Vec<Vec<u32>> = f.t.keys().map(|e| e.iter().map(|&k| k.min(1)).collect()).collect();
    supports.sort_by_key(|e| (e.iter().sum::<u32>(), e.clone()));
    supports.dedup();
    let mut kept: Vec<Vec<u32>> = vec![];
    for e in supports {
        if !kept.iter().any(|a| divides(a, &e)) {
            kept.push(e);
        }
    }
    kept.iter().map(|e| monomial(e)).collect()
}

fn image(e: &[u32], chart: &[SPoly], np: usize) -> SPoly {
    let mut p = SPoly::one(np);
    for (&k, q) in e.iter().zip(chart) {
        if k != 0 {
            p = p.mul(&q.pow(k));
        }
    }
    p
}

fn monomials(f: &SPoly, log: &mut Value) -> Option<Vec<Vec<u32>>> {
    let degree = f.t.keys().map(|e| e.iter().map(|&k| u64::from(k)).sum::<u64>()).max().unwrap_or(0) / 2;
    log["degree"] = json!(degree);
    if degree == 0 || f.nv == 0 {
        return None;
    }
    // C(n+D,D) grows monotonically with n. Check it before enumeration.
    let mut count = 1_u128;
    for i in 1..=f.nv {
        count = count * (u128::from(degree) + i as u128) / i as u128;
        if count > MAX_COLUMNS as u128 {
            log["reason"] = json!("chart monomial budget");
            return None;
        }
    }
    let mut mon: Vec<Vec<u32>> =
        exponents(f.nv, degree as usize).into_iter().map(|e| e.into_iter().map(|k| k as u32).collect()).collect();
    // exponents is lexicographic, sort_by_key is stable.
    mon.sort_by_key(|e| e.iter().sum::<u32>());
    Some(mon)
}

fn chart_kernel(d: &Value, f: &SPoly, log: &mut Value) -> Result<Vec<SPoly>, String> {
    let params = identifiers(d, "parameters")?;
    let charts =
        array(&d["charts"], "charts")?.iter().map(|v| list(v, &params, "chart")).collect::<Result<Vec<_>, _>>()?;
    if charts.is_empty() || charts.iter().any(|c| c.len() != f.nv) {
        return Err("charts: expected nonempty list of maps with one entry per variable".into());
    }
    let Some(mon) = monomials(f, log) else { return Ok(vec![]) };
    let mut rows = BTreeMap::new();
    for (i, c) in charts.iter().enumerate() {
        let residual =
            f.t.iter().fold(SPoly::zero(params.len()), |p, (e, b)| p.add(&image(e, c, params.len()).scale(b)));
        if !residual.is_zero() {
            log["reason"] = json!("f does not vanish identically on a supplied chart");
            log["chart"] = json!(i);
            log["residual"] = residual.to_json(&params);
            return Ok(vec![]);
        }
        for (k, e) in mon.iter().enumerate() {
            for (p, b) in image(e, c, params.len()).t {
                rows.entry((i, p)).or_insert_with(|| vec![R::new(); mon.len()])[k] = b;
            }
        }
    }
    let rows: Vec<_> = rows.into_values().collect();
    relations(&mon, &rows, log)
}

// Graded lexicographic elimination of all parameter coefficients. A
// nonpivot column is the leading monomial of a relation. Earlier leading
// monomials divide every redundant leading term, so a generating subset
// suffices for all relations up to this degree, even for several charts.
fn relations(mon: &[Vec<u32>], rows: &[Vec<R>], log: &mut Value) -> Result<Vec<SPoly>, String> {
    let (a, _) = independent_rows(rows, &vec![R::new(); rows.len()]).ok_or("homogeneous elimination failed")?;
    let pivots: Vec<_> = a.iter().map(|r| r.iter().position(|v| v != &0).expect("independent row")).collect();
    log["monomials"] = json!(mon.len());
    log["rank"] = json!(pivots.len());
    log["relations"] = json!(mon.len() - pivots.len());
    let mut leading: Vec<usize> = vec![];
    let mut out = vec![];
    for (k, e) in mon.iter().enumerate() {
        if pivots.contains(&k) || leading.iter().any(|&i| divides(&mon[i], e)) {
            continue;
        }
        let mut p = monomial(e);
        for (&j, row) in pivots.iter().zip(&a) {
            if row[k] != 0 {
                p.t.insert(mon[j].clone(), -row[k].clone() / &row[j]);
            }
        }
        leading.push(k);
        out.push(p);
    }
    Ok(out)
}

fn dimension(m: usize, p: usize, g: usize) -> usize {
    // m*p lifted scalar entries, plus and minus on each pair.
    let square = |x: usize| x.saturating_mul(x);
    square(m.saturating_mul(p))
        .saturating_add(p)
        .saturating_add((g - 1).saturating_mul(square(m).saturating_add(1)))
        .saturating_add(3)
}

// Generate precisely the matrix squares on one or two signed entries
// of the lift (1,x_1,...,x_n) tensor h. Same-monomial pairs are already
// generated by contact_discover. The constraints g_i use constants.
fn lifted(domain: &Domain, m: usize, base: &mut Vec<Value>) -> Vec<Value> {
    let mut p = vec![SPoly::one(domain.vars.len())];
    for (i, name) in domain.vars.iter().enumerate() {
        base.push(json!([0, name]));
        p.push(SPoly::var(domain.vars.len(), i));
    }
    let mut vectors = vec![];
    for (i, u) in p.iter().enumerate() {
        for v in &p[..i] {
            for a in 0..m {
                for b in 0..m {
                    for sign in [v.clone(), v.neg()] {
                        let mut row = vec![SPoly::zero(domain.vars.len()); m];
                        row[a] = u.clone();
                        row[b] = row[b].add(&sign);
                        vectors.push(json!([0, row.iter().map(|q| q.to_json(&domain.vars)).collect::<Vec<_>>()]));
                    }
                }
            }
        }
    }
    vectors
}

pub(super) fn run(d: &Value) -> Result<Value, String> {
    for k in d.as_object().ok_or("contact_basis: object expected")?.keys() {
        if !matches!(k.as_str(), "vars" | "inequalities" | "equalities" | "f" | "parameters" | "charts") {
            return Err(format!("contact_basis: unknown field {k}"));
        }
    }
    let (domain, f) = domain_and_f(d)?;
    let charts = d.get("charts").is_some();
    if charts != d.get("parameters").is_some() {
        return Err("charts and parameters must be supplied together".into());
    }
    let mut log = json!({"method":if charts {"polynomial_charts"} else {"coordinate_subspaces"}});
    let h = if charts { chart_kernel(d, &f, &mut log)? } else { coordinate(&f) };
    certify(d, &domain, &h, log)
}

fn certify(d: &Value, domain: &Domain, h: &[SPoly], log: Value) -> Result<Value, String> {
    let hs: Vec<_> = h.iter().map(|p| p.to_json(&domain.vars)).collect();
    let m = h.len();
    let mut out = json!({"outcome":"not_concluded","extraction":log,"h":hs,"subdivisions":0});
    if m == 0 {
        out["reason"] = json!("no candidate contact generators");
        return Ok(out);
    }
    let g = domain.g.len();
    if dimension(m, 1, g) > MAX_COLUMNS {
        out["reason"] = json!("dictionary budget");
        return Ok(out);
    }
    let mut base: Vec<_> = (0..g).map(|i| json!([i, 1])).collect();
    let ne = domain.e.len();
    let mut request = json!({
        "vars":domain.vars,"inequalities":d["inequalities"],"equalities":d["equalities"],
        "identity_cofactors":vec![0;ne],"matrix_cofactors":vec![vec![vec![0;m];m];ne],
        "multiplier_cofactors":vec![[[0]];ne],"h":hs,"f":d["f"],"multiplier":1
    });
    let mut attempts = vec![];
    for stage in ["constant", "affine", "free_multiplier"] {
        if stage == "affine" {
            if dimension(m, domain.vars.len() + 1, g) > MAX_COLUMNS {
                out["reason"] = json!("lifted dictionary budget");
                break;
            }
            request["vectors"] = json!(lifted(domain, m, &mut base));
        } else if stage == "free_multiplier" {
            request.as_object_mut().unwrap().remove("multiplier");
        }
        request["basis"] = json!(base);
        let mut result = discover(&request)?;
        attempts.push(json!({"stage":stage,"outcome":result["outcome"],"search":result["search"]}));
        if result["outcome"] == "proved" {
            out["outcome"] = json!("proved");
            out["certificate"] = result["certificate"].take();
            out["judge"] = result["judge"].take();
            break;
        }
    }
    out["attempts"] = json!(attempts);
    Ok(out)
}
