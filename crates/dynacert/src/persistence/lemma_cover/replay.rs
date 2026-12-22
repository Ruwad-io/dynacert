//! Exact replay. Each group charges column j the ceiling of its load
//! divided by its unit. All group charges together must fit the price of j.
use super::{fields, label, tuple, Catalog, Rules};
use serde_json::{json, Value};

fn index(v: &Value, size: usize) -> Result<usize, String> {
    usize::try_from(label(v)?).ok().filter(|&i| i < size).ok_or_else(|| "index out of range".into())
}

fn list(v: &Value, limit: usize) -> Result<&[Value], String> {
    v.as_array().filter(|l| l.len() <= limit).map(Vec::as_slice).ok_or_else(|| "expected a bounded list".into())
}

pub(super) fn packing(cat: &Catalog, rules: &Rules, groups: &Value) -> Result<u64, String> {
    let n = cat.target.len();
    let mut seen = vec![false; n];
    let mut left = cat.costs.clone();
    let mut lower = 0;
    for g in list(groups, n)? {
        fields(g, &["unit", "weights"])?;
        let d = label(&g["unit"])?;
        if d == 0 {
            return Err("a packing unit must be positive".into());
        }
        let mut weights = Vec::new();
        let mut mass = 0u64;
        for pair in list(&g["weights"], n)? {
            let pair = tuple(pair, 2)?;
            let a = index(&pair[0], n)?;
            let w = label(&pair[1])?;
            if w == 0 || w > rules.weight || cat.target[a] != b'1' || seen[a] {
                return Err("bad weight or repeated or inactive position".into());
            }
            seen[a] = true;
            weights.push((a, w));
            mass += w;
        }
        if weights.is_empty() {
            return Err("empty packing group".into());
        }
        for (&mask, remaining) in cat.masks.iter().zip(&mut left) {
            let load: u64 = weights.iter().filter(|&&(a, _)| mask[a] == b'1').map(|p| p.1).sum();
            *remaining = remaining.checked_sub(load.div_ceil(d)).ok_or("column charged above its price")?;
        }
        lower += mass.div_ceil(d);
    }
    Ok(lower)
}

pub(super) fn check(cat: &Catalog, rules: &Rules, cert: &Value) -> Result<Value, String> {
    if let Some(v) = cert.get("missing") {
        fields(cert, &["missing"])?;
        let a = index(v, cat.target.len())?;
        if cat.target[a] == b'0' || cat.masks.iter().any(|m| m[a] == b'1') {
            return Err("the claimed missing residue is not a gap".into());
        }
        return Ok(json!({"verdict":"uncovered","missing":a}));
    }
    fields(cert, &["selected", "packing", "count"])?;
    let choices = list(&cert["selected"], cat.masks.len())?;
    let mut selected = Vec::with_capacity(choices.len());
    let mut seen = vec![false; cat.masks.len()];
    let mut upper = 0;
    for v in choices {
        let j = index(v, cat.masks.len())?;
        if seen[j] {
            return Err("repeated library index".into());
        }
        seen[j] = true;
        upper += cat.costs[j];
        selected.push(j);
    }
    if cat.first_missing(&selected).is_some() {
        return Err("the chosen laws leave a gap".into());
    }
    let base = packing(cat, rules, &cert["packing"])?;
    let test = cert.get("count").map(|v| super::count::check(cat, rules, v)).transpose()?;
    let lower = test.as_ref().map_or(base, |(b, _)| base.max(*b));
    if lower > upper {
        return Err("inconsistent integer bounds".into());
    }
    let verdict = if lower == upper { "optimal" } else { "bounded" };
    // A nonempty target needs at least one law. Every height l proof
    // uses strictly fewer than 2^l of them. A binary dispatch tree
    // on k selected entries needs at most ceil(log2(k)) + 4 levels.
    let max_price = cat.costs.iter().copied().max().unwrap_or_default();
    let entries = lower.div_ceil(max_price.max(1)).max(u64::from(cat.target.contains(&b'1')));
    let height_lower = entries.checked_ilog2().map_or(0, |h| h + 1);
    let height_upper = selected.len().max(1).next_power_of_two().ilog2() + 4;
    Ok(json!({"verdict":verdict, "price":{"lower":lower,"upper":upper},
        "entries":{"lower":entries,"upper":selected.len()},
        "height":{"lower":height_lower,"upper":height_upper},
        "term_depth":0,"packing_lower":base,"count":test.map(|(_,v)|v)}))
}
