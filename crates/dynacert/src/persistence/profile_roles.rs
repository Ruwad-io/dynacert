//! Positions of a common point in increasing tuples of a common color.
//!
//! The finite population is given in its intended order. A positive witness
//! has one tuple per zero-based position and a final tuple omitting the point.
//! All its rows are checked against the supplied partial coloring. A negative
//! witness requires a complete coloring and a missing role per incident pair.
//! Unobserved colors are irrelevant to that check. Partial data can request
//! the next tuple without storing the full table of combinations.
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

struct Rules {
    n: usize,
    arity: usize,
    colors: usize,
    threshold: Option<usize>,
}

impl Rules {
    fn standard(n: usize, arity: usize, colors: usize) -> Result<Self, String> {
        if arity == 0 || arity > n || colors == 0 {
            return Err("expected positive arity <= number of points and positive colors".into());
        }
        // None means larger than the largest machine integer, never zero.
        let threshold = if arity == 1 {
            colors.checked_add(1)
        } else {
            u32::try_from(colors)
                .ok()
                .and_then(|c| 1_usize.checked_shl(c))
                .and_then(|size| size.checked_mul(arity - 1))
                .and_then(|base| base.checked_add(1))
        };
        Ok(Self { n, arity, colors, threshold })
    }

    fn tuple(&self, v: &Value) -> Result<Vec<usize>, String> {
        let row = v.as_array().filter(|r| r.len() == self.arity).ok_or("wrong tuple arity")?;
        let t = row.iter().map(index).collect::<Result<Vec<_>, _>>()?;
        if t[self.arity - 1] >= self.n || t.windows(2).any(|s| s[0] >= s[1]) {
            return Err("expected strictly increasing in-range point indices".into());
        }
        Ok(t)
    }
}

fn index(v: &Value) -> Result<usize, String> {
    v.as_u64().and_then(|i| usize::try_from(i).ok()).ok_or_else(|| "expected a nonnegative machine integer".into())
}

fn fields(v: &Value, allowed: &[&str]) -> Result<(), String> {
    let m = v.as_object().ok_or("expected an object for profile_roles")?;
    if m.keys().any(|k| !allowed.contains(&k.as_str())) {
        return Err("unexpected field for profile_roles".into());
    }
    Ok(())
}

type Table = BTreeMap<Vec<usize>, usize>;

fn read(d: &Value) -> Result<(Rules, Table), String> {
    fields(d, &["points", "arity", "colors", "observations", "certificate"])?;
    let points = d["points"].as_array().ok_or("expected an ordered array of distinct point names")?;
    let mut names = BTreeSet::new();
    for v in points {
        if !names.insert(v.as_str().ok_or("expected a string point name")?) {
            return Err("duplicate point name".into());
        }
    }
    let rules = Rules::standard(points.len(), index(&d["arity"])?, index(&d["colors"])?)?;
    let mut table = Table::new();
    for item in d["observations"].as_array().ok_or("expected an array of observations")? {
        fields(item, &["tuple", "color"])?;
        let color = index(&item["color"])?;
        if color >= rules.colors {
            return Err("color outside the declared palette".into());
        }
        if table.insert(rules.tuple(&item["tuple"])?, color).is_some() {
            return Err("duplicate observation".into());
        }
    }
    Ok((rules, table))
}

// Verify the witness directly from the input table, without any search state.
fn check_positive(r: &Rules, table: &Table, proof: &Value) -> Result<(), String> {
    fields(proof, &["point", "color", "tuples"])?;
    let v = index(&proof["point"])?;
    let color = index(&proof["color"])?;
    if v >= r.n || color >= r.colors {
        return Err("point or color outside the declared range".into());
    }
    let rows = proof["tuples"].as_array().filter(|a| a.len() == r.arity + 1).ok_or("expected one tuple per role")?;
    for (j, row) in rows.iter().enumerate() {
        let t = r.tuple(row)?;
        if table.get(&t) != Some(&color) {
            return Err("unobserved tuple or wrong color in the certificate".into());
        }
        if (j < r.arity && t[j] != v) || (j == r.arity && t.contains(&v)) {
            return Err("the tuple does not realize its claimed role".into());
        }
    }
    Ok(())
}

// Return the first lexicographic gap. Scan at most one more tuple than was
// supplied, even if the full binomial coefficient exceeds machine integers.
fn gap(r: &Rules, table: &Table) -> Option<Vec<usize>> {
    let mut row: Vec<_> = (0..r.arity).collect();
    for observed in table.keys() {
        if *observed != row {
            return Some(row);
        }
        let i = (0..r.arity).rev().find(|&j| row[j] < r.n - r.arity + j)?;
        row[i] += 1;
        for j in i + 1..r.arity {
            row[j] = row[j - 1] + 1;
        }
    }
    Some(row)
}

fn check_negative(r: &Rules, table: &Table, proof: &Value) -> Result<(), String> {
    fields(proof, &["missing"])?;
    if gap(r, table).is_some() {
        return Err("a negative witness requires a complete coloring".into());
    }
    let mut claims = BTreeMap::new();
    for row in proof["missing"].as_array().ok_or("expected missing-role triples")? {
        let t = row.as_array().filter(|t| t.len() == 3).ok_or("expected a missing-role triple")?;
        let (v, a, j) = (index(&t[0])?, index(&t[1])?, index(&t[2])?);
        if v >= r.n || a >= r.colors || j > r.arity || claims.insert((v, a), (j, 0_usize)).is_some() {
            return Err("invalid or duplicate missing-role claim".into());
        }
    }
    let mut totals = BTreeMap::<usize, usize>::new();
    for (t, &a) in table {
        *totals.entry(a).or_default() += 1;
        for (i, &v) in t.iter().enumerate() {
            let (j, count) = claims.get_mut(&(v, a)).ok_or("missing claim for an incident pair")?;
            if *j == i {
                return Err("a claimed missing position is realized".into());
            }
            *count += 1;
        }
    }
    for ((_, a), (j, count)) in claims {
        if count == 0 || (j == r.arity && totals.get(&a) != Some(&count)) {
            return Err("unnecessary claim or a claimed missing omission is realized".into());
        }
    }
    Ok(())
}

type Positions<'a> = BTreeMap<(usize, usize), BTreeMap<usize, &'a [usize]>>;

fn missing(positions: &Positions<'_>, v: usize, a: usize) -> usize {
    let mut first = 0;
    if let Some(ranks) = positions.get(&(v, a)) {
        for &i in ranks.keys() {
            if i != first {
                break;
            }
            first += 1;
        }
    }
    first
}

// A depth j and a mask of already covered colors describe a state. The first
// predecessor of each state is kept permanently. Reverse traversal of the
// depths ensures the same point cannot be used twice.
fn next_tuple(
    r: &Rules,
    size: usize,
    positions: &Positions<'_>,
    marked: &BTreeMap<usize, usize>,
) -> Result<Vec<usize>, String> {
    let active: Vec<_> = (0..r.colors).filter(|a| !marked.contains_key(a)).collect();
    let skip: BTreeSet<_> = marked.values().copied().collect();
    // Called only for arity >= 2 and a representable threshold <= n.
    let stride = 1_usize << active.len();
    let mut states: Vec<Option<(usize, usize)>> = vec![None; (r.arity - 1) * stride];
    let mut hit = vec![0_usize; r.arity];
    for v in (0..size).filter(|v| !skip.contains(v)) {
        hit.fill(0);
        for (i, &a) in active.iter().enumerate() {
            let j = missing(positions, v, a);
            if j == r.arity {
                return Err("unmarked color has no missing position".into());
            }
            hit[j] |= 1_usize << i;
        }
        for depth in (0..r.arity).rev() {
            let masks = if depth == 0 { 1 } else { stride };
            for mask in 0..masks {
                if depth > 0 && states[(depth - 1) * stride + mask].is_none() {
                    continue;
                }
                let new = mask | hit[depth];
                if depth + 1 < r.arity {
                    states[depth * stride + new].get_or_insert((v, mask));
                } else if new == stride - 1 {
                    let mut row = vec![v];
                    let mut prev = mask;
                    for j in (0..depth).rev() {
                        let (u, before) = states[j * stride + prev].ok_or("missing state predecessor")?;
                        row.push(u);
                        prev = before;
                    }
                    row.reverse();
                    return Ok(row);
                }
            }
        }
    }
    Err("no covering tuple at the guaranteed threshold".into())
}

enum Outcome {
    Proved(Value),
    Refuted(Value),
    Query(Vec<usize>),
}

fn search(r: &Rules, table: &Table) -> Result<Outcome, String> {
    let mut positions = Positions::new();
    let mut by_color = BTreeMap::<usize, Vec<&[usize]>>::new();
    for (row, &a) in table {
        by_color.entry(a).or_default().push(row);
        for (i, &v) in row.iter().enumerate() {
            positions.entry((v, a)).or_default().entry(i).or_insert(row);
        }
    }
    let mut marked = BTreeMap::new();
    for (&(v, a), rows) in &positions {
        if rows.len() == r.arity {
            if let Some(&omit) = by_color[&a].iter().find(|t| t.binary_search(&v).is_err()) {
                let mut tuples: Vec<_> = rows.values().copied().collect();
                tuples.push(omit);
                return Ok(Outcome::Proved(json!({"point":v,"color":a,"tuples":tuples})));
            }
            marked.entry(a).or_insert(v);
        }
    }
    if let Some(size) = r.threshold.filter(|&s| s <= r.n && r.arity >= 2) {
        let t = next_tuple(r, size, &positions, &marked)?;
        if table.contains_key(&t) {
            return Err("no progress in the role search".into());
        }
        return Ok(Outcome::Query(t));
    }
    if let Some(t) = gap(r, table) {
        return Ok(Outcome::Query(t));
    }
    let claims: Vec<_> = positions.keys().map(|&(v, a)| [v, a, missing(&positions, v, a)]).collect();
    Ok(Outcome::Refuted(json!({"missing":claims})))
}

/// One deterministic step on a partial coloring, or independent replay of a
/// supplied certificate. The arity itself is the role index for omission.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let (r, table) = read(d)?;
    let outcome = match d.get("certificate") {
        Some(c) if c.get("missing").is_some() => Outcome::Refuted(c.clone()),
        Some(c) => Outcome::Proved(c.clone()),
        None => search(&r, &table)?,
    };
    let (verdict, proof, query) = match outcome {
        Outcome::Proved(proof) => {
            check_positive(&r, &table, &proof)?;
            ("proved", proof, None)
        }
        Outcome::Refuted(proof) => {
            check_negative(&r, &table, &proof)?;
            ("false", proof, None)
        }
        Outcome::Query(t) => ("not concluded", Value::Null, Some(t)),
    };
    Ok(json!({"verdict":verdict,"threshold":r.threshold,"certificate":proof,"next":query}))
}
