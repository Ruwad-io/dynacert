//! Independent, optional price exclusion by signed counting on the target.
//! For every S, count normalized words avoiding S, with one wait of cost 1.
//! Alternating over S leaves exactly the words covering every tested position.
//! A positive count is inconclusive if we tested a subset or rounded costs.
use super::{fields, label, Catalog, Rules};
use rug::Integer;
use serde_json::{json, Value};

fn fits(rules: &Rules, n: usize, budget: usize) -> bool {
    n > 0
        && n <= rules.count_bits
        && budget <= rules.count_budget
        && (1usize << n) * (n + budget + 1) * (budget + 1) <= rules.count_work
}

pub(super) fn propose(cat: &Catalog, rules: &Rules, upper: u64) -> Option<Value> {
    let unit = cat.costs.iter().fold(Integer::new(), |g, &c| g.gcd(&Integer::from(c))).to_u64()?;
    if upper == 0 || unit == 0 {
        return None;
    }
    let b = usize::try_from(upper / unit - 1).ok()?;
    let positions: Vec<_> = (0..cat.target.len())
        .filter(|&i| cat.target[i] == b'1' && cat.masks.iter().zip(&cat.costs).all(|(m, &c)| c > 0 || m[i] == b'0'))
        .collect();
    fits(rules, positions.len(), b).then(|| json!({"positions":positions,"unit":unit,"budget":b}))
}

fn zeta(rows: &mut [u32], n: usize) {
    // At every step the summands count disjoint classes of columns.
    // The total never exceeds the catalogue size.
    for i in 0..n {
        let half = 1 << i;
        for block in rows.chunks_exact_mut(half * 2) {
            let (lo, hi) = block.split_at_mut(half);
            for (dst, src) in hi.iter_mut().zip(lo) {
                *dst += *src;
            }
        }
    }
}

fn words(table: &[Vec<u32>], n: usize, b: usize) -> Integer {
    let mut w = vec![Integer::new(); b + 1];
    let mut sum = Integer::new();
    for available in 0usize..(1 << n) {
        // The omitted set S is the complement of available in the tested rows.
        w[0] = 1.into();
        for s in 1..=b {
            let mut next = w[s - 1].clone();
            for cost in 1..=s {
                let copies = table[cost][available];
                if copies > 0 {
                    next += &w[s - cost] * copies;
                }
            }
            w[s] = next;
        }
        if (n - available.count_ones() as usize) % 2 == 0 {
            sum += &w[b];
        } else {
            sum -= &w[b];
        }
    }
    sum
}

pub(super) fn check(cat: &Catalog, rules: &Rules, v: &Value) -> Result<(u64, Value), String> {
    fields(v, &["positions", "unit", "budget"])?;
    let test = v["positions"].as_array().ok_or("expected test positions")?;
    let n = test.len();
    let unit = label(&v["unit"])?;
    let b = usize::try_from(label(&v["budget"])?).map_err(|_| "invalid count budget")?;
    if unit == 0 || unit > rules.price || !fits(rules, n, b) {
        return Err("invalid or oversized signed count".into());
    }
    let mut pos = Vec::new();
    for x in test {
        let i = usize::try_from(label(x)?).map_err(|_| "invalid position")?;
        if cat.target.get(i) != Some(&b'1') || pos.contains(&i) {
            return Err("invalid or repeated count position".into());
        }
        pos.push(i);
    }
    let mut table = vec![vec![0u32; 1 << n]; b + 1];
    for (m, &c) in cat.masks.iter().zip(&cat.costs) {
        let cost = (c / unit) as usize;
        if cost > b {
            continue;
        }
        let mut bits = 0usize;
        for (i, &a) in pos.iter().enumerate() {
            if m[a] == b'1' {
                bits |= 1 << i;
            }
        }
        if cost == 0 {
            if bits != 0 {
                return Err("a zero-unit letter serves a tested position".into());
            }
        } else {
            table[cost][bits] += 1;
        }
    }
    for numbers in table.iter_mut().skip(1) {
        zeta(numbers, n);
    }
    let result = words(&table, n, b);
    if result < 0 {
        return Err("negative word count".into());
    }
    let proved = if result == 0 { unit * (b as u64 + 1) } else { 0 };
    Ok((proved, json!({"words":result.to_string(),"subsets":1usize<<n,"price_lower":proved})))
}
