//! Sharp entropy given an exact event frequency, via constant row weights.
//! This is a sufficient certificate. General Perron weights may be needed.
use super::{label, mme, Graphs, Rules, Work};
use rug::Rational;
use serde_json::{json, Value};
use std::collections::BTreeSet;

fn counts(row: &[(usize, usize, u64)], event: &BTreeSet<u64>) -> [usize; 2] {
    let n = row.iter().filter(|e| event.contains(&e.2)).count();
    [row.len() - n, n]
}

pub(super) fn decide(g: &Graphs<'_>, d: &Value, rules: &Rules, work: &mut Work) -> Result<Value, String> {
    let events = d["event"].as_array().filter(|a| a.len() <= rules.edges).ok_or("event label array expected")?;
    let event = events.iter().map(label).collect::<Result<BTreeSet<_>, _>>()?;
    if g.relation.keys().any(|(x, y)| event.contains(x) != event.contains(y)) {
        return Err("relation does not certify observability of event".into());
    }
    let fraction = d["frequency"].as_array().filter(|a| a.len() == 2).ok_or("frequency pair expected")?;
    let (n, m) = (label(&fraction[0])?, label(&fraction[1])?);
    if m == 0 || n > m {
        return Err("invalid frequency".into());
    }
    let weights = [m - n, n];

    // At the endpoints an invariant lift lives entirely on the retained alphabet.
    // Rebuilding the selector here is essential even on a mixing source.
    let mut out = g.out.clone();
    for row in &mut out {
        row.retain(|e| weights[usize::from(event.contains(&e.2))] > 0);
    }
    let reduced = Graphs { out: &out, ..*g };
    let mme::Presentation { sources, covers } = mme::present(&reduced, rules, work)?;
    let rows: Vec<Vec<_>> = covers.iter().map(|c| c.iter().map(|r| counts(r, &event)).collect()).collect();
    for (i, candidate) in rows.iter().enumerate() {
        let k = candidate[0];
        if candidate.iter().any(|&r| r != k) || (0..2).any(|j| weights[j] > 0 && k[j] == 0) {
            continue;
        }
        let q = [0, 1].map(|j| Rational::from((weights[j], m)) / k[j].max(1));
        work.spend(rows.iter().map(Vec::len).sum())?;
        // KL against a subprobability gives the same upper bound on every
        // cover. On the chosen one these rows sum to one and have event
        // probability n/m at every vertex, so the stationary law attains it.
        if rows.iter().flatten().any(|r| Rational::from(&q[0] * r[0]) + Rational::from(&q[1] * r[1]) > 1) {
            continue;
        }
        let certificate = json!({"source_components":sources,"covers":covers,
            "attaining_cover":i,"row_multiplicities":k,"frequency":[n,m],
            "event":event,"probability_per_edge":[q[0].to_string(),q[1].to_string()]});
        match d["task"].as_str() {
            Some("search") => (),
            Some("verify") if d["certificate"] == certificate => (),
            Some("verify") => return Err("frequency witness differs from reconstruction".into()),
            _ => return Err("task must be search or verify".into()),
        }
        // Display H as a sum of rational multiples of natural logarithms.
        let terms: Vec<_> = (0..2)
            .filter(|&j| weights[j] > 0)
            .map(|j| {
                json!({"weight":Rational::from((weights[j],m)).to_string(),
                "log_argument":q[j].clone().recip().to_string()})
            })
            .collect();
        return Ok(json!({"scope":"max_entropy_at_frequency_given_sofic_equivalence",
            "verdict":"proved","entropy_terms":terms,"certificate":certificate}));
    }
    Err("no constant row certificate for this frequency".into())
}
