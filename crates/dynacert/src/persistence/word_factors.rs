//! Distinct factors of a binary word and a lower bound for binary straight-line
//! grammars. A rule is one letter or the concatenation of two earlier rules.
//! The question is whether every grammar producing the word needs strictly
//! more than max_rules definitions, including its letter definitions.
//!
//! The factor deficit is one component of an information rank. It measures
//! neither the best possible compression nor the cost of deciding a language.
use serde_json::{json, Value};
use std::collections::HashSet;

struct Rules {
    log_length: usize,
    window: usize,
    allowance: usize,
}

impl Rules {
    fn standard(n: usize) -> Self {
        // n >= 2. Both ceilings are computed without floating point.
        let l = (n - 1).ilog2() as usize + 1;
        let r = l.isqrt();
        let r = r + usize::from(r * r < l);
        Self { log_length: l, window: l + r, allowance: n.div_ceil(r) }
    }
}

enum Rule {
    Letter(u8),
    Join(usize, usize),
}

fn index(v: &Value) -> Result<usize, String> {
    v.as_u64().and_then(|n| usize::try_from(n).ok()).ok_or_else(|| "expected a nonnegative machine integer".into())
}

/// Check the exact expansion of the last rule without building any intermediate
/// word. Even an exponentially oversized expansion is stopped at the first
/// mismatch or at the first excess letter. The stack is bounded by the DAG depth.
fn check_grammar(grammar: &Value, word: &[u8], budget: usize) -> Result<usize, String> {
    let rows = grammar.as_array().filter(|v| !v.is_empty()).ok_or("expected a nonempty grammar")?;
    if rows.len() > budget {
        return Err("counterexample exceeds max_rules".into());
    }
    let mut rules = Vec::with_capacity(rows.len());
    for (i, row) in rows.iter().enumerate() {
        match row {
            Value::String(s) if s == "0" || s == "1" => rules.push(Rule::Letter(s.as_bytes()[0])),
            Value::Array(pair) if pair.len() == 2 => {
                let (l, r) = (index(&pair[0])?, index(&pair[1])?);
                if l >= i || r >= i {
                    return Err("concatenation must use earlier zero-based rule indices".into());
                }
                rules.push(Rule::Join(l, r));
            }
            _ => return Err("expected a letter or a pair of earlier rule indices".into()),
        }
    }
    let mut stack = vec![rules.len() - 1];
    let mut pos = 0;
    while let Some(i) = stack.pop() {
        match rules[i] {
            Rule::Letter(b) => {
                if word.get(pos) != Some(&b) {
                    return Err("grammar does not produce the given word".into());
                }
                pos += 1;
            }
            Rule::Join(l, r) => {
                stack.push(r);
                stack.push(l);
            }
        }
    }
    if pos != word.len() {
        return Err("grammar ends before the given word".into());
    }
    Ok(rules.len())
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let fields = d.as_object().ok_or("expected a word and a grammar budget")?;
    if fields.keys().any(|key| !matches!(key.as_str(), "word" | "max_rules" | "grammar")) {
        return Err("unexpected field for word_factors".into());
    }
    let word = d["word"].as_str().ok_or("expected a binary word")?.as_bytes();
    if word.len() < 2 || !word.iter().all(|b| matches!(b, b'0' | b'1')) {
        return Err("expected a binary word of length at least two".into());
    }
    let max_rules = index(&d["max_rules"])?;
    let counterexample = d.get("grammar").map(|g| check_grammar(g, word, max_rules)).transpose()?;
    let n = word.len();
    let rules = Rules::standard(n);
    // HashSet compares the actual slices, even when two hashes coincide.
    let factors = word.windows(rules.window).collect::<HashSet<_>>().len();
    let letters = 1 + usize::from(word.iter().any(|&b| b != word[0]));
    // Every new factor must cross a join, which creates at most k-1 distinct
    // windows. Also, each join at most doubles the longest word so far.
    let joins = rules.log_length.max(factors.div_ceil(rules.window - 1));
    let lower = letters + joins;
    let verdict = match (lower > max_rules, counterexample) {
        (true, Some(_)) => return Err("inconsistent factor bound and grammar".into()),
        (true, None) => "proved",
        (false, Some(_)) => "false",
        (false, None) => "not concluded",
    };
    Ok(json!({
        "verdict": verdict,
        "length": n,
        "window": rules.window,
        "distinct_factors": factors,
        "allowance": rules.allowance,
        "factor_deficit": (n - rules.allowance).saturating_sub(factors),
        "grammar_lower_bound": lower,
        "counterexample_rules": counterexample,
    }))
}
