//! External data for the non-regression tests (research repository, outside this repository).
//! `DYNACERT_DATA` gives the root folder. Unset: the test is skipped (CI). Set: a missing file makes
//! the test fail; it never passes vacuously.
#![allow(dead_code)]
use std::path::PathBuf;

pub fn data_root(relative: &str) -> Option<PathBuf> {
    match std::env::var_os("DYNACERT_DATA") {
        None => {
            eprintln!("DYNACERT_DATA unset: test on \"{relative}\" skipped");
            None
        }
        Some(root) => {
            let p = PathBuf::from(root).join(relative);
            assert!(p.exists(), "external data not found: {}", p.display());
            Some(p)
        }
    }
}

/// Rewrite an English input with the old French names (inverse of `dynacert::legacy`).
pub fn frenchify(v: &serde_json::Value) -> serde_json::Value {
    use dynacert::legacy::{KEY_ALIASES, VALUE_ALIASES};
    use serde_json::Value;
    let old_key = |k: &str| KEY_ALIASES.iter().find(|(_, new)| *new == k).map_or(k, |(old, _)| *old).to_string();
    match v {
        Value::Object(o) => Value::Object(
            o.iter()
                .map(|(k, x)| {
                    let x2 = match x {
                        Value::String(s) => Value::String(
                            VALUE_ALIASES
                                .iter()
                                .find(|(key, _, new)| *key == k && *new == s)
                                .map_or(s.as_str(), |(_, old, _)| *old)
                                .to_string(),
                        ),
                        _ => frenchify(x),
                    };
                    (old_key(k), x2)
                })
                .collect(),
        ),
        Value::Array(a) => Value::Array(a.iter().map(frenchify).collect()),
        _ => v.clone(),
    }
}

fn without_timings(v: &serde_json::Value) -> serde_json::Value {
    use serde_json::Value;
    match v {
        Value::Object(o) => Value::Object(
            o.iter()
                .filter(|(k, _)| !matches!(k.as_str(), "t" | "seconds" | "series_seconds"))
                .map(|(k, x)| (k.clone(), without_timings(x)))
                .collect(),
        ),
        Value::Array(a) => Value::Array(a.iter().map(without_timings).collect()),
        _ => v.clone(),
    }
}

/// `api::call`, also run with the old French command name and input: both must give the same result.
pub fn call(name: &str, d: &serde_json::Value) -> Result<serde_json::Value, String> {
    let new = dynacert::api::call(name, d);
    let old_name = dynacert::legacy::COMMAND_ALIASES.iter().find(|(_, n)| *n == name).map_or(name, |(o, _)| *o);
    let old = dynacert::api::call(old_name, &frenchify(d));
    match (&new, &old) {
        (Ok(a), Ok(b)) => assert_eq!(without_timings(a), without_timings(b), "old French input differs: {name}"),
        (Err(_), Err(_)) => {}
        _ => panic!("old French input: different acceptance for {name}: {new:?} vs {old:?}"),
    }
    new
}
