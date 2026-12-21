//! Shared binary input checks and a deterministic automaton with unsigned state labels.
use rug::Integer;
use serde_json::Value;

pub(super) fn natural(v: &Value) -> Result<Integer, String> {
    if let Some(n) = v.as_u64() {
        return Ok(n.into());
    }
    if let Some(s) = v.as_str() {
        if !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit()) {
            return s.parse().map_err(|_| "invalid decimal integer".into());
        }
    }
    Err("expected a nonnegative decimal integer".into())
}

pub(super) struct Automaton {
    pub(super) initial: usize,
    pub(super) next: Vec<[usize; 2]>,
    pub(super) labels: Vec<u64>,
}

pub(super) fn fields(v: &Value, allowed: &[&str]) -> Result<(), String> {
    let m = v.as_object().ok_or("expected an object")?;
    if m.keys().any(|k| !allowed.contains(&k.as_str())) {
        return Err("unexpected field".into());
    }
    Ok(())
}

pub(super) fn label(v: &Value) -> Result<u64, String> {
    v.as_u64().ok_or("expected an unsigned label".into())
}

pub(super) fn index(v: &Value, bound: usize) -> Result<usize, String> {
    v.as_u64()
        .and_then(|x| usize::try_from(x).ok())
        .filter(|&x| x < bound)
        .ok_or("invalid binary automaton index".into())
}

pub(super) fn tuple(v: &Value, n: usize) -> Result<&[Value], String> {
    v.as_array().filter(|a| a.len() == n).map(Vec::as_slice).ok_or("wrong tuple length".into())
}

pub(super) fn signs(v: &Value) -> Result<Vec<Vec<u8>>, String> {
    let rows = v.as_array().filter(|v| !v.is_empty()).ok_or("expected nonempty sign table")?;
    let mut dense: Vec<Vec<u8>> = Vec::with_capacity(rows.len());
    for row in rows {
        let line = row.as_str().ok_or("expected a sign string")?.as_bytes();
        if line.is_empty()
            || line.iter().any(|b| !matches!(b, b'+' | b'-'))
            || dense.first().is_some_and(|r| r.len() != line.len())
        {
            return Err("expected a rectangular table with entries + or -".into());
        }
        dense.push(line.to_vec());
    }
    Ok(dense)
}

impl Automaton {
    pub(super) fn read(v: &Value) -> Result<Self, String> {
        fields(v, &["initial", "next", "labels"])?;
        let labels = v["labels"]
            .as_array()
            .ok_or("expected automaton labels")?
            .iter()
            .map(label)
            .collect::<Result<Vec<_>, _>>()?;
        let n = labels.len();
        let initial = index(&v["initial"], n)?;
        let mut next = Vec::new();
        for pair in tuple(&v["next"], n)? {
            let pair = tuple(pair, 2)?;
            next.push([index(&pair[0], n)?, index(&pair[1], n)?]);
        }
        Ok(Self { initial, next, labels })
    }
}
