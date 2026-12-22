//! Exact probability rows shared by the switched mixer and the policy library.
use super::binary::tuple;
use crate::api::q;
use rug::Rational as Q;
use serde_json::Value;

// Common cap for an untrusted coefficient in a transition table.
const INPUT_BYTES: usize = 64;
pub(super) type Row = Vec<Q>;
pub(super) type Matrix = Vec<Row>;
pub(super) fn scalar(v: &Value) -> Result<Q, String> {
    scalar_limit(v, INPUT_BYTES)
}
fn scalar_limit(v: &Value, bytes: usize) -> Result<Q, String> {
    if v.as_str().is_some_and(|s| s.len() > bytes) {
        return Err("coefficient too long".into());
    }
    let a = q(v)?;
    if a < 0 {
        return Err("nonnegative data required".into());
    }
    Ok(a)
}
pub(super) fn row(v: &Value, n: usize) -> Result<Row, String> {
    tuple(v, n)?.iter().map(scalar).collect()
}
pub(super) fn distribution(v: &Value, n: usize) -> Result<Row, String> {
    distribution_limit(v, n, INPUT_BYTES)
}
pub(super) fn distribution_limit(v: &Value, n: usize, bytes: usize) -> Result<Row, String> {
    let p = tuple(v, n)?.iter().map(|x| scalar_limit(x, bytes)).collect::<Result<Row, _>>()?;
    if p.iter().fold(Q::new(), |s, x| s + x) != 1 {
        return Err("expected probability row".into());
    }
    Ok(p)
}
pub(super) fn dot(p: &[Q], z: &[Q]) -> Q {
    p.iter().zip(z).fold(Q::new(), |s, (a, b)| s + a.clone() * b)
}

// For internal, rectangular nonempty matrices with checked dimensions.
// The accumulation is exact even for a sparse input of very small probabilities.
pub(super) fn multiply(x: &Matrix, y: &Matrix) -> Matrix {
    debug_assert!(!y.is_empty() && x.iter().all(|r| r.len() == y.len()));
    let n = y[0].len();
    x.iter()
        .map(|r| (0..n).map(|i| r.iter().zip(y).fold(Q::new(), |s, (a, b)| s + Q::from(a * &b[i]))).collect())
        .collect()
}
