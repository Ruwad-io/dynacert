//! Contact in the time change a(theta) omega. Represent omega in a
//! specified Q-independent basis. Work only with finite real Fourier sums.
//! Sparse Laurent division cancels a forced conjugate pair at each step.
use crate::api::q;
use crate::focal::{Field, QI};
use crate::witness::independent_rows;
use rug::Rational as R;
use serde_json::{json, Value};
use std::collections::BTreeMap;
type Mode = Vec<i64>;
type Sum = BTreeMap<Mode, QI>;
type Matrix = Vec<Vec<R>>;

fn opposite(k: &[i64]) -> Mode {
    k.iter().map(|x| -x).collect()
}
fn degree(k: &[i64]) -> u128 {
    k.iter().map(|x| u128::from(x.unsigned_abs())).sum()
}
fn add(f: &mut Sum, k: Mode, c: QI) {
    let v = f.remove(&k).unwrap_or_else(QI::zero) + c;
    if !v.is_zero() {
        f.insert(k, v);
    }
}
fn parse(input: &Value, n: usize) -> Result<Sum, String> {
    let mut f = Sum::new();
    for row in input.as_array().ok_or("Fourier list required")? {
        if row.as_array().map(Vec::len) != Some(3) || row[0].as_array().map(Vec::len) != Some(n) {
            return Err("expected [frequency,real,imaginary]".into());
        }
        let k = row[0]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_i64().filter(|x| *x != i64::MIN).ok_or("invalid Fourier frequency"))
            .collect::<Result<Vec<_>, _>>()?;
        add(&mut f, k, QI { re: q(&row[1])?, im: q(&row[2])? });
    }
    for (k, c) in &f {
        if !f.get(&opposite(k)).is_some_and(|b| (b.clone() - c.conj()).is_zero()) {
            return Err("real Fourier sum with both conjugate modes required".into());
        }
    }
    Ok(f)
}
fn report(f: &Sum) -> Value {
    Value::Array(f.iter().map(|(k, c)| json!([k, c.re.to_string(), c.im.to_string()])).collect())
}
fn image(k: &[i64], omega: &Matrix) -> Vec<R> {
    (0..omega[0].len()).map(|j| k.iter().zip(omega).map(|(&i, w)| w[j].clone() * i).sum()).collect()
}
fn rank(m: &Matrix) -> usize {
    independent_rows(m, &vec![R::new(); m.len()]).unwrap().0.len()
}
fn shift(r: &mut Sum, a: &Sum, k: &[i64], c: &QI) -> Result<(), String> {
    for (j, b) in a {
        let mode = k
            .iter()
            .zip(j)
            .map(|(x, y)| x.checked_add(*y).filter(|v| *v != i64::MIN).ok_or("frequency overflow"))
            .collect::<Result<Vec<_>, _>>()?;
        add(r, mode, b.clone() * c.clone());
    }
    Ok(())
}
pub(crate) fn call(input: &Value) -> Result<Value, String> {
    let omega = input["omega"]
        .as_array()
        .ok_or("frequency coordinates expected")?
        .iter()
        .map(|v| v.as_array().ok_or("row expected".to_string())?.iter().map(q).collect::<Result<Vec<_>, _>>())
        .collect::<Result<Matrix, _>>()?;
    let n = omega.len();
    if n == 0 || omega[0].is_empty() || omega.iter().any(|r| r.len() != omega[0].len()) {
        return Err("nonempty rectangular omega required".into());
    }
    let zero = vec![0; n];
    let a = parse(&input["speed"], n)?;
    let psi = parse(&input["observable"], n)?;
    let mut lower = a.get(&zero).ok_or("missing speed mean")?.re.clone();
    for (_, v) in a.iter().filter(|(k, _)| **k != zero) {
        lower -= v.re.clone().abs() + v.im.clone().abs();
    }
    if lower <= 0 {
        return Err("positive speed not established by Fourier norm".into());
    }
    let (top, lead) = a.last_key_value().unwrap();
    let inv = lead.inv().unwrap();
    let active: Vec<_> = a.keys().chain(psi.keys()).filter(|k| **k > zero).collect();
    let dim = rank(&active.iter().map(|k| k.iter().map(|i| R::from(*i)).collect()).collect());
    let flow_dim = rank(&active.iter().map(|k| image(k, &omega)).collect());
    let nonresonant = dim == flow_dim;
    let bound = psi.keys().map(|k| degree(k)).max().unwrap_or_default();
    let allowed = |k: &[i64]| image(k, &omega).iter().any(|z| *z != 0);
    let supplied = input.get("witness").is_some();
    let mut h = if supplied { parse(&input["witness"], n)? } else { Sum::new() };
    let mut r = psi;
    for (k, c) in &h {
        if !allowed(k) || degree(k) > bound {
            return Err("resonant or oversized witness mode".into());
        }
        shift(&mut r, &a, k, c)?;
    }
    let mut last = None;
    let obstruction = loop {
        let Some((j, b)) = r.last_key_value() else {
            break None;
        };
        if *j == zero {
            break None;
        }
        // If r + a u is constant, the top mode of the remaining u
        // is forced. All nonconstant real sums have positive lex top.
        let k = j
            .iter()
            .zip(top)
            .map(|(x, y)| x.checked_sub(*y).filter(|v| *v != i64::MIN).ok_or("frequency overflow"))
            .collect::<Result<Mode, _>>()?;
        let reason = if k <= zero {
            Some("nonpositive_leader")
        } else if degree(&k) > bound {
            Some("degree")
        } else if !allowed(&k) {
            Some("resonance")
        } else {
            None
        };
        if let Some(reason) = reason {
            break Some(json!({"forced":k,"reason":reason}));
        }
        if supplied {
            return Err("witness leaves an undecided remainder".into());
        }
        if last.as_ref().is_some_and(|v| k >= *v) {
            return Err("nondecreasing leader".into());
        }
        let c = -b.clone() * inv.clone();
        let other = opposite(&k);
        shift(&mut r, &a, &k, &c)?;
        shift(&mut r, &a, &other, &c.conj())?;
        add(&mut h, other, c.conj());
        add(&mut h, k.clone(), c);
        last = Some(k);
    };
    let identity = obstruction.is_none();
    let status = if identity {
        "contact"
    } else if nonresonant {
        "limit_only"
    } else {
        "no_constant_residual"
    };
    Ok(json!({"status":status,"constant_residual":identity,"active_rank":dim,"flow_rank":flow_dim,
        "speed_lower":lower.to_string(),"witness":report(&h),"remainder":report(&r),"obstruction":obstruction,
        "value":identity.then(||r.get(&zero).map_or_else(||"0".to_string(),|v| v.re.to_string())),
        "degree":identity.then(||h.keys().map(|k|degree(k)).max().unwrap_or_default().to_string())}))
}
