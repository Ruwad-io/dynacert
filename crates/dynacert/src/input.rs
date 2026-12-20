//! JSON parsing shared by the binaries (dynacert-slice, dynacert-graph). Rational coefficients: strings "p/q" or integers.
use crate::graph::Affine;
use crate::slice::Slice;
use rug::Rational;
use serde_json::Value;

pub fn q(v: &Value) -> Result<Rational, String> {
    match v {
        Value::String(s) => s.parse::<Rational>().map_err(|_| format!("unreadable rational: {s}")),
        Value::Number(n) => n.as_i64().map(Rational::from).ok_or_else(|| format!("integer expected: {n}")),
        _ => Err("coefficient: string p/q or integer".into()),
    }
}

fn list(v: &Value) -> Result<&Vec<Value>, String> {
    v.as_array().ok_or_else(|| "list expected".to_string())
}

fn pt(v: &Value) -> Result<Vec<Rational>, String> {
    list(v)?.iter().map(q).collect()
}

pub type Field = Vec<Vec<(Vec<usize>, Rational)>>;

pub fn field(d: &Value, n: usize) -> Result<Field, String> {
    let ch = if d.get("field").is_some() { &d["field"] } else { &d["terms"] };
    let c: Field = list(ch)?
        .iter()
        .map(|c| {
            list(c)?
                .iter()
                .map(|mc| {
                    let e = list(&mc[0])?
                        .iter()
                        .map(|e| e.as_u64().map(|x| x as usize).ok_or("exponent"))
                        .collect::<Result<Vec<_>, _>>()?;
                    Ok((e, q(&mc[1])?))
                })
                .collect::<Result<Vec<_>, String>>()
        })
        .collect::<Result<_, _>>()?;
    if c.len() != n || c.iter().flatten().any(|(e, _)| e.len() != n) {
        return Err("field: dimensions".into());
    }
    Ok(c)
}

pub fn slice(t: &Value, n: usize, ch: &Field) -> Result<Slice, String> {
    let tr = Slice {
        n,
        field: ch.clone(),
        gamma: list(&t["gamma"])?.iter().map(pt).collect::<Result<_, _>>()?,
        e: list(&t["E"])?
            .iter()
            .map(|r| list(r)?.iter().map(pt).collect::<Result<Vec<_>, _>>())
            .collect::<Result<_, _>>()?,
        a: list(&t["a"])?.iter().map(pt).collect::<Result<_, _>>()?,
        c_min: match t.get("c_min") {
            Some(v) => Some(q(v)?),
            None => None,
        },
    };
    if tr.gamma.len() != n || tr.e.len() != n || tr.e.iter().any(|r| r.len() != n - 1) || tr.a.len() != n - 1 {
        return Err("slice: dimensions".into());
    }
    Ok(tr)
}

pub fn affine(g: &Value, n: usize) -> Result<Affine, String> {
    if g.is_null() {
        return Ok(Affine::identity(n));
    }
    let m: Vec<Vec<Rational>> = list(&g["M"])?.iter().map(pt).collect::<Result<_, _>>()?;
    let b = pt(&g["b"])?;
    if m.len() != n || m.iter().any(|r| r.len() != n) || b.len() != n {
        return Err("symmetry: dimensions".into());
    }
    Ok(Affine { m, b })
}

/// Tube graph in the dynacert-graph format.
pub fn graph(d: &Value) -> Result<crate::graph::Graph, String> {
    let n = d["n"].as_u64().ok_or("n")? as usize;
    let ch = field(d, n)?;
    let vertices = d["vertices"]
        .as_array()
        .ok_or("vertices")?
        .iter()
        .map(|s| {
            s["slices"].as_array().ok_or("slices")?.iter().map(|t| slice(t, n, &ch)).collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<Vec<_>, String>>()?;
    if vertices.iter().any(|s| s.is_empty()) {
        return Err("vertex without slices".into());
    }
    let ns = vertices.len();
    let edges = d["edges"]
        .as_array()
        .ok_or("edges")?
        .iter()
        .map(|a| {
            let (v, w) = (a["from"].as_u64().ok_or("from")? as usize, a["to"].as_u64().ok_or("to")? as usize);
            if v >= ns || w >= ns {
                return Err("edge: unknown vertex".to_string());
            }
            Ok((v, w, affine(&a["g"], n)?))
        })
        .collect::<Result<Vec<_>, String>>()?;
    Ok(crate::graph::Graph { vertices, edges })
}
