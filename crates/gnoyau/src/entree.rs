//! Lecture JSON commune aux binaires (gtranche, ggraphe). Coefficients rationnels : chaînes "p/q" ou entiers.
use crate::graphe::Affine;
use crate::tranche::Tranche;
use rug::Rational;
use serde_json::Value;

pub fn q(v: &Value) -> Result<Rational, String> {
    match v {
        Value::String(s) => s.parse::<Rational>().map_err(|_| format!("rationnel illisible : {s}")),
        Value::Number(n) => n.as_i64().map(Rational::from).ok_or_else(|| format!("entier attendu : {n}")),
        _ => Err("coefficient : chaîne p/q ou entier".into()),
    }
}

fn liste(v: &Value) -> Result<&Vec<Value>, String> {
    v.as_array().ok_or_else(|| "liste attendue".to_string())
}

fn pt(v: &Value) -> Result<Vec<Rational>, String> {
    liste(v)?.iter().map(q).collect()
}

pub type Champ = Vec<Vec<(Vec<usize>, Rational)>>;

pub fn champ(d: &Value, n: usize) -> Result<Champ, String> {
    let ch = if d.get("champ").is_some() { &d["champ"] } else { &d["termes"] };
    let c: Champ = liste(ch)?
        .iter()
        .map(|c| {
            liste(c)?
                .iter()
                .map(|mc| {
                    let e = liste(&mc[0])?
                        .iter()
                        .map(|e| e.as_u64().map(|x| x as usize).ok_or("exposant"))
                        .collect::<Result<Vec<_>, _>>()?;
                    Ok((e, q(&mc[1])?))
                })
                .collect::<Result<Vec<_>, String>>()
        })
        .collect::<Result<_, _>>()?;
    if c.len() != n || c.iter().flatten().any(|(e, _)| e.len() != n) {
        return Err("champ : dimensions".into());
    }
    Ok(c)
}

pub fn tranche(t: &Value, n: usize, ch: &Champ) -> Result<Tranche, String> {
    let tr = Tranche {
        n,
        champ: ch.clone(),
        gamma: liste(&t["gamma"])?.iter().map(pt).collect::<Result<_, _>>()?,
        e: liste(&t["E"])?
            .iter()
            .map(|r| liste(r)?.iter().map(pt).collect::<Result<Vec<_>, _>>())
            .collect::<Result<_, _>>()?,
        a: liste(&t["a"])?.iter().map(pt).collect::<Result<_, _>>()?,
        c_min: match t.get("c_min") {
            Some(v) => Some(q(v)?),
            None => None,
        },
    };
    if tr.gamma.len() != n || tr.e.len() != n || tr.e.iter().any(|r| r.len() != n - 1) || tr.a.len() != n - 1 {
        return Err("tranche : dimensions".into());
    }
    Ok(tr)
}

pub fn affine(g: &Value, n: usize) -> Result<Affine, String> {
    if g.is_null() {
        return Ok(Affine::identite(n));
    }
    let m: Vec<Vec<Rational>> = liste(&g["M"])?.iter().map(pt).collect::<Result<_, _>>()?;
    let b = pt(&g["b"])?;
    if m.len() != n || m.iter().any(|r| r.len() != n) || b.len() != n {
        return Err("symétrie : dimensions".into());
    }
    Ok(Affine { m, b })
}

/// Graphe de tubes au format de ggraphe.
pub fn graphe(d: &Value) -> Result<crate::graphe::Graphe, String> {
    let n = d["n"].as_u64().ok_or("n")? as usize;
    let ch = champ(d, n)?;
    let sommets = d["sommets"]
        .as_array()
        .ok_or("sommets")?
        .iter()
        .map(|s| {
            s["tranches"]
                .as_array()
                .ok_or("tranches")?
                .iter()
                .map(|t| tranche(t, n, &ch))
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<Vec<_>, String>>()?;
    if sommets.iter().any(|s| s.is_empty()) {
        return Err("sommet sans tranche".into());
    }
    let ns = sommets.len();
    let aretes = d["aretes"]
        .as_array()
        .ok_or("aretes")?
        .iter()
        .map(|a| {
            let (v, w) = (a["de"].as_u64().ok_or("de")? as usize, a["vers"].as_u64().ok_or("vers")? as usize);
            if v >= ns || w >= ns {
                return Err("arête : sommet inconnu".to_string());
            }
            Ok((v, w, affine(&a["g"], n)?))
        })
        .collect::<Result<Vec<_>, String>>()?;
    Ok(crate::graphe::Graphe { sommets, aretes })
}
