//! Exact focal values in Q[λ], ideal cofactor certificates, and the finite certificate CA-BN
//! ("the centre variety of the family is V(V_1, …, V_N), and V_k ∈ rad(V_1, …, V_N) for every k").
//!
//! Focal values. Field ẋ = −y + Σ_{j≥2} P_j, ẏ = x + Σ_{j≥2} Q_j (homogeneous parts in (x, y), coefficients in
//! Q[λ]; the linear part must be exactly (−y, x)). One looks for F = x² + y² + Σ_{d≥3} F_d with
//!   X(F) = Σ_{k≥1} V_k (x² + y²)^{k+1}.
//! Degree d: L_0 F_d = V·[d even] (x² + y²)^{d/2} − S_d, L_0 = −y ∂_x + x ∂_y, S_d = Σ_{j=2}^{d−1} X_j(F_{d−j+1}).
//! The circle average ⟨·⟩ vanishes on the range of L_0 and ⟨(x² + y²)^{d/2}⟩ = 1, so V = ⟨S_d⟩ for d even;
//! then L_0 F_d = V r^d − S_d is solved exactly (rational elimination, right-hand sides in Q[λ]; for d even the
//! kernel r^d is fixed by setting the free unknown to 0). The V_k are those of `focal.rs` up to positive factors and
//! up to adding combinations of the previous ones, which changes no ideal (V_1, …, V_N).
//! ⟨x^a y^b⟩ = (a − 1)!! (b − 1)!! / (a + b)!! for a, b even, 0 otherwise.
use super::centre::{darboux, reversible, FieldData};
use super::{display, names_json, poly_json, Rules, SPoly};
use rug::Rational;
use serde_json::{json, Value};
use std::cmp::Ordering;

fn dfact(n: i64) -> rug::Integer {
    let mut r = rug::Integer::from(1);
    let mut k = n;
    while k > 1 {
        r *= k;
        k -= 2;
    }
    r
}

fn circle_avg(a: u32, b: u32) -> Rational {
    if a % 2 == 1 || b % 2 == 1 {
        return Rational::new();
    }
    Rational::from((dfact(a as i64 - 1) * dfact(b as i64 - 1), dfact((a + b) as i64)))
}

/// Homogeneous part of degree d in (x, y) (variables 0, 1).
fn homogeneous(p: &SPoly, d: u32) -> SPoly {
    SPoly { nv: p.nv, t: p.t.iter().filter(|(e, _)| e[0] + e[1] == d).map(|(e, c)| (e.clone(), c.clone())).collect() }
}

/// Coefficient vector of a homogeneous polynomial of degree d: index i ↦ coefficient (in Q[λ]) of x^{d−i} y^i.
fn to_vec(p: &SPoly, d: u32) -> Vec<SPoly> {
    let mut v = vec![SPoly::zero(p.nv); d as usize + 1];
    for (e, c) in &p.t {
        let mut f = e.clone();
        let i = f[1];
        f[0] = 0;
        f[1] = 0;
        v[i as usize] = v[i as usize].add(&SPoly { nv: p.nv, t: [(f, c.clone())].into_iter().collect() });
    }
    v
}

fn from_vec(v: &[SPoly], d: u32, nv: usize) -> SPoly {
    let mut r = SPoly::zero(nv);
    for (i, c) in v.iter().enumerate() {
        let mut m = vec![0; nv];
        m[0] = d - i as u32;
        m[1] = i as u32;
        r = r.add(&c.mul(&SPoly { nv, t: [(m, Rational::from(1))].into_iter().collect() }));
    }
    r
}

/// Solve M c = b, M rational (n × n, possibly singular), b with entries in Q[λ]; free unknowns set to 0.
/// Returns None if the system is inconsistent.
fn solve(mut m: Vec<Vec<Rational>>, mut b: Vec<SPoly>) -> Option<Vec<SPoly>> {
    let n = m.len();
    let nv = b[0].nv;
    let mut piv_col = vec![usize::MAX; n];
    let mut row = 0;
    for col in 0..n {
        let Some(p) = (row..n).find(|&r| m[r][col].cmp0() != Ordering::Equal) else { continue };
        m.swap(row, p);
        b.swap(row, p);
        let inv = Rational::from(1) / m[row][col].clone();
        for c in 0..n {
            m[row][c] *= &inv;
        }
        b[row] = b[row].scale(&inv);
        for r in 0..n {
            if r != row && m[r][col].cmp0() != Ordering::Equal {
                let f = m[r][col].clone();
                for c in 0..n {
                    let t = Rational::from(&f * &m[row][c]);
                    m[r][c] -= t;
                }
                b[r] = b[r].sub(&b[row].scale(&f));
            }
        }
        piv_col[row] = col;
        row += 1;
    }
    for r in row..n {
        if !b[r].is_zero() {
            return None;
        }
    }
    let mut x = vec![SPoly::zero(nv); n];
    for r in 0..row {
        x[piv_col[r]] = b[r].clone();
    }
    Some(x)
}

/// Exact focal values V_1..V_N of ẋ = P, ẏ = Q (variables 0, 1 = x, y; the others are parameters).
pub fn focal_values(p: &SPoly, q: &SPoly, nmax: usize) -> Result<Vec<SPoly>, String> {
    let nv = p.nv;
    let x = SPoly::var(nv, 0);
    let y = SPoly::var(nv, 1);
    if homogeneous(p, 0).t.len() + homogeneous(q, 0).t.len() > 0 {
        return Err("focal_values: the origin must be an equilibrium".into());
    }
    if homogeneous(p, 1) != y.neg() || homogeneous(q, 1) != x {
        return Err("focal_values: the linear part must be exactly (−y, x) for every parameter".into());
    }
    let dmax = 2 * nmax as u32 + 2;
    let parts: Vec<(SPoly, SPoly)> = (0..=dmax).map(|j| (homogeneous(p, j), homogeneous(q, j))).collect();
    let mut f: Vec<SPoly> = vec![SPoly::zero(nv); dmax as usize + 1];
    f[2] = x.mul(&x).add(&y.mul(&y));
    let mut vals = vec![];
    for d in 3..=dmax {
        let mut s = SPoly::zero(nv);
        for j in 2..d {
            let m = d - j + 1;
            if m < 2 || f[m as usize].is_zero() {
                continue;
            }
            let (pj, qj) = &parts[j as usize];
            s = s.add(&pj.mul(&f[m as usize].deriv(0)).add(&qj.mul(&f[m as usize].deriv(1))));
        }
        let sv = to_vec(&s, d);
        let mut rhs: Vec<SPoly> = sv.iter().map(|c| c.neg()).collect();
        if d % 2 == 0 {
            let mut v = SPoly::zero(nv);
            for (i, c) in sv.iter().enumerate() {
                v = v.add(&c.scale(&circle_avg(d - i as u32, i as u32)));
            }
            let rd = to_vec(&f[2].pow(d / 2), d);
            for (i, c) in rd.iter().enumerate() {
                rhs[i] = rhs[i].add(&v.mul(c));
            }
            vals.push(v);
        }
        // L_0(x^{d−i} y^i) = −(d−i) x^{d−i−1} y^{i+1} + i x^{d−i+1} y^{i−1}
        let n = d as usize + 1;
        let mut mm = vec![vec![Rational::new(); n]; n];
        for i in 0..n {
            if i + 1 < n {
                mm[i + 1][i] = Rational::from(-((d as i64) - i as i64));
            }
            if i >= 1 {
                mm[i - 1][i] = Rational::from(i as i64);
            }
        }
        let c = solve(mm, rhs).ok_or("focal_values: internal: inconsistent degree system")?;
        f[d as usize] = from_vec(&c, d, nv);
    }
    Ok(vals)
}

/// Keep only the parameter variables (drop x, y which have degree 0 in focal values).
fn params_only(p: &SPoly, names: &[String]) -> String {
    display(p, names)
}

/// `focal_values` command.
pub fn focal_json(d: &Value) -> Result<Value, String> {
    let names = names_json(d, "vars")?;
    let p = poly_json(&d["P"], &names)?;
    let q = poly_json(&d["Q"], &names)?;
    let n = d["N"].as_u64().ok_or("focal_values: \"N\"")? as usize;
    if !(1..=12).contains(&n) {
        return Err("focal_values: 1 ≤ N ≤ 12".into());
    }
    let v = focal_values(&p, &q, n)?;
    Ok(json!({"focal_values": v.iter().map(|x| params_only(x, &names)).collect::<Vec<_>>(),
              "normalisation": "X(F) = Σ V_k (x² + y²)^{k+1}, F = x² + y² + …"}))
}

/// `ideal_cofactors` command: f^e = Σ c_l g_l, exact.
pub fn cofactors_json(d: &Value) -> Result<Value, String> {
    let names = names_json(d, "vars")?;
    let f = poly_json(&d["target"], &names)?;
    let e = if d["power"].is_null() { 1 } else { super::small_u32(&d["power"]).ok_or("power: integer")? };
    let g: Vec<SPoly> = d["generators"]
        .as_array()
        .ok_or("generators")?
        .iter()
        .map(|v| poly_json(v, &names))
        .collect::<Result<_, _>>()?;
    let c: Vec<SPoly> =
        d["cofactors"].as_array().ok_or("cofactors")?.iter().map(|v| poly_json(v, &names)).collect::<Result<_, _>>()?;
    if c.len() != g.len() {
        return Err("ideal_cofactors: one cofactor per generator".into());
    }
    let mut rest = f.pow(e);
    for (ci, gi) in c.iter().zip(&g) {
        rest = rest.sub(&ci.mul(gi));
    }
    let ok = rest.is_zero();
    Ok(json!({"outcome": if ok { "proved" } else { "false" },
              "statement": if e == 1 { "target ∈ (generators)" } else { "target ∈ rad(generators)" },
              "residual_terms": rest.t.len()}))
}

/// Replace the product cover by an exact intersection proof. At step i the
/// remainder differs from V_i by an element of the preceding ideal. Requiring
/// a nonzero constant multiple of g_i proves equality of the two ideals by
/// induction, without trusting a proposed change-of-generators matrix.
fn intersection_cover(
    d: &Value,
    names: &[String],
    v: &[SPoly],
    components: &[Vec<SPoly>],
    mut ok: bool,
    mut parts: Vec<Value>,
) -> Result<Value, String> {
    use super::ideal::{radical_check, reduce, Order};
    let polys = |x: &Value| -> Result<Vec<SPoly>, String> {
        x.as_array().ok_or("expected a polynomial list")?.iter().map(|p| poly_json(p, names)).collect()
    };
    let basis = polys(&d["cover"]["intersection_basis"])?;
    if basis.len() != v.len() || basis.iter().any(|g| g.is_zero() || g.degree_in(0) > 0 || g.degree_in(1) > 0) {
        return Err("intersection_basis: one nonzero parameter polynomial per focal value".into());
    }
    let cert = &d["radical"];
    let strata = cert["components"].as_array().ok_or("intersection_basis requires radical.components")?;
    if strata.len() != components.len() {
        return Err("intersection_basis: different numbers of components".into());
    }
    for (s, g) in strata.iter().zip(components) {
        if polys(&s["generators"])? != *g {
            return Err("intersection_basis: component generators must match the centre witnesses".into());
        }
    }
    for (i, (f, g)) in v.iter().zip(&basis).enumerate() {
        let rem = reduce(f, &basis[..i], Order::Lex);
        let (m, c) = g.t.first_key_value().ok_or("empty generator")?;
        let ratio = rem.t.get(m).map(|a| Rational::from(a / c)).unwrap_or_default();
        let valid = ratio != 0 && rem == g.scale(&ratio);
        ok &= valid;
        parts.push(json!({"focal_index":i+1, "remainder":display(&rem,names),
            "multiplier":ratio.to_string(), "ok":valid}));
    }
    let (radical, checks) = radical_check(names, &basis, cert)?;
    ok &= radical;
    parts.push(json!({"radical":{"ok":radical,"parts":checks}}));
    Ok(json!({"outcome":if ok {"proved"} else {"not_concluded"},
        "statement":if ok {"The focal ideal equals the certified radical intersection. Its real zero set is exactly the centre locus."} else {"Intersection certificate not established."},
        "focal_values":v.iter().map(|p| display(p,names)).collect::<Vec<_>>(), "parts":parts}))
}

/// `bautin_closed` command (CA-BN).
pub fn closed_json(d: &Value) -> Result<Value, String> {
    let r = Rules::standard();
    let names = names_json(d, "vars")?;
    let nv = names.len();
    if nv < 2 || names.iter().collect::<std::collections::BTreeSet<_>>().len() != nv {
        return Err("bautin_closed: distinct state and parameter variables required".into());
    }
    let p = poly_json(&d["P"], &names)?;
    let q = poly_json(&d["Q"], &names)?;
    let n = d["N"].as_u64().ok_or("bautin_closed: \"N\"")? as usize;
    if !(1..=12).contains(&n) {
        return Err("bautin_closed: 1 ≤ N ≤ 12".into());
    }
    let v = focal_values(&p, &q, n)?;
    let comps = d["components"].as_array().ok_or("bautin_closed: \"components\"")?;
    if comps.is_empty() {
        return Err("bautin_closed: at least one component required".into());
    }
    let mut parts = vec![];
    let mut ok = true;
    let mut gens: Vec<Vec<SPoly>> = vec![];
    for (ci, c) in comps.iter().enumerate() {
        let mech = c["mechanism"].as_str().ok_or("component: \"mechanism\" (darboux | reversible)")?;
        // the component's data reuse the field of the family
        let mut cd = c.clone();
        cd["vars"] = d["vars"].clone();
        cd["P"] = d["P"].clone();
        cd["Q"] = d["Q"].clone();
        cd["point"] = json!([0, 0]);
        if cd["ideal"].is_null() {
            return Err(format!("component {ci}: \"ideal\" (generators and cofactors) missing"));
        }
        let fd = FieldData::from_json(&cd)?;
        let (o, pp) = match mech {
            "darboux" => darboux(&fd, &cd, &r)?,
            "reversible" => reversible(&fd, &cd, &r)?,
            _ => return Err(format!("component {ci}: unknown mechanism {mech}")),
        };
        ok &= o;
        parts.push(json!({"component": ci, "mechanism": mech, "ok": o, "parts": pp}));
        let g = fd.ideal.as_ref().unwrap().gens.clone();
        if g.is_empty() {
            return Err(format!("component {ci}: at least one generator (J = (0): give the generator 0)"));
        }
        gens.push(g);
    }
    if !d["cover"]["intersection_basis"].is_null() {
        return intersection_cover(d, &names, &v, &gens, ok, parts);
    }
    // cover: for every choice of one generator per component, (Π q_j)^e = Σ c_l V_l
    let e = if d["cover"]["exponent"].is_null() {
        1
    } else {
        super::small_u32(&d["cover"]["exponent"]).ok_or("cover exponent: integer")?
    };
    let cof = d["cover"]["cofactors"].as_object().ok_or("bautin_closed: \"cover\": {exponent, cofactors}")?;
    let mut idx = vec![0usize; gens.len()];
    let mut cover_ok = true;
    let mut missing = vec![];
    let mut tuples = 0usize;
    'outer: loop {
        tuples += 1;
        let key = idx.iter().map(|i| i.to_string()).collect::<Vec<_>>().join(",");
        let mut prod = SPoly::one(nv);
        for (j, &i) in idx.iter().enumerate() {
            prod = prod.mul(&gens[j][i]);
        }
        match cof.get(&key) {
            None => {
                cover_ok = false;
                missing.push(key);
            }
            Some(cl) => {
                let cl = cl.as_array().ok_or("cover cofactors: list")?;
                if cl.len() != n {
                    return Err(format!("cover {key}: {n} cofactors (one per V_l)"));
                }
                let mut rest = prod.pow(e);
                for (c, vl) in cl.iter().zip(&v) {
                    rest = rest.sub(&poly_json(c, &names)?.mul(vl));
                }
                if !rest.is_zero() {
                    cover_ok = false;
                    missing.push(format!("{key} (identity fails)"));
                }
            }
        }
        // next tuple
        for j in (0..idx.len()).rev() {
            idx[j] += 1;
            if idx[j] < gens[j].len() {
                continue 'outer;
            }
            idx[j] = 0;
        }
        break;
    }
    ok &= cover_ok;
    parts.push(json!({"cover": {"ok": cover_ok, "tuples": tuples, "exponent": e, "failed": missing}}));
    // optional: the Bautin ideal is radical (CA-RAD), so V_k ∈ (V_1..V_N) itself
    let mut radical = None;
    if !d["radical"].is_null() {
        let (o, rp) = super::ideal::radical_check(&names, &v, &d["radical"])?;
        parts.push(json!({"radical": {"ok": o, "parts": rp}}));
        radical = Some(o);
        ok &= o;
    }
    let tail = if radical == Some(true) {
        format!(
            "; moreover (V_1..V_{n}) is radical (CA-RAD), so every V_k lies in the Bautin ideal (V_1..V_{n}) itself"
        )
    } else {
        String::new()
    };
    Ok(json!({"outcome": if ok { "proved" } else { "not_concluded" },
              "statement": format!("V(V_1..V_{n}) is the union of the component varieties, each made of (formal) \
                 centres; hence it is exactly the centre variety of the family, and every focal value V_k (k ≥ 1) \
                 lies in rad(V_1..V_{n}) (CA-BN){tail}"),
              "focal_values": v.iter().map(|x| display(x, &names)).collect::<Vec<_>>(),
              "parts": parts}))
}
