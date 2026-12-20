//! Centre certificates (CA-D, CA-D/J, CA-R, CG-COMP).
//!
//! All three judges check exact polynomial identities, in Q[λ][x, y] or modulo an ideal J = (j_1, …, j_t) of Q[λ]
//! with explicit cofactors (E = Σ u_l j_l), then strict signs in λ by Bernstein.
//!
//! * CA-D (Darboux): curves f_i with cofactors K_i (X f_i = K_i f_i), exponents a_i ∈ Q, an exponential factor
//!   e^{g/h} (X h = K_h h) and h (div X − Σ a_i K_i) = X(g) − g K_h. Then V = e^{g/h} Π |f_i|^{a_i} is an inverse
//!   integrating factor near p when f_i(p), h(p) ≠ 0; with tr DX(p) = 0 < det DX(p), p is a centre (proof in the
//!   theory file: X/V is Hamiltonian with a Morse extremum at p).
//! * CA-R (linear reversibility): an orthogonal-for-q involution R (R² = I, det R = −1, q∘R = q, q the quadratic
//!   first integral of the linear part at p) with X(p + R(v − p)) = −R X(v). Then F + F∘R is a formal first integral,
//!   all focal values vanish, and p is a centre where it is monodromic (Lyapunov).
//! * Modulo J (CA-D/J, CA-R/J): the identities hold at every complex point of V(J) (conclusion where det DX(p) ≠ 0); with the strong normalisation
//!   f_i(p) ≡ h(p) ≡ 1 mod J, no density or primality argument is needed (lemma CA-F: formal centre at every point).
//! * CG-COMP (composition on a rational curve, THEORIE-COMPLETUDE §16.4–16.6): Liénard data F, G rational in a
//!   parameter w of a curve x = x(w); K(v, w) the involution component of {G(v) = G(w)}; the judge checks the base
//!   point, the slope −1, K | num(G(w) − G(v)), K | num(F(w) − F(v)), and G″ > 0 at the base point (linear type).
use super::{names_json, poly_json, rational_box, strict_sign, Rules, SPoly};
use crate::poly::BoxDomain;
use rug::Rational;
use serde_json::{json, Value};

/// An ideal J ⊂ Q[λ] with, for each named identity, cofactors u_l (E = Σ u_l j_l).
pub struct IdealWitness {
    pub gens: Vec<SPoly>,
    pub cofactors: std::collections::BTreeMap<String, Vec<SPoly>>,
}

impl IdealWitness {
    pub fn from_json(v: &Value, names: &[String]) -> Result<Option<Self>, String> {
        if v.is_null() {
            return Ok(None);
        }
        let gens: Vec<SPoly> = v["generators"]
            .as_array()
            .ok_or("ideal: \"generators\" missing")?
            .iter()
            .map(|g| poly_json(g, names))
            .collect::<Result<_, _>>()?;
        let mut cofactors = std::collections::BTreeMap::new();
        if let Some(m) = v["cofactors"].as_object() {
            for (k, l) in m {
                let l = l.as_array().ok_or("ideal: cofactors are lists")?;
                if l.len() != gens.len() {
                    return Err(format!("ideal: cofactors of \"{k}\": one per generator"));
                }
                cofactors.insert(k.clone(), l.iter().map(|u| poly_json(u, names)).collect::<Result<_, _>>()?);
            }
        }
        Ok(Some(IdealWitness { gens, cofactors }))
    }
}

/// Check the identity E ≡ 0 (exactly, or modulo J with the cofactors stored under `name`).
pub fn identity(name: &str, e: &SPoly, j: Option<&IdealWitness>, names: &[String]) -> (bool, Value) {
    let mut rest = e.clone();
    let mut used = false;
    if let Some(w) = j {
        if let Some(us) = w.cofactors.get(name) {
            used = true;
            for (u, g) in us.iter().zip(&w.gens) {
                rest = rest.sub(&u.mul(g));
            }
        }
    }
    let ok = rest.is_zero();
    let mut out = json!({"identity": name, "ok": ok, "modulo_ideal": used});
    if !ok {
        let txt = super::display(&rest, names);
        out["residual"] = json!(if txt.len() > 400 { format!("{}…", &txt[..400]) } else { txt });
    }
    (ok, out)
}

fn x_field(x: &(SPoly, SPoly), f: &SPoly) -> SPoly {
    x.0.mul(&f.deriv(0)).add(&x.1.mul(&f.deriv(1)))
}

/// Common reading: vars [x, y, λ…], P, Q, point, box, ideal.
pub struct FieldData {
    pub names: Vec<String>,
    pub x: (SPoly, SPoly),
    pub p: (Rational, Rational),
    pub pbox: BoxDomain,
    pub ideal: Option<IdealWitness>,
}

impl FieldData {
    pub fn from_json(d: &Value) -> Result<Self, String> {
        let names = names_json(d, "vars")?;
        if names.len() < 2 {
            return Err("vars = [x, y, params…]".into());
        }
        let x = (poly_json(&d["P"], &names)?, poly_json(&d["Q"], &names)?);
        let pt = d["point"].as_array().cloned().unwrap_or_else(|| vec![json!(0), json!(0)]);
        if pt.len() != 2 {
            return Err("point: [x_p, y_p]".into());
        }
        let p = (crate::input::q(&pt[0])?, crate::input::q(&pt[1])?);
        let ideal = IdealWitness::from_json(&d["ideal"], &names)?;
        // without an ideal the box is required (signs in λ); modulo an ideal it is optional
        let pbox =
            if d["box"].is_null() && ideal.is_some() { vec![] } else { rational_box(&d["box"], names.len() - 2)? };
        if let Some(w) = &ideal {
            if w.gens.iter().any(|g| g.degree_in(0) > 0 || g.degree_in(1) > 0) {
                return Err("ideal: generators depend on the parameters only".into());
            }
        }
        Ok(FieldData { names, x, p, pbox, ideal })
    }
    pub fn at_p(&self, f: &SPoly) -> SPoly {
        f.subst(0, &self.p.0).subst(1, &self.p.1)
    }
    /// Equilibrium, trace zero (identities) and det DX(p) > 0 (sign on the box) or its polynomial when modulo J.
    pub fn linear_checks(&self, r: &Rules, parts: &mut Vec<Value>) -> bool {
        let mut ok = true;
        let jw = self.ideal.as_ref();
        for (nm, e) in [
            ("equilibrium_P", self.at_p(&self.x.0)),
            ("equilibrium_Q", self.at_p(&self.x.1)),
            ("trace", self.at_p(&self.x.0.deriv(0).add(&self.x.1.deriv(1)))),
        ] {
            let (o, j) = identity(nm, &e, jw, &self.names);
            ok &= o;
            parts.push(j);
        }
        let det = self
            .at_p(&self.x.0.deriv(0))
            .mul(&self.at_p(&self.x.1.deriv(1)))
            .sub(&self.at_p(&self.x.0.deriv(1)).mul(&self.at_p(&self.x.1.deriv(0))));
        let nv = self.names.len();
        let keep: Vec<usize> = (2..nv).collect();
        if self.ideal.is_none() || (!self.pbox.is_empty() || nv == 2) {
            let s = strict_sign(&det, &keep, &self.pbox, r);
            let good = s.proved() && s.sign > 0;
            if self.ideal.is_none() {
                ok &= good;
            }
            parts.push(json!({"check": "det DX(p) > 0 on the box", "ok": good, "sign": s.json()}));
        } else {
            parts.push(json!({"check": "det DX(p)", "polynomial": super::display(&det, &self.names),
                              "note": "formal centre wherever det DX(p) ≠ 0; real centre where det DX(p) > 0"}));
        }
        ok
    }
    /// f(p) ≠ 0 on the box, or f(p) ≡ 1 modulo J.
    pub fn nonzero_at_p(&self, name: &str, f: &SPoly, r: &Rules, parts: &mut Vec<Value>) -> bool {
        let fp = self.at_p(f);
        if self.ideal.is_some() {
            let e = fp.sub(&SPoly::one(fp.nv));
            let (o, j) = identity(name, &e, self.ideal.as_ref(), &self.names);
            parts.push(j);
            return o;
        }
        let keep: Vec<usize> = (2..self.names.len()).collect();
        let s = strict_sign(&fp, &keep, &self.pbox, r);
        parts.push(json!({"check": format!("{name} ≠ 0 on the box"), "sign": s.json()}));
        s.proved()
    }
}

/// CA-D judge on parsed data; returns (ok, parts).
pub fn darboux(fd: &FieldData, d: &Value, r: &Rules) -> Result<(bool, Vec<Value>), String> {
    let names = &fd.names;
    let nv = names.len();
    let mut parts = vec![];
    let mut ok = fd.linear_checks(r, &mut parts);
    let jw = fd.ideal.as_ref();
    let div = fd.x.0.deriv(0).add(&fd.x.1.deriv(1));
    let mut sum_ak = SPoly::zero(nv);
    for (i, c) in d["curves"].as_array().cloned().unwrap_or_default().iter().enumerate() {
        let f = poly_json(&c["f"], names)?;
        let k = poly_json(&c["K"], names)?;
        let a = crate::input::q(&c["a"])?;
        let e = x_field(&fd.x, &f).sub(&k.mul(&f));
        let (o, j) = identity(&format!("curve{i}"), &e, jw, names);
        ok &= o;
        parts.push(j);
        ok &= fd.nonzero_at_p(&format!("f{i}(p)"), &f, r, &mut parts);
        sum_ak = sum_ak.add(&k.scale(&a));
    }
    let ex = &d["exponential"];
    let (g, h, kh) = if ex.is_null() {
        (SPoly::zero(nv), SPoly::one(nv), SPoly::zero(nv))
    } else {
        (
            if ex["g"].is_null() { SPoly::zero(nv) } else { poly_json(&ex["g"], names)? },
            if ex["h"].is_null() { SPoly::one(nv) } else { poly_json(&ex["h"], names)? },
            if ex["Kh"].is_null() { SPoly::zero(nv) } else { poly_json(&ex["Kh"], names)? },
        )
    };
    if !ex.is_null() {
        let e = x_field(&fd.x, &h).sub(&kh.mul(&h));
        let (o, j) = identity("h", &e, jw, names);
        ok &= o;
        parts.push(j);
        ok &= fd.nonzero_at_p("h(p)", &h, r, &mut parts);
    }
    let e = h.mul(&div.sub(&sum_ak)).sub(&x_field(&fd.x, &g)).add(&g.mul(&kh));
    let (o, j) = identity("factor", &e, jw, names);
    ok &= o;
    parts.push(j);
    Ok((ok, parts))
}

/// CA-R judge: R (2×2 rational) with R² = I, det R = −1, q∘R = q; X(p + R(v − p)) = −R X(v).
pub fn reversible(fd: &FieldData, d: &Value, r: &Rules) -> Result<(bool, Vec<Value>), String> {
    let names = &fd.names;
    let nv = names.len();
    let rm: Vec<Vec<Rational>> = d["R"]
        .as_array()
        .ok_or("reversible: \"R\" 2×2 matrix")?
        .iter()
        .map(|row| {
            row.as_array()
                .ok_or("R row")
                .and_then(|row| row.iter().map(|v| crate::input::q(v).map_err(|_| "R entry")).collect())
        })
        .collect::<Result<_, _>>()?;
    if rm.len() != 2 || rm.iter().any(|row| row.len() != 2) {
        return Err("reversible: R is 2×2".into());
    }
    let mut parts = vec![];
    let mut ok = fd.linear_checks(r, &mut parts);
    let (a, b, c, dd) = (&rm[0][0], &rm[0][1], &rm[1][0], &rm[1][1]);
    let r2 = [
        Rational::from(a * a) + Rational::from(b * c),
        Rational::from(a * b) + Rational::from(b * dd),
        Rational::from(c * a) + Rational::from(dd * c),
        Rational::from(c * b) + Rational::from(dd * dd),
    ];
    let inv_ok = r2[0] == 1 && r2[1] == 0 && r2[2] == 0 && r2[3] == 1;
    let det_r = Rational::from(a * dd) - Rational::from(b * c);
    let invol = inv_ok && det_r == -1;
    ok &= invol;
    parts.push(json!({"check": "R² = I and det R = −1", "ok": invol}));
    // v' = p + R(v − p)
    let px = SPoly::constant(nv, fd.p.0.clone());
    let py = SPoly::constant(nv, fd.p.1.clone());
    let dx = SPoly::var(nv, 0).sub(&px);
    let dy = SPoly::var(nv, 1).sub(&py);
    let nx = px.add(&dx.scale(a)).add(&dy.scale(b));
    let ny = py.add(&dx.scale(c)).add(&dy.scale(dd));
    let sub2 = |f: &SPoly| -> SPoly {
        // simultaneous substitution x ← nx, y ← ny through fresh variables
        let lifted = f.remap(nv + 2, &(0..nv).collect::<Vec<_>>());
        let t = lifted.compose(0, &SPoly::var(nv + 2, nv)).compose(1, &SPoly::var(nv + 2, nv + 1));
        let t = t.compose(nv, &nx.remap(nv + 2, &(0..nv).collect::<Vec<_>>()));
        let t = t.compose(nv + 1, &ny.remap(nv + 2, &(0..nv).collect::<Vec<_>>()));
        // back to nv variables (fresh ones have degree 0 now)
        SPoly {
            nv,
            t: t.t
                .into_iter()
                .map(|(mut e, c)| {
                    e.truncate(nv);
                    (e, c)
                })
                .collect(),
        }
    };
    let lhs = (sub2(&fd.x.0), sub2(&fd.x.1));
    let rhs0 = fd.x.0.scale(a).add(&fd.x.1.scale(b)).neg();
    let rhs1 = fd.x.0.scale(c).add(&fd.x.1.scale(dd)).neg();
    for (nm, e) in [("reversibility_x", lhs.0.sub(&rhs0)), ("reversibility_y", lhs.1.sub(&rhs1))] {
        let (o, j) = identity(nm, &e, fd.ideal.as_ref(), names);
        ok &= o;
        parts.push(j);
    }
    // q∘R = q, q the quadratic first integral of the linear part M = [[m11, m12], [m21, −m11]]: q = m21 x² − 2 m11 xy − m12 y²
    let m11 = fd.at_p(&fd.x.0.deriv(0));
    let m12 = fd.at_p(&fd.x.0.deriv(1));
    let m21 = fd.at_p(&fd.x.1.deriv(0));
    let qf = |u: &SPoly, v: &SPoly| -> SPoly {
        m21.mul(&u.mul(u)).sub(&m11.mul(&u.mul(v)).scale(&Rational::from(2))).sub(&m12.mul(&v.mul(v)))
    };
    let qv = qf(&dx, &dy);
    let ru = dx.scale(a).add(&dy.scale(b));
    let rv = dx.scale(c).add(&dy.scale(dd));
    let (o, j) = identity("q_invariant", &qf(&ru, &rv).sub(&qv), fd.ideal.as_ref(), names);
    ok &= o;
    parts.push(j);
    Ok((ok, parts))
}

/// `centre_darboux` and `centre_reversible` commands.
pub fn call_json(d: &Value, mechanism: &str) -> Result<Value, String> {
    let r = Rules::standard();
    let fd = FieldData::from_json(d)?;
    let (ok, parts) = match mechanism {
        "darboux" => darboux(&fd, d, &r)?,
        "reversible" => reversible(&fd, d, &r)?,
        _ => return Err(format!("centre: unknown mechanism {mechanism}")),
    };
    let statement = if fd.ideal.is_some() {
        format!(
            "at every complex point of V(J) where det DX(p) ≠ 0 the field has a formal first integral at p (all \
             focal values vanish, lemma CA-F); at every real point of V(J) with det DX(p) > 0, p is a centre ({})",
            if mechanism == "darboux" { "CA-D/J" } else { "CA-R/J" }
        )
    } else {
        format!(
            "p is a centre of X_λ for every λ in the box ({})",
            if mechanism == "darboux" { "CA-D, Reeb" } else { "CA-R, Lyapunov" }
        )
    };
    Ok(json!({"outcome": if ok { "proved" } else { "not_concluded" }, "statement": statement, "parts": parts}))
}

/// Rational function num/den from JSON {"num": …, "den": …} or a plain polynomial.
fn rational_fn(v: &Value, names: &[String]) -> Result<(SPoly, SPoly), String> {
    if v.is_object() {
        let n = poly_json(&v["num"], names)?;
        let d = if v["den"].is_null() { SPoly::one(names.len()) } else { poly_json(&v["den"], names)? };
        Ok((n, d))
    } else {
        Ok((poly_json(v, names)?, SPoly::one(names.len())))
    }
}

/// K | p in Q[v, w, λ]: by division in v or in w (constant leading coefficient), or with a given quotient.
fn divides(k: &SPoly, p: &SPoly, quotient: Option<&SPoly>) -> Result<bool, String> {
    if let Some(q) = quotient {
        return Ok(k.mul(q).sub(p).is_zero());
    }
    for var in [0usize, 1] {
        let dv = k.degree_in(var);
        if dv == 0 {
            continue;
        }
        let lc = k.coeffs_in(var).remove(&dv).and_then(|c| c.as_constant());
        if lc.is_some() {
            return Ok(p.divrem_in(k, var).1.is_zero());
        }
    }
    Err("composition: K has no constant leading coefficient in v or w; give the quotients".into())
}

/// `centre_composition` command (CG-COMP, linear type).
pub fn composition_json(d: &Value) -> Result<Value, String> {
    let r = Rules::standard();
    let names0 = names_json(d, "vars")?; // ["w", params…]
    if names0.is_empty() {
        return Err("centre_composition: vars = [w, params…]".into());
    }
    let mut names = vec!["v".to_string()];
    names.extend(names0.iter().cloned());
    let nv = names.len(); // v, w, λ
    let lift = |p: &SPoly| p.remap(nv, &(1..nv).collect::<Vec<_>>());
    let (xn, xd) = rational_fn(&d["x"], &names0)?;
    let (fn_, fd_) = rational_fn(&d["F"], &names0)?;
    let (gn, gd) = rational_fn(&d["G"], &names0)?;
    let o = crate::input::q(&d["base"])?;
    // modulo an ideal J ⊂ Q[λ] (CG-COMP/J): identities hold modulo J (cofactors in Q[v, w, λ], keyed by the check
    // name), inequalities hold on the box, or, without a box, as "≡ c mod J" with a constant c ≠ 0 (c > 0 for G″)
    let jw = IdealWitness::from_json(&d["ideal"], &names)?;
    if let Some(w) = &jw {
        if w.gens.iter().any(|g| g.degree_in(0) > 0 || g.degree_in(1) > 0) {
            return Err("ideal: generators depend on the parameters only".into());
        }
    }
    let pbox = if d["box"].is_null() && jw.is_some() { vec![] } else { rational_box(&d["box"], names0.len() - 1)? };
    let k = poly_json(&d["K"], &names)?;
    let mut parts = vec![];
    let mut ok = true;
    let keep_l: Vec<usize> = (1..names0.len()).collect();
    let at_o = |p: &SPoly| p.subst(0, &o);
    let up = |p: &SPoly| lift(p);
    let ident = |nm: &str, e: &SPoly, parts: &mut Vec<Value>| -> bool {
        let (b, j) = identity(nm, e, jw.as_ref(), &names);
        parts.push(j);
        b
    };
    // inequality p ≠ 0 (or > 0): sign on the box, or p ≡ c mod J
    let nonzero = |nm: &str, p: &SPoly, positive: bool, parts: &mut Vec<Value>| -> Result<bool, String> {
        if pbox.is_empty() && jw.is_some() {
            let c = match d["constants"].get(nm) {
                Some(c) => crate::input::q(c)?,
                None => Rational::from(1),
            };
            let good_c = if positive { c.cmp0() == std::cmp::Ordering::Greater } else { c != 0 };
            let (b, j) = identity(nm, &up(p).sub(&SPoly::constant(nv, c.clone())), jw.as_ref(), &names);
            parts.push(json!({"check": nm, "constant": c.to_string(), "constant_ok": good_c, "identity": j}));
            return Ok(b && good_c);
        }
        let s = strict_sign(p, &keep_l, &pbox, &r);
        let good = s.proved() && (!positive || s.sign > 0);
        parts.push(json!({"check": nm, "sign": s.json()}));
        Ok(good)
    };
    // base point
    for (nm, p) in [("x(o) = 0", &xn), ("F(o) = 0", &fn_), ("G(o) = 0", &gn)] {
        ok &= ident(nm, &up(&at_o(p)), &mut parts);
    }
    for (nm, p) in [("x den(o) ≠ 0", &xd), ("F den(o) ≠ 0", &fd_), ("G den(o) ≠ 0", &gd)] {
        ok &= nonzero(nm, &at_o(p), false, &mut parts)?;
    }
    // x'(o) ≠ 0 (x(o) = 0 so x' = xn'/xd at o)
    ok &= nonzero("x′(o) ≠ 0", &at_o(&xn.deriv(0)), false, &mut parts)?;
    // G'(o) = 0 and G''(o) > 0 relative to x (linear type): with G(o) = 0, G'(o) = gn'(o)/gd(o), G''(o) = gn''(o)/gd(o)
    ok &= ident("G′(o) = 0", &up(&at_o(&gn.deriv(0))), &mut parts);
    ok &=
        nonzero("G″(o) > 0 (linear type, monodromic)", &at_o(&gn.deriv(0).deriv(0)).mul(&at_o(&gd)), true, &mut parts)?;
    // K through (o, o) with slope −1, smooth
    let ko = k.subst(0, &o).subst(1, &o);
    let kv = k.deriv(0).subst(0, &o).subst(1, &o);
    let kw = k.deriv(1).subst(0, &o).subst(1, &o);
    ok &= ident("K(o, o) = 0", &ko, &mut parts);
    ok &= ident("K_v(o, o) = K_w(o, o)", &kv.sub(&kw), &mut parts);
    // K_v(o, o) is a polynomial in λ written in the ring (v, w, λ): bring it back to (w, λ) for the box sign
    let kv0 = kv.remap(names0.len(), &std::iter::once(0).chain(0..names0.len()).collect::<Vec<_>>());
    ok &= nonzero("K_v(o, o) ≠ 0 (smooth, slope −1)", &kv0, false, &mut parts)?;
    // divisibility: exact, or num − K·q ≡ 0 (mod J) with the given quotient q
    let v_of = |p: &SPoly| p.remap(nv, &std::iter::once(0).chain(2..nv).collect::<Vec<_>>());
    let num = |n: &SPoly, dd: &SPoly| lift(n).mul(&v_of(dd)).sub(&v_of(n).mul(&lift(dd)));
    for (key, (n, dd)) in [("G", (&gn, &gd)), ("F", (&fn_, &fd_))] {
        let nm = format!("K | num({key}(w) − {key}(v))");
        let q = if d["quotients"][key].is_null() { None } else { Some(poly_json(&d["quotients"][key], &names)?) };
        let p = num(n, dd);
        let good = match (&q, &jw) {
            (Some(q), Some(_)) => ident(&nm, &p.sub(&k.mul(q)), &mut parts),
            _ => {
                let g = divides(&k, &p, q.as_ref())?;
                parts.push(json!({"check": nm, "ok": g}));
                g
            }
        };
        ok &= good;
    }
    // optional: G' = g x', F' = f x' on the curve (g, f rational in w)
    for (key, (n, dd)) in [("g", (&gn, &gd)), ("f", (&fn_, &fd_))] {
        if d[key].is_null() {
            continue;
        }
        let (kn, kd) = rational_fn(&d[key], &names0)?;
        // (n/dd)' = (n' dd − n dd')/dd² ; x' = (xn' xd − xn xd')/xd²
        let lhs = n.deriv(0).mul(dd).sub(&n.mul(&dd.deriv(0))).mul(&kd).mul(&xd.mul(&xd));
        let rhs = kn.mul(&xn.deriv(0).mul(&xd).sub(&xn.mul(&xd.deriv(0)))).mul(&dd.mul(dd));
        ok &= ident(&format!("{}′ = {key}·x′ on the curve", key.to_uppercase()), &up(&lhs.sub(&rhs)), &mut parts);
    }
    let statement = if jw.is_some() {
        "for every real parameter of V(J) (in the box when one is given), the Liénard system x′ = y − F(x), \
         y′ = −g(x), g = dG/dx, given on the curve x = x(w), has a centre at x = 0: F is invariant under the \
         involution of G (CG-COMP/J: the identities hold modulo J, so at every point of V(J))"
    } else {
        "the Liénard system x′ = y − F(x), y′ = −g(x), g = dG/dx, given on the curve x = x(w), has a \
         centre at x = 0 for every parameter in the box: F is invariant under the involution of G, whose \
         graph is the branch of K through (o, o) (CG-COMP, CG-COMP-N (⇐), THEORIE-COMPLETUDE §16.4–16.6)"
    };
    Ok(json!({"outcome": if ok { "proved" } else { "not_concluded" }, "statement": statement, "parts": parts}))
}
