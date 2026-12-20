//! Wronskian certificates of extended complete Chebyshev (ECT) systems (CA-T1, CA-T2, CA-T3).
//!
//! Lemma CA-W (Karlin–Studden): if the Wronskians W_0, …, W_n of (f_0, …, f_n) do not vanish on an open interval L,
//! every non-zero combination of f_0..f_k has at most k zeros on L counted with multiplicity (k = 0..n).
//!
//! * CA-T1 (`chebyshev`, no remainder): f_i = p_i / q, polynomials in (x, λ). W_k(f) = W_k(p) / q^{k+1}. The judge
//!   computes W_k(p) exactly, divides it by the largest power x^{e_k} that divides it (normalisation at the end
//!   point x = 0, which removes the Vandermonde zero of families vanishing at 0), and certifies a strict sign of the
//!   quotient on [lo, hi] × Π by Bernstein. Conclusion: ECT on ]lo, hi] (on [lo, hi] when every e_k = 0 or lo > 0).
//! * CA-T2 (`chebyshev` with "remainders"): f_i = p_i + ρ_i with |ρ_i^{(j)}| ≤ η_ij x^{b_i − j}. Each remainder entry
//!   becomes t_ij η_ij x^{b_i − j} with a new variable t_ij ∈ [−1, 1]: the Wronskian is multilinear in the rows, so
//!   every possible Wronskian is a value of one polynomial in (x, λ, t) on the enlarged box. Same judge.
//! * CA-T3 (`chebyshev_abelian`): Abelian integrals I_i(h) = ∮ f_i(x) y^{2s−1} dx on the ovals of
//!   H = A(x) + B y^{2m} (B a positive constant), by the criterion of Grau–Mañosas–Villadelprat (Trans. AMS 363,
//!   2011, th. B, cited): ECT of the balances ℓ_i = F_i(x) − F_i(σ(x)), F_i = f_i/(A′B^{(2s−1)/(2m)}), σ the
//!   involution A(σ(x)) = A(x), and s > m(n − 2). Algebraic form (new): on the arc 𝒜 of K(x, z) = (A(x) − A(z))/(x − z)
//!   through (0, 0), ℓ_i = c (x − z) ψ_i / (A′(x) A′(z)) with ψ_i = (f_i(x) A′(z) − f_i(z) A′(x))/(x − z) polynomial, so
//!   W_k(ℓ) has the sign of W_k(ψ) up to a known factor. W_k(ψ) = N_k / A′(z)^{k(k+1)} (derivation along 𝒜:
//!   D = ∂_x + (A′(x)/A′(z)) ∂_z). N_k ≠ 0 on 𝒜 over ]0, x₁] is certified through its norm in Q[x, λ][z]/(K)
//!   (a resultant: zero at x as soon as N_k vanishes on any branch of K above x), divided by its power of x, with a
//!   strict Bernstein sign on [0, x₁] × Π. The same is done for A′(z) (the arc is a smooth graph z = σ(x)).
use super::{det, names_json, poly_json, rational_box, strict_sign, Rules, SPoly};
use rug::Rational;
use serde_json::{json, Value};
use std::cmp::Ordering;

/// Wronskian matrix rows i ≤ k, columns j ≤ k of the derivatives d^j/dx^j (variable `x`) of the given functions.
fn derivative_table(f: &[SPoly], x: usize, n: usize) -> Vec<Vec<SPoly>> {
    f.iter()
        .map(|p| {
            let mut row = vec![p.clone()];
            for _ in 1..=n {
                let d = row.last().unwrap().deriv(x);
                row.push(d);
            }
            row
        })
        .collect()
}

/// `chebyshev` command (CA-T1, CA-T2).
pub fn call_json(d: &Value) -> Result<Value, String> {
    let r = Rules::standard();
    let names = names_json(d, "vars")?;
    if names.is_empty() {
        return Err("chebyshev: \"vars\" must start with the interval variable".into());
    }
    let nv0 = names.len();
    let fs: Vec<SPoly> = d["functions"]
        .as_array()
        .ok_or("chebyshev: \"functions\" missing")?
        .iter()
        .map(|v| poly_json(v, &names))
        .collect::<Result<_, _>>()?;
    let n = fs.len();
    if n == 0 || n > r.max_order {
        return Err(format!("chebyshev: between 1 and {} functions", r.max_order));
    }
    let iv = rational_box(&json!([d["interval"].clone()]), 1)?;
    let (lo, hi) = iv[0].clone();
    if lo.cmp0() == Ordering::Less {
        return Err("chebyshev: the interval must lie in x ≥ 0 (normalisation by x^e)".into());
    }
    let pbox = rational_box(&d["box"], nv0 - 1)?;
    let den = if d["denominator"].is_null() { None } else { Some(poly_json(&d["denominator"], &names)?) };

    // remainder variables t_ij (CA-T2)
    let rem = d["remainders"].as_array().cloned().unwrap_or_default();
    if !rem.is_empty() && rem.len() != n {
        return Err("chebyshev: one remainder entry per function (null for an exact function)".into());
    }
    let mut extra: Vec<(usize, usize, Rational, u32)> = vec![]; // (i, j, η_ij, exponent b_i − j)
    for (i, e) in rem.iter().enumerate() {
        if e.is_null() {
            continue;
        }
        let b = super::small_u32(&e["order"]).ok_or("remainder: \"order\" (exponent b of x in the bound)")?;
        let eta = e["bounds"].as_array().ok_or("remainder: \"bounds\" η_0..η_{n−1}")?;
        if eta.len() != n {
            return Err("remainder: one bound per derivative order 0..n−1".into());
        }
        for (j, v) in eta.iter().enumerate() {
            let q = crate::input::q(v)?;
            if q.cmp0() == Ordering::Less {
                return Err("remainder: bounds are ≥ 0".into());
            }
            if q.cmp0() == Ordering::Greater {
                if (j as u32) > b {
                    return Err("remainder: order b must be ≥ the derivative order".into());
                }
                extra.push((i, j, q, b - j as u32));
            }
        }
    }
    if den.is_some() && !extra.is_empty() {
        return Err("chebyshev: remainders with a denominator are not supported (the model would be (p + ρ)/q)".into());
    }
    let nv = nv0 + extra.len();
    let lift = |p: &SPoly| p.remap(nv, &(0..nv0).collect::<Vec<_>>());
    let mut table = derivative_table(&fs.iter().map(lift).collect::<Vec<_>>(), 0, n - 1);
    for (t, (i, j, eta, e)) in extra.iter().enumerate() {
        let mut m = SPoly::var(nv, nv0 + t).scale(eta);
        m = m.mul(&SPoly::var(nv, 0).pow(*e));
        table[*i][*j] = table[*i][*j].add(&m);
    }
    let mut full_box = vec![(lo.clone(), hi.clone())];
    full_box.extend(pbox.clone());
    full_box.extend(extra.iter().map(|_| (Rational::from(-1), Rational::from(1))));

    let mut parts = vec![];
    let mut ok = true;
    let mut den_sign = 1;
    if let Some(q) = &den {
        let keep: Vec<usize> = (0..nv0).collect();
        let mut b0 = vec![(lo.clone(), hi.clone())];
        b0.extend(pbox.clone());
        let s = strict_sign(q, &keep, &b0, &r);
        ok &= s.proved();
        den_sign = s.sign;
        parts.push(json!({"denominator": s.json()}));
    }
    let mut all_e_zero = true;
    for k in 0..n {
        let m: Vec<Vec<SPoly>> = (0..=k).map(|i| table[i][..=k].to_vec()).collect();
        let w = det(&m, nv);
        if w.is_zero() {
            ok = false;
            parts.push(json!({"k": k, "outcome": "false", "why": "Wronskian identically zero: f_0..f_k dependent"}));
            continue;
        }
        let e = w.valuation_in(0);
        all_e_zero &= e == 0;
        let omega = w.div_var_power(0, e);
        let keep: Vec<usize> = (0..nv).collect();
        let mut s = strict_sign(&omega, &keep, &full_box, &r);
        if let crate::verdict::Issue::False { witness } = &s.outcome {
            // a witness on the excluded end point x = 0 does not refute the ECT property on ]0, hi]
            if lo.cmp0() == Ordering::Equal && witness[0].cmp0() == Ordering::Equal {
                s.outcome = crate::verdict::Issue::NotConcluded;
            }
        }
        ok &= s.proved();
        let sign_f = s.sign * if (k + 1) % 2 == 1 { den_sign } else { 1 };
        parts.push(json!({"k": k, "x_power": e, "terms": omega.t.len(), "normalised_wronskian": s.json(),
                          "sign_of_W_k": sign_f}));
    }
    let closed = lo.cmp0() == Ordering::Greater || (all_e_zero && extra.is_empty());
    let statement = format!(
        "ECT system on {}{}, {}] for every parameter in the box{}: every non-zero combination of f_0..f_k has at most \
         k zeros there, counted with multiplicity (lemma CA-W)",
        if closed { "[" } else { "]" },
        lo,
        hi,
        if extra.is_empty() { "" } else { " and every remainder within the bounds (CA-T2)" }
    );
    Ok(json!({"outcome": if ok { "proved" } else { "not_concluded" }, "statement": statement,
              "rules": {"depth": r.depth, "exact_depth": r.exact_depth}, "parts": parts}))
}

/// Norm of `p` in Q[other variables][z]/(K) (variable `z`; K with a constant leading coefficient in z): determinant
/// of the multiplication-by-p matrix on the basis 1, z, …, z^{d−1}. It vanishes at a point of the other variables
/// iff p vanishes at some root z of K there (resultant up to a non-zero constant).
pub fn norm(p: &SPoly, k: &SPoly, z: usize) -> SPoly {
    let nv = p.nv;
    let dk = k.degree_in(z) as usize;
    assert!(dk >= 1);
    let (_, base) = p.divrem_in(k, z);
    let mut cols: Vec<Vec<SPoly>> = vec![];
    let mut cur = base;
    for c in 0..dk {
        if c > 0 {
            cur = cur.mul(&SPoly::var(nv, z)).divrem_in(k, z).1;
        }
        let co = cur.coeffs_in(z);
        cols.push((0..dk as u32).map(|i| co.get(&i).cloned().unwrap_or_else(|| SPoly::zero(nv))).collect());
    }
    // matrix rows = coefficient index, columns = basis element
    let m: Vec<Vec<SPoly>> = (0..dk).map(|i| (0..dk).map(|j| cols[j][i].clone()).collect()).collect();
    det(&m, nv)
}

/// Certify q(x, z, λ) ≠ 0 on the arc over ]0, x1] through its norm modulo K; returns (report json, proved).
fn on_arc_nonzero(q: &SPoly, k: &SPoly, x1: &Rational, pbox: &crate::poly::BoxDomain, r: &Rules) -> (Value, bool) {
    let nv = q.nv;
    let nr = norm(q, k, 1);
    if nr.is_zero() {
        return (
            json!({"outcome": "not_concluded", "why": "norm identically zero: vanishes on a whole branch of K"}),
            false,
        );
    }
    let e = nr.valuation_in(0);
    let red = nr.div_var_power(0, e);
    let keep: Vec<usize> = (0..nv).filter(|&i| i != 1).collect();
    let mut b = vec![(Rational::new(), x1.clone())];
    b.extend(pbox.iter().cloned());
    let s = strict_sign(&red, &keep, &b, r);
    let ok = s.proved();
    (json!({"x_power": e, "terms": red.t.len(), "sign": s.json()}), ok)
}

/// `chebyshev_abelian` command (CA-T3).
pub fn abelian_json(d: &Value) -> Result<Value, String> {
    let r = Rules::standard();
    let names = names_json(d, "vars")?; // ["x", params…]
    if names.is_empty() {
        return Err("chebyshev_abelian: vars = [x, params…]".into());
    }
    let np = names.len() - 1;
    let pbox = rational_box(&d["box"], np)?;
    let a0 = poly_json(&d["A"], &names)?;
    let fs0: Vec<SPoly> = d["f"]
        .as_array()
        .ok_or("chebyshev_abelian: \"f\" missing")?
        .iter()
        .map(|v| poly_json(v, &names))
        .collect::<Result<_, _>>()?;
    let n = fs0.len();
    if n == 0 || n > r.max_order {
        return Err(format!("chebyshev_abelian: between 1 and {} functions", r.max_order));
    }
    let bq = crate::input::q(&d["B"]).map_err(|e| format!("chebyshev_abelian: \"B\" (positive constant): {e}"))?;
    if bq.cmp0() != Ordering::Greater {
        return Err("chebyshev_abelian: B must be a positive constant".into());
    }
    let m = d["m"].as_u64().ok_or("chebyshev_abelian: \"m\"")? as i64;
    let s = d["s"].as_u64().ok_or("chebyshev_abelian: \"s\"")? as i64;
    if m < 1 || s < 1 {
        return Err("chebyshev_abelian: m, s ≥ 1".into());
    }
    if s <= m * (n as i64 - 2) {
        return Err(format!(
            "chebyshev_abelian: GMV theorem B needs s > m(n − 2) (s = {s}, m = {m}, n = {n}); raise s first"
        ));
    }
    let x1 = crate::input::q(&d["x1"])?;
    if x1.cmp0() != Ordering::Greater {
        return Err("chebyshev_abelian: x1 > 0".into());
    }
    // ring (x, z, λ)
    let nv = np + 2;
    let map_x: Vec<usize> = (0..=np).map(|i| if i == 0 { 0 } else { i + 1 }).collect();
    let map_z: Vec<usize> = (0..=np).map(|i| if i == 0 { 1 } else { i + 1 }).collect();
    let ax = a0.remap(nv, &map_x);
    let az = a0.remap(nv, &map_z);
    // A(0) = A'(0) = 0, A has its leading coefficient constant in x
    if !ax.subst(0, &Rational::new()).is_zero() || !ax.deriv(0).subst(0, &Rational::new()).is_zero() {
        return Err("chebyshev_abelian: A(0) = A′(0) = 0 required".into());
    }
    let lead = ax.coeffs_in(0).remove(&ax.degree_in(0)).and_then(|p| p.as_constant());
    if lead.is_none() || ax.degree_in(0) < 2 {
        return Err("chebyshev_abelian: A of degree ≥ 2 with a constant leading coefficient".into());
    }
    let mut parts = vec![];
    let mut ok = true;
    // A'(x)/x > 0 on [0, x1] × Π: minimum at 0, A increasing on ]0, x1]
    let a1x = ax.deriv(0).div_var_power(0, 1);
    let keep_x: Vec<usize> = (0..nv).filter(|&i| i != 1).collect();
    let mut bx = vec![(Rational::new(), x1.clone())];
    bx.extend(pbox.iter().cloned());
    let sa = strict_sign(&a1x, &keep_x, &bx, &r);
    if sa.proved() && sa.sign < 0 {
        return Err("chebyshev_abelian: A′(x)/x < 0: 0 is a maximum of A, not a centre".into());
    }
    ok &= sa.proved();
    parts.push(json!({"check": "A′(x)/x > 0 on [0, x1]", "result": sa.json()}));
    // K = (A(x) − A(z))/(x − z)
    let k = ax.sub(&az).div_by_difference(0, 1).ok_or("chebyshev_abelian: internal: A(x) − A(z) not divisible")?;
    // the arc is a graph over ]0, x1]: A'(z) ≠ 0 on it
    let apz = az.deriv(1);
    let (ja, oka) = on_arc_nonzero(&apz, &k, &x1, &pbox, &r);
    ok &= oka;
    parts.push(json!({"check": "A′(z) ≠ 0 on the involution arc over ]0, x1]", "result": ja}));
    // ψ_i
    let apx = ax.deriv(0);
    let mut psi = vec![];
    for f in &fs0 {
        let fx = f.remap(nv, &map_x);
        let fz = f.remap(nv, &map_z);
        let num = fx.mul(&apz).sub(&fz.mul(&apx));
        psi.push(num.div_by_difference(0, 1).ok_or("chebyshev_abelian: internal: balance not divisible by x − z")?);
    }
    // derivation along the arc on numerators N / A'(z)^q : D(N a^{-q}) = [a(a N_x + A'(x) N_z) − q N A''(z) A'(x)] / a^{q+2}
    let app_z = apz.deriv(1);
    let step = |num: &SPoly, q: u32| -> SPoly {
        let inner = apz.mul(&num.deriv(0)).add(&apx.mul(&num.deriv(1)));
        let t1 = apz.mul(&inner);
        let t2 = num.mul(&app_z).mul(&apx).scale(&Rational::from(q));
        t1.sub(&t2)
    };
    let table: Vec<Vec<SPoly>> = psi
        .iter()
        .map(|p| {
            let mut row = vec![p.clone()];
            for j in 1..n {
                let prev = row[j - 1].clone();
                row.push(step(&prev, 2 * (j as u32 - 1)));
            }
            row
        })
        .collect();
    for kk in 0..n {
        let mm: Vec<Vec<SPoly>> = (0..=kk).map(|i| table[i][..=kk].to_vec()).collect();
        let w = det(&mm, nv);
        if w.is_zero() {
            ok = false;
            parts.push(json!({"k": kk, "outcome": "false", "why": "Wronskian of the balances identically zero"}));
            continue;
        }
        let (jw, okw) = on_arc_nonzero(&w, &k, &x1, &pbox, &r);
        ok &= okw;
        parts.push(json!({"k": kk, "wronskian_terms": w.t.len(), "result": jw}));
    }
    let h1 = super::display(&a0.compose(0, &SPoly::constant(names.len(), x1.clone())), &names);
    let statement = format!(
        "(I_0, …, I_{}) is an ECT system on ]0, h1[, h1 = A(x1) = {h1}, for every parameter in the box: a non-zero \
         combination Σ c_i I_i has at most {} zeros there, with multiplicity (CA-T3; Grau–Mañosas–Villadelprat th. B, \
         cited; s > m(n − 2) checked)",
        n - 1,
        n - 1
    );
    Ok(json!({"outcome": if ok { "proved" } else { "not_concluded" }, "statement": statement,
              "rules": {"depth": r.depth, "exact_depth": r.exact_depth}, "parts": parts}))
}
