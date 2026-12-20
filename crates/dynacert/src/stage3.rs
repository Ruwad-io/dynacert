//! Stage 3 of the completeness theory (pistes/completude-g/THEORIE-COMPLETUDE.md §12): recreate a margin where
//! there is none, for any equation. Generic tools only; no equation name appears here (examples are tests in
//! `tests/stage3.rs`).
//! - `monomials`: exact tensor polynomial -> sparse monomials (input format of the witness judges of `witness`);
//! - `blow_up` (gesture 1): family blow-up v_i = c_i + k_i s^{w_i} y_i, then exact division of each equation by
//!   the largest power of s that divides it (the margin reappears at the leading order in s);
//! - `fold` (gestures 2 + 3): certified fold (double zero) of a scalar F(x, λ): Krawczyk on (F, ∂_x F) in (x, λ),
//!   plus interval signs of ∂_x² F and ∂_λ F on the box (non-degeneracy and transversality, E3-3 (a));
//! - `branch` (gesture 3 with an interval parameter): parametric Krawczyk; if K(B, P) ⊂ int B, then for **every**
//!   parameter value in P the system has exactly one zero in B.
//! Trust boundary: the preconditioner, the centre m and the radius are proposer data; the judges only do +, −, × in
//! outward-rounded intervals (`Iv`) on exact rational inputs. Written 20 Dec. 2026 (completeness thread);
//! statements: AI proof, reviewed by an AI referee, not by a human.
use crate::algebra::{self, P};
use crate::arith::{Iv, Num};
use crate::witness::{self, IvGrad, KrawczykReport, Sparse, SparseSystem};
use rug::Rational;
use std::collections::HashMap;

/// Fixed-scale internal settings (zero-settings rule).
#[derive(Clone, Debug)]
pub struct Rules {
    /// radius ladder for the parametric Krawczyk test, as multiples of |Y F(m, P)|_∞ (geometric, ratio 4, as in
    /// `witness::Rules::factors_r`)
    pub factors_r: Vec<u32>,
    /// absolute floor of the radius, 2^-40: below it the outward rounding of doubles dominates
    pub floor_r_log2: u32,
}

impl Rules {
    pub fn standard() -> Self {
        Rules { factors_r: vec![2, 8, 32, 128, 512], floor_r_log2: 40 }
    }
}

fn multi(idx: usize, deg: &[usize]) -> Vec<usize> {
    let mut r = idx;
    let mut e = vec![0; deg.len()];
    for i in (0..deg.len()).rev() {
        e[i] = r % (deg[i] + 1);
        r /= deg[i] + 1;
    }
    e
}

/// Non-zero monomials (exponents, coefficient) of an exact tensor polynomial.
pub fn monomials(p: &P) -> Vec<(Vec<usize>, Rational)> {
    p.c.iter()
        .enumerate()
        .filter(|(_, c)| c.cmp0() != std::cmp::Ordering::Equal)
        .map(|(i, c)| (multi(i, &p.deg), c.clone()))
        .collect()
}

/// Sparse form (format of `witness`).
pub fn sparse(p: &P) -> Sparse {
    Sparse {
        n: p.deg.len(),
        mon: monomials(p).into_iter().map(|(e, c)| (e.into_iter().map(|k| k as u32).collect(), c)).collect(),
    }
}

/// Substitution of one old variable in a family blow-up: v = c + k · s^w · y, with y a new variable if `keep`,
/// or v = c + k · s^w (the variable is absorbed into s, typically a parameter λ = λ₀ ± s^q).
#[derive(Clone, Debug)]
pub struct Substitution {
    pub c: Rational,
    pub k: Rational,
    pub w: usize,
    pub keep: bool,
}

/// Result of `blow_up`: equations in the new variables (kept y's in order, then s last) and the power of s removed
/// from each equation.
#[derive(Clone, Debug)]
pub struct BlowUp {
    pub equations: Vec<P>,
    pub powers: Vec<usize>,
}

/// Gesture 1: family blow-up followed by exact division. Each equation is divided by the largest power of s that
/// divides it exactly (no truncation: the quotient is an exact polynomial).
pub fn blow_up(eqs: &[P], subs: &[Substitution]) -> BlowUp {
    let nold = subs.len();
    assert!(eqs.iter().all(|p| p.deg.len() == nold), "one substitution per variable");
    let nkept = subs.iter().filter(|s| s.keep).count();
    let nv = nkept + 1;
    let s_var = algebra::variable(nv, nkept);
    let mut phi = Vec::with_capacity(nold);
    let mut j = 0;
    for sb in subs {
        let mut t = algebra::constant(nv, sb.k.clone());
        for _ in 0..sb.w {
            t = algebra::product_(&t, &s_var);
        }
        if sb.keep {
            t = algebra::product_(&t, &algebra::variable(nv, j));
            j += 1;
        }
        phi.push(algebra::compact(&algebra::sum_(&t, &algebra::constant(nv, sb.c.clone()))));
    }
    let mut cache = HashMap::new();
    let mut equations = vec![];
    let mut powers = vec![];
    for p in eqs {
        let q = algebra::compound(&monomials(p), &phi, &mut cache);
        let mon = monomials(&q);
        let m = mon.iter().map(|(e, _)| e[nkept]).min().unwrap_or(0);
        let mut deg = q.deg.clone();
        deg[nkept] -= m.min(deg[nkept]);
        let shifted: Vec<(Vec<usize>, Rational)> = mon
            .into_iter()
            .map(|(mut e, c)| {
                e[nkept] -= m;
                (e, c)
            })
            .collect();
        equations.push(algebra::compact(&P::from_monomials(deg, &shifted)));
        powers.push(m);
    }
    BlowUp { equations, powers }
}

/// Gestures 2 + 3: certified fold of a scalar F(x, λ) (two variables, x index `ix`, λ index `il`). The extended
/// system (F, ∂_x F) = 0 has a unique zero in the box returned by Krawczyk; the report's `signs` are the interval
/// signs of ∂_x² F (non-degenerate double zero) and ∂_λ F (transversal unfolding) on that box.
pub fn fold(f: &P, ix: usize, il: usize, m: &[Rational]) -> Result<KrawczykReport, String> {
    if f.deg.len() != 2 || ix == il || ix > 1 || il > 1 {
        return Err("fold: F(x, λ) with two variables expected (fix the other parameters with algebra::fixed)".into());
    }
    let fx = algebra::derivative(f, ix);
    let sys = SparseSystem(vec![sparse(f), sparse(&fx)]);
    let signs = vec![sparse(&algebra::derivative(&fx, ix)), sparse(&algebra::derivative(f, il))];
    witness::krawczyk(&sys, m, None, None, &signs, &witness::Rules::standard())
}

/// Report of the parametric Krawczyk test.
#[derive(Clone, Debug)]
pub struct BranchReport {
    /// true: for every parameter value in P, exactly one zero in B = m + [−r, r]ⁿ
    pub proved: bool,
    pub k: Vec<Iv>,
    pub r: Vec<Rational>,
}

fn iv_q(q: &Rational) -> Iv {
    Iv::from_q(q)
}

fn hull(lo: &Rational, hi: &Rational) -> Iv {
    Iv { lo: Iv::from_q(lo).lo, hi: Iv::from_q(hi).hi }
}

fn evaluate_all(sys: &[Sparse], x: &[Iv]) -> Vec<IvGrad> {
    sys.iter().map(|p| p.evaluate(x)).collect()
}

/// One parametric Krawczyk test: K(B, P) = m − Y F(m, P) + (I − Y J_x(B, P)) (B − m) ⊂ int B.
pub fn branch_test(
    sys: &[Sparse],
    m: &[Rational],
    r: &[Rational],
    params: &[(Rational, Rational)],
    y: &[Vec<f64>],
) -> BranchReport {
    let n = m.len();
    let pv: Vec<Iv> = params.iter().map(|(a, b)| hull(a, b)).collect();
    let mut xm: Vec<Iv> = m.iter().map(iv_q).collect();
    xm.extend(pv.iter().copied());
    let fm: Vec<Iv> = evaluate_all(sys, &xm).into_iter().map(|g| g.v).collect();
    let bq: Vec<(Rational, Rational)> =
        m.iter().zip(r).map(|(mi, ri)| (Rational::from(mi - ri), Rational::from(mi + ri))).collect();
    let mut xb: Vec<Iv> = bq.iter().map(|(lo, hi)| hull(lo, hi)).collect();
    xb.extend(pv.iter().copied());
    let jb: Vec<Vec<Iv>> = evaluate_all(sys, &xb).into_iter().map(|g| g.d[..n].to_vec()).collect();
    let yi: Vec<Vec<Iv>> = y.iter().map(|row| row.iter().map(|v| Iv { lo: *v, hi: *v }).collect()).collect();
    let dm: Vec<Iv> = r
        .iter()
        .map(|ri| {
            let h = iv_q(ri).hi;
            Iv { lo: -h, hi: h }
        })
        .collect();
    let mut k = Vec::with_capacity(n);
    for i in 0..n {
        let mut acc = iv_q(&m[i]);
        for j in 0..n {
            acc = acc.sub(&yi[i][j].mul(&fm[j]));
        }
        for j in 0..n {
            let mut c = if i == j { Iv { lo: 1.0, hi: 1.0 } } else { Iv::zero() };
            for l in 0..n {
                c = c.sub(&yi[i][l].mul(&jb[l][j]));
            }
            acc = acc.add(&c.mul(&dm[j]));
        }
        k.push(acc);
    }
    let proved = k
        .iter()
        .zip(&bq)
        .all(|(ki, (lo, hi))| Rational::from_f64(ki.lo).unwrap() > *lo && Rational::from_f64(ki.hi).unwrap() < *hi);
    BranchReport { proved, k, r: r.to_vec() }
}

/// Gesture 3 with an interval parameter: `eqs` has n unknowns followed by the parameters; `m` is the proposer's
/// centre (n values). The preconditioner is the float inverse of J_x at (m, mid P); the radius follows the fixed
/// ladder of `Rules`. Proposer data are untrusted; the judge is `branch_test`.
pub fn branch(
    eqs: &[P],
    m: &[Rational],
    params: &[(Rational, Rational)],
    rules: &Rules,
) -> Result<BranchReport, String> {
    let n = m.len();
    let sys: Vec<Sparse> = eqs.iter().map(sparse).collect();
    if sys.len() != n || sys.iter().any(|p| p.n != n + params.len()) {
        return Err("branch: n equations in n unknowns plus parameters expected".into());
    }
    let mut xc: Vec<Iv> = m.iter().map(iv_q).collect();
    for (a, b) in params {
        xc.push(iv_q(&(Rational::from(a + b) / 2u32)));
    }
    let ev = evaluate_all(&sys, &xc);
    let jm: Vec<Vec<f64>> = ev.iter().map(|g| g.d[..n].iter().map(|d| 0.5 * (d.lo + d.hi)).collect()).collect();
    let y = witness::float_inverse(&jm).ok_or("singular Jacobian at the proposed centre")?;
    // size of the Newton step over the whole parameter box
    let mut xp: Vec<Iv> = m.iter().map(iv_q).collect();
    xp.extend(params.iter().map(|(a, b)| hull(a, b)));
    let fm: Vec<Iv> = evaluate_all(&sys, &xp).into_iter().map(|g| g.v).collect();
    let step = (0..n)
        .map(|i| (0..n).map(|j| y[i][j].abs() * fm[j].lo.abs().max(fm[j].hi.abs())).sum::<f64>())
        .fold(0.0, f64::max);
    let base = step.max(2f64.powi(-(rules.floor_r_log2 as i32)));
    let mut last = None;
    for f in &rules.factors_r {
        let rv = vec![Rational::from_f64(base * *f as f64).unwrap(); n];
        let rap = branch_test(&sys, m, &rv, params, &y);
        if rap.proved {
            return Ok(rap);
        }
        last = Some(rap);
    }
    Ok(last.unwrap())
}
