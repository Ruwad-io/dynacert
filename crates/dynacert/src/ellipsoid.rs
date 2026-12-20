//! Invariant ellipsoid around an attracting equilibrium of a quadratic polynomial field, exact certificate
//! (pistes/pont-mesures-tubes/THEORIE-PONT.md §8: the "measure side" of the Lorenz bench, no passage leaves the zone).
//!
//! Field V of degree ≤ 2 on ℝⁿ, rational centre c (an approximation of the equilibrium). With e = x − c,
//! V(c + e) = δ + A e + R(e), R_i(e) = eᵀ H_i e. For L(e) = eᵀ P e:
//!
//!   −L_V L = eᵀ (N − M(e)) e − 2 eᵀ P δ,   N = −(AᵀP + PA),   M(e) = Σ_a e_a K_a,   K_a = 2 Σ_i P_{ai} H_i.
//!
//! M is linear in e, so {e : N − M(e) − νI ≻ 0} is convex: it holds on the box Π [−b_a, b_a] as soon as it holds at its
//! 2ⁿ vertices (exact Cholesky). On E = {L ≤ ℓ}, |e_a| ≤ (ℓ (P⁻¹)_aa)^{1/2} ≤ b_a, the bound (P⁻¹)_aa ≤ π_a being
//! certified by the Schur complement P − e_a e_aᵀ/π_a ≻ 0. The residual δ only matters inside the ball of radius
//! r_in = 2 Λ |δ| / ν (Λ ≥ λ_max(P)), and the boundary of E lies outside it (ℓ > Λ r_in²). Hence L_V L < 0 on ∂E and
//! E is positively invariant. Everything after the floating-point choice of P is exact (rationals).
//!
//! Search layer, with fixed rules (REGLES-CODE §2): P solves AᵀP + PA = −Q for Q in a fixed list (I, I + 2 e_i e_iᵀ,
//! 3I − 2 e_i e_iᵀ), rounded to 2^-bits; the level ℓ is the largest one found by bisection; the certificate with the
//! largest volume ℓ^{n/2} det(P)^{-1/2} is returned.
//! Written on 2026-12-20 (port of the bench script lyap_cplus2.py).
use rug::Rational;
use serde_json::{json, Value};

/// Fixed settings (REGLES-CODE §2).
#[derive(Clone, Debug)]
pub struct Rules {
    /// dyadic rounding of P: 2^-bits
    pub bits: u32,
    /// bisection steps for the eigenvalue bounds and for the level
    pub steps: usize,
}
impl Rules {
    pub fn standard() -> Self {
        Rules { bits: 30, steps: 40 }
    }
}

type Mat = Vec<Vec<Rational>>;

fn dyadic(x: f64, bits: u32) -> Rational {
    let s = (x * 2f64.powi(bits as i32)).round();
    Rational::from((rug::Integer::from_f64(s).expect("finite"), rug::Integer::from(1u32) << bits))
}

/// Exact positive definiteness (Gaussian elimination without pivoting = Cholesky test).
pub fn posdef(m: &Mat) -> bool {
    let n = m.len();
    let mut a = m.clone();
    for k in 0..n {
        if a[k][k] <= 0 {
            return false;
        }
        for i in k + 1..n {
            let f = Rational::from(&a[i][k] / &a[k][k]);
            for j in k..n {
                let t = Rational::from(&f * &a[k][j]);
                a[i][j] -= t;
            }
        }
    }
    true
}

fn shift(m: &Mat, t: &Rational) -> Mat {
    let mut a = m.clone();
    for (i, row) in a.iter_mut().enumerate() {
        row[i] -= t;
    }
    a
}

/// Certified lower bound of λ_min(m) (0 if m is not positive definite).
fn lam_low(m: &Mat, hi: f64, steps: usize) -> Rational {
    if !posdef(m) {
        return Rational::new();
    }
    let (mut lo, mut hi) = (Rational::new(), dyadic(hi, 0) + 1u32);
    for _ in 0..steps {
        let mid = Rational::from(&lo + &hi) / 2u32;
        if posdef(&shift(m, &mid)) {
            lo = mid
        } else {
            hi = mid
        }
    }
    lo
}

/// Certified upper bound of λ_max(m).
fn lam_high(m: &Mat, hi: f64, steps: usize) -> Rational {
    let neg: Mat = m.iter().map(|r| r.iter().map(|x| Rational::from(-x)).collect()).collect();
    let (mut lo, mut hi) = (Rational::new(), dyadic(hi, 0) + 1u32);
    for _ in 0..steps {
        let mid = Rational::from(&lo + &hi) / 2u32;
        // mid·I − m ≻ 0  ⟺  −m + mid I ≻ 0
        if posdef(&shift(&neg, &Rational::from(-&mid))) {
            hi = mid
        } else {
            lo = mid
        }
    }
    hi
}

/// Rational upper bound of √x (x ≥ 0).
fn sqrt_up(x: &Rational) -> Rational {
    let mut b = dyadic(x.to_f64().sqrt() * (1.0 + 1e-12) + 1e-300, 60);
    while Rational::from(&b * &b) < *x {
        b *= Rational::from((1001, 1000));
    }
    b
}

/// Quadratic field split at c: δ = V(c), A = DV(c), H_i (symmetric) with R_i(e) = eᵀ H_i e.
fn split(f: &crate::input::Field, c: &[Rational]) -> Result<(Vec<Rational>, Mat, Vec<Mat>), String> {
    let n = c.len();
    let mut delta = vec![Rational::new(); n];
    let mut a = vec![vec![Rational::new(); n]; n];
    let mut h = vec![vec![vec![Rational::new(); n]; n]; n];
    for (i, comp) in f.iter().enumerate() {
        for (e, coef) in comp {
            let deg: usize = e.iter().sum();
            if deg > 2 {
                return Err("ellipsoid_trap: field of degree ≤ 2 required".into());
            }
            // expand coef · Π (c_k + e_k)^{e_k}
            let vars: Vec<usize> = e.iter().enumerate().flat_map(|(k, &p)| std::iter::repeat_n(k, p)).collect();
            match vars.len() {
                0 => delta[i] += coef,
                1 => {
                    delta[i] += Rational::from(coef * &c[vars[0]]);
                    a[i][vars[0]] += coef;
                }
                _ => {
                    let (p, q) = (vars[0], vars[1]);
                    delta[i] += Rational::from(coef * &c[p]) * &c[q];
                    a[i][p] += Rational::from(coef * &c[q]);
                    a[i][q] += Rational::from(coef * &c[p]);
                    let half = Rational::from(coef / 2u32);
                    h[i][p][q] += &half;
                    h[i][q][p] += &half;
                }
            }
        }
    }
    Ok((delta, a, h))
}

/// Real Lyapunov solve AᵀP + PA = −Q (floating point, search layer).
fn lyapunov(a: &[Vec<f64>], q: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let mut k = nalgebra::DMatrix::<f64>::zeros(n * n, n * n);
    // unknown P_{ij} at index i·n + j; equation (i, j): Σ_k A_ki P_kj + P_ik A_kj = −Q_ij
    for i in 0..n {
        for j in 0..n {
            for kk in 0..n {
                k[(i * n + j, kk * n + j)] += a[kk][i];
                k[(i * n + j, i * n + kk)] += a[kk][j];
            }
        }
    }
    let rhs = nalgebra::DVector::<f64>::from_iterator(n * n, (0..n * n).map(|t| -q[t / n][t % n]));
    let sol = k.lu().solve(&rhs)?;
    Some((0..n).map(|i| (0..n).map(|j| sol[i * n + j]).collect()).collect())
}

/// One candidate: exact certificate for the weight q, or None.
fn certify(a: &Mat, h: &[Mat], delta: &[Rational], q: &[Vec<f64>], r: &Rules) -> Option<(Mat, Rational, Value, f64)> {
    let n = a.len();
    let af: Vec<Vec<f64>> = a.iter().map(|row| row.iter().map(|x| x.to_f64()).collect()).collect();
    let pf = lyapunov(&af, q)?;
    let mut p: Mat = (0..n).map(|i| (0..n).map(|j| dyadic(0.5 * (pf[i][j] + pf[j][i]), r.bits)).collect()).collect();
    for i in 0..n {
        for j in 0..i {
            p[i][j] = p[j][i].clone();
        }
    }
    if !posdef(&p) {
        return None;
    }
    let pmax = pf.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs())) * n as f64;
    // N = −(AᵀP + PA)
    let nm: Mat = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    let mut s = Rational::new();
                    for k in 0..n {
                        s -= Rational::from(&a[k][i] * &p[k][j]) + Rational::from(&p[i][k] * &a[k][j]);
                    }
                    s
                })
                .collect()
        })
        .collect();
    let nmax = nm.iter().flatten().fold(0.0f64, |m, x| m.max(x.to_f64().abs())) * n as f64;
    let nu = lam_low(&nm, nmax, r.steps) / 2u32;
    if nu <= 0 {
        return None;
    }
    // K_a = 2 Σ_i P_ai H_i
    let ka: Vec<Mat> = (0..n)
        .map(|aa| {
            (0..n)
                .map(|x| {
                    (0..n)
                        .map(|y| {
                            let mut s = Rational::new();
                            for i in 0..n {
                                s += Rational::from(&p[aa][i] * &h[i][x][y]);
                            }
                            s * 2u32
                        })
                        .collect()
                })
                .collect()
        })
        .collect();
    // π_a ≥ (P⁻¹)_aa, certified by P − e_a e_aᵀ / π_a ≻ 0
    let pfl = nalgebra::DMatrix::<f64>::from_fn(n, n, |i, j| p[i][j].to_f64());
    let pinv = pfl.clone().try_inverse()?;
    let mut pi = vec![];
    for aa in 0..n {
        let mut v = dyadic(pinv[(aa, aa)] * 1.001, 40);
        let mut ok = false;
        for _ in 0..20 {
            let mut m = p.clone();
            m[aa][aa] -= Rational::from(1 / &v);
            if posdef(&m) {
                ok = true;
                break;
            }
            v *= 2u32;
        }
        if !ok {
            return None;
        }
        pi.push(v);
    }
    let check = |level: &Rational| -> bool {
        let b: Vec<Rational> = pi.iter().map(|x| sqrt_up(&Rational::from(level * x))).collect();
        (0..(1usize << n)).all(|mask| {
            let mut m = shift(&nm, &nu);
            for (aa, kmat) in ka.iter().enumerate() {
                let s = if mask >> aa & 1 == 1 { b[aa].clone() } else { Rational::from(-&b[aa]) };
                for x in 0..n {
                    for y in 0..n {
                        m[x][y] -= Rational::from(&s * &kmat[x][y]);
                    }
                }
            }
            posdef(&m)
        })
    };
    // level: bisection on a doubling scale, then linear
    let mut lo = Rational::new();
    let mut hi = Rational::from((1, 1u32 << 20));
    let mut guard = 0;
    while check(&hi) && guard < 80 {
        lo = hi.clone();
        hi *= 2u32;
        guard += 1;
    }
    if lo == 0 && !check(&Rational::from((1, 1u64 << 40))) {
        return None;
    }
    if lo == 0 {
        lo = Rational::from((1, 1u64 << 40));
    }
    for _ in 0..r.steps {
        let mid = Rational::from(&lo + &hi) / 2u32;
        if check(&mid) {
            lo = mid
        } else {
            hi = mid
        }
    }
    let level = lo;
    // residual δ
    let big_l = lam_high(&p, pmax, r.steps);
    let d2: Rational = delta.iter().map(|x| Rational::from(x * x)).sum();
    let dn = sqrt_up(&d2);
    let r_in = Rational::from(&big_l * &dn) * 2u32 / &nu;
    if Rational::from(&big_l * &r_in) * &r_in >= level {
        return None;
    }
    let det = pfl.determinant();
    let vol = level.to_f64().powf(n as f64 / 2.0) / det.sqrt();
    let rep = json!({"nu": nu.to_string(), "Lambda": big_l.to_string(), "delta_bound": dn.to_string(),
                     "r_in": r_in.to_string(), "pinv_diag_bounds": pi.iter().map(|x| x.to_string()).collect::<Vec<_>>(),
                     "Q": q});
    Some((p, level, rep, vol))
}

/// JSON command `ellipsoid_trap`: {n, field (degree ≤ 2), center: [rationals]} → {ok, region: {center, P, level}, ...}.
/// `region` can be passed as is as the `target` of `passage_tube`.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let r = Rules::standard();
    let n = d["n"].as_u64().ok_or("n missing")? as usize;
    let f = crate::input::field(d, n)?;
    let c: Vec<Rational> =
        d["center"].as_array().ok_or("center missing")?.iter().map(crate::input::q).collect::<Result<_, _>>()?;
    if c.len() != n || f.len() != n {
        return Err("ellipsoid_trap: dimension".into());
    }
    let (delta, a, h) = split(&f, &c)?;
    let mut qs: Vec<Vec<Vec<f64>>> = vec![];
    let eye = |w: &dyn Fn(usize) -> f64| -> Vec<Vec<f64>> {
        (0..n).map(|i| (0..n).map(|j| if i == j { w(i) } else { 0.0 }).collect()).collect()
    };
    qs.push(eye(&|_| 1.0));
    for k in 0..n {
        qs.push(eye(&|i| if i == k { 3.0 } else { 1.0 }));
        qs.push(eye(&|i| if i == k { 1.0 } else { 3.0 }));
    }
    let best = qs
        .iter()
        .filter_map(|q| certify(&a, &h, &delta, q, &r))
        .max_by(|x, y| x.3.partial_cmp(&y.3).unwrap_or(std::cmp::Ordering::Equal));
    match best {
        None => Ok(
            json!({"ok": false, "why": "no weight Q gave a certificate (A not stable, or field not quadratic near c)"}),
        ),
        Some((p, level, rep, vol)) => Ok(json!({
            "ok": true,
            "region": {"center": c.iter().map(|x| x.to_string()).collect::<Vec<_>>(),
                       "P": p.iter().map(|row| row.iter().map(|x| x.to_string()).collect::<Vec<_>>()).collect::<Vec<_>>(),
                       "level": level.to_string()},
            "volume": vol, "certificate": rep,
            "rules": {"bits": r.bits, "steps": r.steps}})),
    }
}
