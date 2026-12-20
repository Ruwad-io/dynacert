//! Certified topological chaos of a natural Hamiltonian flow on one energy level: covering relations of the first
//! return map to a section of the level (THEORIE-YM §4, theorem YM-C; pistes/yang-mills-classique).
//!
//! Setting. H(q, p) = ½|p|² + V(q) on R^{2d}, V polynomial (checked exactly on the input), energy E (rational).
//! Section: hyperplane {a·(x − z₀) = 0} with a = (a_q, 0) (a configuration hyperplane), crossed with a·V = a_q·p > 0.
//! Chart of the section piece of the level: s ↦ x(s) = z₀ + W s + π(s) e, e = (0, a_q), W an n × (n − 2) matrix with
//! a·w = 0 and e not in span(W). Lemma YM-K (carte mécanique, THEORIE-YM §4): along e, H is a quadratic in π with
//! leading coefficient ½|a_q|² > 0 and ∂H/∂π = a·V, so the level meets each line {z₀ + W s + π e} at most once with
//! a·V > 0. The chart is therefore a homeomorphism from its domain onto Σ⁺_E = {a·(x − z₀) = 0, H = E, a·V > 0},
//! with inverse s = L(x − z₀), L the first n − 2 rows of [W | e | a]⁻¹ (exact rationals, then outward rounding).
//! π(S) on a box S of s: interval Newton on π ↦ H(x(s, π)) − E with ∂H/∂π = a·V(x) > 0 proved on the box.
//!
//! The return map in chart coordinates, F(s) = L(P(x(s)) − z₀), implements `learning_cover::CoverMap`: the judge
//! (interval images, bisection prover, disjointness, spectral radius) is the one of `learning_cover`, not a copy;
//! for u = 1 the edge test is (M) on the unstable faces and (S′) on the whole chart (|f₁| > 1 or |f₂| < 1,
//! theorem YM-H of THEORIE-YM: these imply the covering relation). F on a box:
//! `flow::section::first_return` from the box of x(S) (Lohner sets, first crossing with a·V > 0), DF on a box:
//! L · DP · (W + e ⊗ ∇_s π), ∇_s π = −(∇H·W)/(∇H·e). Every flight time enclosed during the judgement is recorded;
//! the bound on the flow entropy is log ρ / T_max (theorem YM-C: Abramov and the variational principle).
//!
//! Search (floating point, proves nothing): saddle fixed points of F by Newton from a grid of the input region,
//! a transverse homoclinic point by a sign change of the unstable coordinate of F^k along a fundamental segment of
//! the local unstable manifold, then a box around the saddle and charts along the excursion of the homoclinic
//! orbit (`homoclinic_certificate`), with the graph 0 → 0, 0 → 1 → … → m → 0; a floating-point screen of every
//! edge before the interval judge. No equation name in this file; tests in tests/.
//!
//! Written on 2026-12-20 (thread "Yang–Mills chaos"); not yet reviewed.
use crate::arith::{Iv, Num};
use crate::flow::jet::{derive, div, eval, from_, monomials, pt};
use crate::flow::{first_return, without_panic, Field, Hyperplane, Issue, Set};
use crate::learning_cover::{self, eigen, Chart, CoverMap};
use rayon::prelude::*;
use rug::Rational;
use serde_json::{json, Value};
use std::sync::Mutex;

/// Fixed rules (REGLES-CODE §2); the report returns them.
#[derive(Clone, Debug)]
pub struct Rules {
    /// longest flight time accepted for one return (judge and search); beyond it the box is not concluded
    pub tmax: f64,
    /// Newton grid for the fixed points of F, per axis of the input region
    pub fixed_grid: usize,
    /// homoclinic search: iterates k = 1..=k_max of the fundamental segment, samples per segment
    pub k_max: usize,
    pub samples: usize,
    /// homoclinic search: start t₀ of the fundamental segment [t₀, |λ| t₀] of the local unstable manifold
    pub segment_start: f64,
    /// homoclinic search: the k-th image must land on the local stable line within this stable coordinate (the
    /// linear zone of the saddle; beyond it a zero unstable coordinate does not mean a point of W^s)
    pub stable_window: f64,
    /// largest unstable half-width of the box around the saddle (chart units); the radii themselves are read off
    /// the homoclinic orbit
    pub radius_max: f64,
    /// chart margin factors θ > 1 (as learning_cover)
    pub thetas: Vec<f64>,
    /// interval Newton for π: iterations, initial half-width
    pub newton_iterations: usize,
    pub newton_radius: f64,
    /// judge: bisection depth of one face or cube test (learning_cover::Rules::depth)
    pub depth: usize,
}

impl Rules {
    pub fn standard() -> Self {
        Rules {
            // radii: the judge must cut the charts into boxes of width ≈ 2·10⁻⁴ (wider boxes do not return within
            // one certified crossing on the x²y² test), so small charts keep the judge to minutes
            // the x²y² prototype (20 Dec. 2026): 99 % of returns at E = 1/2 take less than 272; the chain uses ≤ 20
            tmax: 60.0,
            fixed_grid: 16,
            k_max: 4,
            samples: 1000,
            // well inside the linear zone (|λ| t₀ ≈ 10⁻⁴ for |λ| ≈ 130)
            segment_start: 1e-6,
            stable_window: 0.02,
            radius_max: 0.003,
            thetas: vec![1.5, 1.2],
            newton_iterations: 30,
            newton_radius: 1e-6,
            depth: 12,
        }
    }
    fn to_json(&self) -> Value {
        json!({"tmax": self.tmax, "fixed_grid": self.fixed_grid, "k_max": self.k_max, "samples": self.samples,
               "radius_max": self.radius_max, "thetas": self.thetas, "newton_iterations": self.newton_iterations,
               "newton_radius": self.newton_radius, "stable_window": self.stable_window, "segment_start": self.segment_start, "depth": self.depth})
    }
}

type Poly = crate::poly::Poly<Iv>;

/// The return map of a natural Hamiltonian on one energy level, in chart coordinates.
pub struct EnergyReturn {
    n: usize,
    field: Field,
    h: Poly,
    grad: Vec<Poly>,
    energy: Iv,
    z0: Vec<f64>,
    /// n × k chart matrix (k = n − 2), e = (0, a_q)
    w: Vec<Vec<f64>>,
    e: Vec<f64>,
    plane: Hyperplane,
    /// k × n enclosure of the left inverse L (L W = I, L e = 0, L a = 0)
    l: Vec<Vec<Iv>>,
    rules: Rules,
    /// largest flight time enclosed so far (judge bookkeeping)
    t_max: Mutex<f64>,
    /// boxes on which the return was not concluded (judge bookkeeping)
    failures: Mutex<usize>,
    /// memo of `ret` by the bits of the box (eval_iv and jac_box_iv ask for the same box)
    memo: Mutex<std::collections::HashMap<Vec<u64>, Option<Ret>>>,
}

type Ret = (Vec<Iv>, Vec<Vec<Iv>>, Iv);

fn q_of(v: &Value) -> Result<Rational, String> {
    crate::input::q(v)
}
fn f64_exact(v: &Value, what: &str) -> Result<f64, String> {
    let q = q_of(v)?;
    let f = q.to_f64();
    if Rational::from_f64(f).as_ref() != Some(&q) {
        return Err(format!("return_cover: {what} entry {q} is not a double"));
    }
    Ok(f)
}
fn big() -> Iv {
    Iv { lo: -1e300, hi: 1e300 }
}

/// Exact inverse of a square rational matrix (Gauss–Jordan), None if singular.
fn inverse_q(m: &[Vec<Rational>]) -> Option<Vec<Vec<Rational>>> {
    let n = m.len();
    let mut a: Vec<Vec<Rational>> = (0..n)
        .map(|i| {
            let mut r = m[i].clone();
            r.extend((0..n).map(|j| Rational::from((i == j) as i64)));
            r
        })
        .collect();
    for col in 0..n {
        let piv = (col..n).find(|&r| a[r][col] != 0)?;
        a.swap(col, piv);
        let pv = a[col][col].clone();
        for x in a[col].iter_mut() {
            *x /= &pv;
        }
        for r in 0..n {
            if r != col && a[r][col] != 0 {
                let f = a[r][col].clone();
                for j in 0..2 * n {
                    let t = Rational::from(&f * &a[col][j]);
                    a[r][j] -= t;
                }
            }
        }
    }
    Some(a.into_iter().map(|r| r[n..].to_vec()).collect())
}

impl EnergyReturn {
    /// Reads and checks the problem (refusal = Err). Keys: "dof", "hamiltonian" (monomials [[exponents], "p/q"] in
    /// (q_1..q_d, p_1..p_d)), "energy", "section": {"a_q": [...], "origin": [...], "chart": [[column], ...]}.
    pub fn from_json(d: &Value, rules: Rules) -> Result<Self, String> {
        let dof = d["dof"].as_u64().ok_or("return_cover: dof missing")? as usize;
        if dof < 2 {
            return Err("return_cover: dof ≥ 2 required".into());
        }
        let n = 2 * dof;
        let mut mon_q: Vec<(Vec<usize>, Rational)> = vec![];
        for t in d["hamiltonian"].as_array().ok_or("return_cover: hamiltonian missing")? {
            let e: Vec<usize> = t[0]
                .as_array()
                .ok_or("return_cover: exponents")?
                .iter()
                .map(|x| x.as_u64().map(|v| v as usize).ok_or("return_cover: exponent"))
                .collect::<Result<_, _>>()?;
            if e.len() != n {
                return Err("return_cover: exponents must have 2·dof entries".into());
            }
            mon_q.push((e, q_of(&t[1])?));
        }
        // natural form, checked exactly: the momentum part is ½ Σ p_i², every other monomial is momentum-free
        let mut kinetic = vec![Rational::new(); dof];
        for (e, c) in &mon_q {
            let pdeg: usize = e[dof..].iter().sum();
            if pdeg == 0 {
                continue;
            }
            let k = (dof..n).find(|&i| e[i] == 2);
            match k {
                Some(k) if pdeg == 2 && e[..dof].iter().all(|&x| x == 0) => kinetic[k - dof] += c,
                _ => return Err("return_cover: H must be ½|p|² + V(q) (a momentum monomial is not ½ p_i²)".into()),
            }
        }
        if kinetic.iter().any(|c| *c != Rational::from((1, 2))) {
            return Err("return_cover: H must be ½|p|² + V(q) (kinetic coefficients)".into());
        }
        let mon: Vec<(Vec<usize>, Iv)> = mon_q.iter().map(|(e, c)| (e.clone(), Iv::from_q(c))).collect();
        let h = from_(n, &mon);
        let grad: Vec<Poly> = (0..n).map(|i| derive(&h, i)).collect();
        // V = J∇H: q' = ∂H/∂p, p' = −∂H/∂q
        let num: Vec<Poly> = (0..n)
            .map(|i| {
                if i < dof {
                    grad[i + dof].clone()
                } else {
                    let m: Vec<(Vec<usize>, Iv)> =
                        monomials(&grad[i - dof]).into_iter().map(|(e, c)| (e, c.neg())).collect();
                    from_(n, &m)
                }
            })
            .collect();
        let field = Field::rational(n, num, vec![None; n]);
        let energy_q = q_of(&d["energy"])?;
        if energy_q <= 0 {
            return Err("return_cover: energy > 0 required".into());
        }
        let sec = &d["section"];
        let aq: Vec<f64> = sec["a_q"]
            .as_array()
            .ok_or("return_cover: section.a_q missing")?
            .iter()
            .map(|v| f64_exact(v, "a_q"))
            .collect::<Result<_, _>>()?;
        let z0: Vec<f64> = sec["origin"]
            .as_array()
            .ok_or("return_cover: section.origin missing")?
            .iter()
            .map(|v| f64_exact(v, "origin"))
            .collect::<Result<_, _>>()?;
        let cols: Vec<Vec<f64>> = sec["chart"]
            .as_array()
            .ok_or("return_cover: section.chart missing")?
            .iter()
            .map(|c| {
                c.as_array()
                    .ok_or("return_cover: chart column".to_string())?
                    .iter()
                    .map(|v| f64_exact(v, "chart"))
                    .collect::<Result<Vec<f64>, String>>()
            })
            .collect::<Result<_, _>>()?;
        if aq.len() != dof || z0.len() != n || cols.len() != n - 2 || cols.iter().any(|c| c.len() != n) {
            return Err("return_cover: section dimensions (a_q: dof, origin: 2·dof, chart: 2·dof − 2 columns)".into());
        }
        let mut a = aq.clone();
        a.extend(vec![0.0; dof]);
        let mut e = vec![0.0; dof];
        e.extend(aq.iter());
        let qf = |x: f64| Rational::from_f64(x).unwrap();
        for c in &cols {
            let dot = (0..n).fold(Rational::new(), |s, i| s + qf(a[i]) * qf(c[i]));
            if dot != 0 {
                return Err("return_cover: a chart column is not in the hyperplane (a·w ≠ 0 exactly)".into());
            }
        }
        // [W | e | a] (n × n), exact inverse; L = its first n − 2 rows
        let m: Vec<Vec<Rational>> = (0..n)
            .map(|i| {
                let mut r: Vec<Rational> = cols.iter().map(|c| qf(c[i])).collect();
                r.push(qf(e[i]));
                r.push(qf(a[i]));
                r
            })
            .collect();
        let inv = inverse_q(&m).ok_or("return_cover: [W | e | a] is singular")?;
        let l: Vec<Vec<Iv>> = inv[..n - 2].iter().map(|r| r.iter().map(Iv::from_q).collect()).collect();
        let w: Vec<Vec<f64>> = (0..n).map(|i| cols.iter().map(|c| c[i]).collect()).collect();
        Ok(EnergyReturn {
            n,
            field,
            h,
            grad,
            energy: Iv::from_q(&energy_q),
            plane: Hyperplane { a, p0: z0.clone() },
            z0,
            w,
            e,
            l,
            rules,
            t_max: Mutex::new(0.0),
            failures: Mutex::new(0),
            memo: Mutex::new(std::collections::HashMap::new()),
        })
    }

    fn k(&self) -> usize {
        self.n - 2
    }

    /// z₀ + W s + π e on boxes
    fn point(&self, s: &[Iv], p: &Iv) -> Vec<Iv> {
        (0..self.n)
            .map(|i| {
                let ws = (0..self.k()).fold(Iv::zero(), |acc, j| acc.add(&pt(self.w[i][j]).mul(&s[j])));
                pt(self.z0[i]).add(&ws).add(&pt(self.e[i]).mul(p))
            })
            .collect()
    }
    fn dh_de(&self, x: &[Iv]) -> Iv {
        (0..self.n).fold(Iv::zero(), |acc, i| acc.add(&pt(self.e[i]).mul(&eval(&self.grad[i], x))))
    }

    /// Floating-point π at a point (Newton from the positive root of the quadratic), None outside the domain.
    fn pi_f(&self, s: &[f64]) -> Option<f64> {
        let sv: Vec<Iv> = s.iter().map(|&v| pt(v)).collect();
        let hm = |p: f64| -> (f64, f64) {
            let x = self.point(&sv, &pt(p));
            (eval(&self.h, &x).sub(&self.energy).mid(), self.dh_de(&x).mid())
        };
        // H(π) = c₀ + c₁π + c₂π², c₂ = ½|a_q|²: take the root with ∂H/∂π > 0
        let (h0, d0) = hm(0.0);
        let c2: f64 = 0.5 * self.e.iter().map(|x| x * x).sum::<f64>();
        let disc = d0 * d0 - 4.0 * c2 * h0;
        if disc <= 0.0 {
            return None;
        }
        let mut p = (-d0 + disc.sqrt()) / (2.0 * c2);
        for _ in 0..4 {
            let (hv, dv) = hm(p);
            p -= hv / dv;
        }
        Some(p)
    }

    /// Enclosure of π on a box S (interval Newton; requires ∂H/∂π > 0 on the box): None if not concluded.
    fn pi_iv(&self, s: &[Iv]) -> Option<Iv> {
        let sm: Vec<f64> = s.iter().map(|v| v.mid()).collect();
        let p0 = self.pi_f(&sm)?;
        let width = s.iter().map(|v| v.hi - v.lo).fold(0.0, f64::max);
        let mut r = self.rules.newton_radius + 4.0 * width;
        for _ in 0..8 {
            let mut pi = Iv { lo: p0 - r, hi: p0 + r };
            for _ in 0..self.rules.newton_iterations {
                let x = self.point(s, &pi);
                let d = self.dh_de(&x);
                if !(d.lo > 0.0) {
                    break;
                }
                let m = pi.mid();
                let hm = eval(&self.h, &self.point(s, &pt(m))).sub(&self.energy);
                let nn = pt(m).sub(&div(&hm, &d)?);
                if nn.lo > pi.lo && nn.hi < pi.hi {
                    // N(Π) ⊂ int Π: for every s in S, a unique root in Π, and it lies in N(Π)
                    let mut cur = nn;
                    for _ in 0..3 {
                        let x = self.point(s, &cur);
                        let d = self.dh_de(&x);
                        let mm = cur.mid();
                        let hmm = eval(&self.h, &self.point(s, &pt(mm))).sub(&self.energy);
                        let n2 = pt(mm).sub(&div(&hmm, &d)?);
                        cur = Iv { lo: cur.lo.max(n2.lo), hi: cur.hi.min(n2.hi) };
                    }
                    return Some(cur);
                }
                pi = Iv { lo: pi.lo.max(nn.lo), hi: pi.hi.min(nn.hi) };
                if pi.lo > pi.hi {
                    break;
                }
            }
            r *= 4.0;
        }
        None
    }

    /// x(S) as a box of R^n and ∇_s π over S (∇_s π = −(∇H·W)/(∇H·e), ∇H·e = a·V > 0).
    pub fn embed(&self, s: &[Iv]) -> Option<(Vec<Iv>, Vec<Iv>)> {
        let p = self.pi_iv(s)?;
        let x = self.point(s, &p);
        let g: Vec<Iv> = (0..self.n).map(|i| eval(&self.grad[i], &x)).collect();
        let he = (0..self.n).fold(Iv::zero(), |a, i| a.add(&pt(self.e[i]).mul(&g[i])));
        let dpi: Vec<Iv> = (0..self.k())
            .map(|j| {
                let hw = (0..self.n).fold(Iv::zero(), |a, i| a.add(&pt(self.w[i][j]).mul(&g[i])));
                div(&hw.neg(), &he)
            })
            .collect::<Option<_>>()?;
        Some((x, dpi))
    }

    /// First return of x(S): (F(S) enclosure, DF over S, flight time).
    /// The start set is a Lohner set c + B r thin across the chart: c = x(s_m) (s_m the centre of S), B = [w_j + e g_j
    /// | e | a] with g = ∇π(s_m) rounded to doubles, r = (S − s_m, ρ, 0) where ρ ∈ (∇π(S) − g)·(S − s_m) encloses
    /// π(s) − π(s_m) − g·(s − s_m) (mean value theorem). Then Dx(s) = B·Dr(s), Dr = [I ; (∇π(S) − g)ᵀ ; 0], and
    /// DF = L · (DP·B) · Dr, DP·B being the derivative returned by `first_return` for a Lohner set.
    fn ret(&self, s: &[Iv]) -> Option<Ret> {
        let key: Vec<u64> = s.iter().flat_map(|v| [v.lo.to_bits(), v.hi.to_bits()]).collect();
        if let Some(r) = self.memo.lock().unwrap().get(&key) {
            return r.clone();
        }
        let r = self.ret_raw(s);
        self.memo.lock().unwrap().insert(key, r.clone());
        r
    }

    fn ret_raw(&self, s: &[Iv]) -> Option<Ret> {
        let (n, k) = (self.n, self.k());
        let sm: Vec<Iv> = s.iter().map(|v| pt(v.mid())).collect();
        let (xm, gm) = self.embed(&sm)?;
        let (_, gs) = self.embed(s)?;
        // the Lohner start set takes B as exact: g is rounded to a multiple of 2⁻⁴⁰ (any g is allowed, ρ absorbs
        // ∇π − g) and every entry w + e·g is checked to be a float exactly; otherwise the box is refused
        let g: Vec<f64> = gm.iter().map(|v| (v.mid() * G_GRID).round() / G_GRID).collect();
        let exact = |x: f64| Rational::from_f64(x).expect("finite");
        let mut b: Vec<Vec<f64>> = Vec::with_capacity(n);
        for i in 0..n {
            let mut row = Vec::with_capacity(k + 2);
            for j in 0..k {
                let v = self.w[i][j] + self.e[i] * g[j];
                if !v.is_finite() || exact(v) != exact(self.w[i][j]) + exact(self.e[i]) * exact(g[j]) {
                    return None;
                }
                row.push(v);
            }
            row.push(self.e[i]);
            row.push(self.plane.a[i]);
            b.push(row);
        }
        let ds: Vec<Iv> = (0..k).map(|j| s[j].sub(&sm[j])).collect();
        let dg: Vec<Iv> = (0..k).map(|j| gs[j].sub(&pt(g[j]))).collect();
        let rho = (0..k).fold(Iv::zero(), |a, j| a.add(&dg[j].mul(&ds[j])));
        let mut r = ds.clone();
        r.push(rho);
        r.push(Iv::zero());
        let set = Set::Doubleton { center: xm, b, r };
        let tmax = pt(self.rules.tmax);
        let (enc, t) = without_panic(|| match first_return(&self.field, &set, &self.plane, &tmax) {
            Issue::Proved(v) => Some(v),
            Issue::NotConcluded(m) => {
                let _ = m;
                None
            }
        })?;
        let xe = match enc.end_ {
            Set::BoxDomain(bx) => bx,
            Set::Doubleton { .. } => return None,
        };
        let dpb = enc.dphi?;
        let fs: Vec<Iv> = (0..k)
            .map(|i| (0..n).fold(Iv::zero(), |a, j| a.add(&self.l[i][j].mul(&xe[j].sub(&pt(self.z0[j]))))))
            .collect();
        // Dr: rows 0..k identity, row k = (∇π(S) − g)ᵀ, row k + 1 = 0
        let dr = |m: usize, j: usize| -> Iv {
            if m < k {
                if m == j {
                    pt(1.0)
                } else {
                    Iv::zero()
                }
            } else if m == k {
                dg[j]
            } else {
                Iv::zero()
            }
        };
        let dx: Vec<Vec<Iv>> = (0..n)
            .map(|i| (0..k).map(|j| (0..n).fold(Iv::zero(), |a, m| a.add(&dpb[i][m].mul(&dr(m, j))))).collect())
            .collect();
        let df: Vec<Vec<Iv>> = (0..k)
            .map(|i| (0..k).map(|j| (0..n).fold(Iv::zero(), |a, m| a.add(&self.l[i][m].mul(&dx[m][j])))).collect())
            .collect();
        Some((fs, df, t))
    }

    fn record(&self, t: &Iv) {
        let mut m = self.t_max.lock().unwrap();
        if t.hi > *m {
            *m = t.hi;
        }
    }
    fn fail(&self) {
        *self.failures.lock().unwrap() += 1;
    }
    pub fn flight_time_bound(&self) -> f64 {
        *self.t_max.lock().unwrap()
    }
    fn reset(&self) {
        *self.t_max.lock().unwrap() = 0.0;
        *self.failures.lock().unwrap() = 0;
    }
}

impl CoverMap for EnergyReturn {
    fn dim(&self) -> usize {
        self.k()
    }
    fn eval_iv(&self, s: &[Iv]) -> Vec<Iv> {
        match self.ret(s) {
            Some((f, _, t)) => {
                self.record(&t);
                f
            }
            None => {
                self.fail();
                vec![big(); self.k()]
            }
        }
    }
    fn jac_box_iv(&self, s: &[Iv]) -> Vec<Vec<Iv>> {
        match self.ret(s) {
            Some((_, df, t)) => {
                self.record(&t);
                df
            }
            None => {
                self.fail();
                vec![vec![big(); self.k()]; self.k()]
            }
        }
    }
    fn step_f(&self, s: &[f64]) -> Vec<f64> {
        let sv: Vec<Iv> = s.iter().map(|&v| pt(v)).collect();
        match self.ret(&sv) {
            Some((f, _, _)) => f.iter().map(|v| v.mid()).collect(),
            None => vec![f64::NAN; self.k()],
        }
    }
    fn jac_f(&self, s: &[f64]) -> Vec<Vec<f64>> {
        let sv: Vec<Iv> = s.iter().map(|&v| pt(v)).collect();
        match self.ret(&sv) {
            Some((_, df, _)) => df.iter().map(|r| r.iter().map(|v| v.mid()).collect()).collect(),
            None => vec![vec![f64::NAN; self.k()]; self.k()],
        }
    }
}

/// Pieces per axis of the first cut of the square in the (S′) test (parallelism only: 8 × 8 pieces keep 4 to 16
/// cores busy; the verdict does not depend on it)
const SPLIT: usize = 8;
/// grid of the gradient g of π used in the Lohner start set (see `ret_raw`)
const G_GRID: f64 = 1_099_511_627_776.0; // 2⁴⁰

/// Covering test of one edge for one unstable direction (u = 1), Zgliczyński–Gidea 2004 (THEORIE-YM §4):
/// (M) on the faces ζ₁ = ±1, σ f₁ > 1 and −σ f₁ > 1 respectively (one sign σ);
/// (S′) on the whole square, |f₁| > 1 or |f₂| < 1 (the image avoids the entry set of the target; weaker than the
/// |f₂| < 1 everywhere of learning_cover, which a long image along the unstable manifold cannot satisfy).
/// Some(min margin) when proved.
pub fn edge_margin_u1<M: CoverMap>(map: &M, cv: &Chart, cw: &Chart, depth: usize) -> Option<f64> {
    if cv.u != 1 || cw.u != 1 || map.dim() != 2 {
        return None;
    }
    let ep = learning_cover::image_f(map, cv, cw, &[1.0, 0.0])[0];
    let em = learning_cover::image_f(map, cv, cw, &[-1.0, 0.0])[0];
    let sg = if ep >= em { 1.0 } else { -1.0 };
    let mut tests: Vec<(Vec<Iv>, Vec<usize>, usize)> = vec![];
    for side in [1.0, -1.0] {
        tests.push((vec![pt(side), Iv { lo: -1.0, hi: 1.0 }], vec![1], 0));
    }
    tests.push((vec![Iv { lo: -1.0, hi: 1.0 }; 2], vec![0, 1], 1));
    let margins: Vec<Option<f64>> = tests
        .par_iter()
        .map(|(z, free, kind)| {
            if *kind == 0 {
                let side = z[0].lo;
                learning_cover::prove(z.clone(), free, depth, &|zz: &[Iv]| {
                    let f = learning_cover::image(map, cv, cw, zz)[0];
                    if !(f.lo.is_finite() && f.hi.is_finite()) {
                        return None;
                    }
                    let m = if sg * side > 0.0 { f.lo - 1.0 } else { -1.0 - f.hi };
                    (m > 0.0).then_some(m)
                })
            } else {
                // the square is first cut into SPLIT² pieces judged in parallel (same verdict as one bisection)
                let pieces: Vec<Vec<Iv>> = (0..SPLIT * SPLIT)
                    .map(|i| {
                        let cut = |a: usize| Iv {
                            lo: -1.0 + 2.0 * a as f64 / SPLIT as f64,
                            hi: -1.0 + 2.0 * (a + 1) as f64 / SPLIT as f64,
                        };
                        vec![cut(i / SPLIT), cut(i % SPLIT)]
                    })
                    .collect();
                let _ = z;
                let res: Vec<Option<f64>> = pieces
                    .into_par_iter()
                    .map(|zp| {
                        learning_cover::prove(zp, free, depth, &|zz: &[Iv]| {
                            let f = learning_cover::image(map, cv, cw, zz);
                            if !f.iter().all(|v| v.lo.is_finite() && v.hi.is_finite()) {
                                return None;
                            }
                            let a = (f[0].lo - 1.0).max(-1.0 - f[0].hi);
                            let b = (1.0 - f[1].hi).min(f[1].lo + 1.0);
                            let m = a.max(b);
                            (m > 0.0).then_some(m)
                        })
                    })
                    .collect();
                res.into_iter().try_fold(f64::INFINITY, |a, m| Some(a.min(m?)))
            }
        })
        .collect();
    margins.into_iter().try_fold(f64::INFINITY, |a, m| Some(a.min(m?)))
}

/// Judge of a certificate: covering tests (M), (S′) of every edge, disjointness of the charts
/// (learning_cover::disjoint), spectral radius (exact Collatz–Wielandt lower bound), flight-time bound, and the
/// bounds log ρ (return map) and log ρ / T_max (flow).
pub fn judge(map: &EnergyReturn, charts: &[Chart], edges: &[(usize, usize)]) -> Value {
    map.reset();
    let margins: Vec<Option<f64>> =
        edges.iter().map(|&(v, w)| edge_margin_u1(map, &charts[v], &charts[w], map.rules.depth)).collect();
    let nv = charts.len();
    let mut dis = true;
    for i in 0..nv {
        for j in i + 1..nv {
            dis &= learning_cover::disjoint(&charts[i], &charts[j]);
        }
    }
    let mut adj = vec![vec![0usize; nv]; nv];
    for &(v, w) in edges {
        adj[v][w] = 1;
    }
    let (rho_min, _) = crate::analysis::collatz_wielandt(&adj);
    let t = map.flight_time_bound();
    let proved = dis && margins.iter().all(|m| m.is_some()) && rho_min > 1 && t > 0.0 && t.is_finite();
    let h = if proved { crate::analysis::graph_entropy_lower(&rho_min) } else { 0.0 };
    json!({"proved": proved, "edge_margins": margins, "disjoint": dis, "rho_min": rho_min.to_string(),
           "map_entropy_lower_bound": h, "flight_time_bound": t,
           // boxes whose return was not certified (the prover then cut them further)
           "returns_refused": *map.failures.lock().unwrap(),
           // h_top(flow) ≥ h_top(F|Λ) / T_max, rounded down
           "flow_entropy_lower_bound": if proved { (h / t.next_up()).next_down().max(0.0) } else { 0.0 }})
}

// ---------------------------------------------------------------------------------------------------------------
// Search (floating point, proves nothing)

fn dist(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum::<f64>().sqrt()
}

/// Saddle fixed points of F from a Newton grid of the region (k = 2 only).
/// Sorted by increasing flight time (the shortest returns are the least nonlinear charts).
pub fn saddles(map: &EnergyReturn, region: &[(f64, f64)]) -> Vec<(Vec<f64>, Vec<f64>, Vec<Vec<f64>>)> {
    let g = map.rules.fixed_grid;
    let seeds: Vec<Vec<f64>> = (0..g * g)
        .map(|i| {
            let (a, b) = (i / g, i % g);
            vec![
                region[0].0 + (region[0].1 - region[0].0) * (a as f64 + 0.5) / g as f64,
                region[1].0 + (region[1].1 - region[1].0) * (b as f64 + 0.5) / g as f64,
            ]
        })
        .collect();
    let sols: Vec<Vec<f64>> = seeds
        .par_iter()
        .filter_map(|s0| {
            let mut s = s0.clone();
            for _ in 0..40 {
                let f = map.step_f(&s);
                let r = [f[0] - s[0], f[1] - s[1]];
                if !(r[0].is_finite() && r[1].is_finite()) {
                    return None;
                }
                if r[0].abs() + r[1].abs() < 1e-12 {
                    return Some(s);
                }
                let j = map.jac_f(&s);
                let a = [[j[0][0] - 1.0, j[0][1]], [j[1][0], j[1][1] - 1.0]];
                let det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
                let d = [(a[1][1] * r[0] - a[0][1] * r[1]) / det, (-a[1][0] * r[0] + a[0][0] * r[1]) / det];
                let dn = (d[0] * d[0] + d[1] * d[1]).sqrt();
                let sc = if dn > 0.05 { 0.05 / dn } else { 1.0 };
                s[0] -= sc * d[0];
                s[1] -= sc * d[1];
            }
            None
        })
        .collect();
    let mut out: Vec<(Vec<f64>, Vec<f64>, Vec<Vec<f64>>)> = vec![];
    for s in sols {
        if out.iter().any(|(o, _, _)| dist(o, &s) < 1e-7) {
            continue;
        }
        if let Some((lams, vecs)) = eigen(&map.jac_f(&s)) {
            if lams[0].abs() > 1.0 && lams[1].abs() < 1.0 {
                out.push((s, lams, vecs));
            }
        }
    }
    let time = |z: &[f64]| -> f64 {
        let zv: Vec<Iv> = z.iter().map(|&v| pt(v)).collect();
        map.ret(&zv).map_or(f64::INFINITY, |r| r.2.hi)
    };
    out.sort_by(|a, b| time(&a.0).partial_cmp(&time(&b.0)).unwrap());
    out
}

/// Coordinates of z − z* in the eigenbasis (u, s).
fn eig_coords(vecs: &[Vec<f64>], d: &[f64]) -> [f64; 2] {
    let (a, b, c, dd) = (vecs[0][0], vecs[1][0], vecs[0][1], vecs[1][1]);
    let det = a * dd - b * c;
    [(dd * d[0] - b * d[1]) / det, (-c * d[0] + a * d[1]) / det]
}

/// Transverse homoclinic orbits of the saddle z*: points z₀ = z* + t v_u (t in a fundamental segment of the local
/// unstable manifold, both branches) whose k-th image has a zero unstable coordinate and a small stable one.
/// Returns orbits [z₀, …, z_k].
pub fn homoclinic_orbits(map: &EnergyReturn, zs: &[f64], lam: f64, vecs: &[Vec<f64>]) -> Vec<Vec<Vec<f64>>> {
    let ns = map.rules.samples;
    let mut found = vec![];
    for sign in [1.0, -1.0] {
        // fundamental segment [t₀, |λ| t₀], t₀ small enough that z₀ is well inside the linear zone
        let t0 = map.rules.segment_start;
        let ts: Vec<f64> = (0..=ns).map(|i| t0 * lam.abs().powf(i as f64 / ns as f64)).collect();
        for k in 1..=map.rules.k_max {
            let g = |t: f64| -> Option<[f64; 2]> {
                let mut z: Vec<f64> = (0..2).map(|i| zs[i] + sign * t * vecs[0][i]).collect();
                for _ in 0..k {
                    z = map.step_f(&z);
                    if !z.iter().all(|x| x.is_finite()) {
                        return None;
                    }
                }
                let d: Vec<f64> = (0..2).map(|i| z[i] - zs[i]).collect();
                Some(eig_coords(vecs, &d))
            };
            let vals: Vec<Option<[f64; 2]>> = ts.par_iter().map(|&t| g(t)).collect();
            for i in 0..ns {
                if let (Some(a), Some(b)) = (vals[i], vals[i + 1]) {
                    if a[0] * b[0] < 0.0 && a[1].abs().max(b[1].abs()) < map.rules.stable_window {
                        if let Some(t) = crate::orbits::brent(|t| g(t).map(|v| v[0]), ts[i], ts[i + 1], 1e-15) {
                            let mut orb = vec![(0..2).map(|j| zs[j] + sign * t * vecs[0][j]).collect::<Vec<f64>>()];
                            for _ in 0..k {
                                let z = map.step_f(orb.last().unwrap());
                                orb.push(z);
                            }
                            found.push(orb);
                        }
                    }
                }
            }
            if !found.is_empty() {
                break;
            }
        }
    }
    found
}

fn mat2_vec(m: &[Vec<f64>], v: [f64; 2]) -> [f64; 2] {
    [m[0][0] * v[0] + m[0][1] * v[1], m[1][0] * v[0] + m[1][1] * v[1]]
}
fn inv2(m: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    (det.abs() > 1e-300).then(|| vec![vec![m[1][1] / det, -m[0][1] / det], vec![-m[1][0] / det, m[0][0] / det]])
}

/// Charts and edges for one homoclinic orbit of the saddle z* (u = 1). Vertex 0 is the box
/// N₀ = z* + [r_u v_u | r_s v_s]; vertices 1..=m are the orbit points z_{e+1}, …, z_{x−1} between the last point z_e
/// inside N₀ and the first point z_x back inside it. Along the excursion the unstable columns are pushed forward
/// (u_{i+1} = DF(z_i) u_i / θ) and the stable ones pulled back (s_i = DF(z_i)⁻¹ s_{i+1} / θ), both shrunk to at most
/// r_u: then each middle edge maps columns onto columns (stretch θ along u, contraction 1/θ along s), and shrinking
/// keeps that. The first edge starts with N₀'s columns at z_e, the last ends on them at z_x; the radii come from the
/// orbit: z_e and z_x lie in the inner half of N₀, the excursion outside twice N₀, and the aspect r_s / r_u is twice
/// the slope (stable per unstable) with which the returning unstable column crosses N₀, at least 1.
/// Returns the charts, the edges and (r_u, r_s).
#[allow(clippy::type_complexity)]
pub fn homoclinic_certificate(
    map: &EnergyReturn,
    zs: &[f64],
    vecs: &[Vec<f64>],
    orb: &[Vec<f64>],
    th: f64,
) -> Option<(Vec<Chart>, Vec<(usize, usize)>, f64, f64)> {
    let mut orb = orb.to_vec();
    for _ in 0..2 {
        let z = map.step_f(orb.last()?);
        orb.push(z);
    }
    let co: Vec<[f64; 2]> = orb.iter().map(|z| eig_coords(vecs, &[z[0] - zs[0], z[1] - zs[1]])).collect();
    let norm = |v: [f64; 2]| (v[0] * v[0] + v[1] * v[1]).sqrt();
    let vu = [vecs[0][0], vecs[0][1]];
    let vs = [vecs[1][0], vecs[1][1]];
    let rmax = map.rules.radius_max;
    let mut best: Option<(f64, usize, usize, f64, f64)> = None;
    for e in 0..orb.len() {
        for x in e + 2..orb.len() {
            // slope of the returning unstable direction at z_x, in eigen-coordinates
            let mut d = mat2_vec(&map.jac_f(&orb[e]), vu);
            for z in &orb[e + 1..x] {
                d = mat2_vec(&map.jac_f(z), d);
            }
            let de = eig_coords(vecs, &d);
            if de[0] == 0.0 || !de[1].is_finite() {
                continue;
            }
            let rho = (2.0 * (de[1] / de[0]).abs()).max(1.0);
            let lo =
                [2.0 * co[e][0].abs(), 2.0 * co[x][0].abs(), 2.0 * co[e][1].abs() / rho, 2.0 * co[x][1].abs() / rho]
                    .into_iter()
                    .fold(0.0, f64::max);
            let hi = co[e + 1..x].iter().map(|c| (c[0].abs() / 2.0).max(c[1].abs() / (2.0 * rho))).fold(rmax, f64::min);
            if lo < hi && best.is_none_or(|b| hi / lo > b.0) {
                best = Some((hi / lo, e, x, (lo * hi).sqrt(), rho));
            }
        }
    }
    let (_, e, x, ru, rho) = best?;
    let rs = ru * rho;
    let m = x - e - 1;
    let shrink = |v: [f64; 2]| {
        let n = norm(v);
        if n > ru {
            [v[0] * ru / n, v[1] * ru / n]
        } else {
            v
        }
    };
    let mut u = vec![[0.0; 2]; m];
    let f = (ru - co[e][0].abs()) / th;
    let v = mat2_vec(&map.jac_f(&orb[e]), [f * vu[0], f * vu[1]]);
    u[0] = shrink(v);
    for i in 1..m {
        let v = mat2_vec(&map.jac_f(&orb[e + i]), u[i - 1]);
        u[i] = shrink([v[0] / th, v[1] / th]);
    }
    let mut st = vec![[0.0; 2]; m];
    let g = (rs - co[x][1].abs()) / th;
    let v = mat2_vec(&inv2(&map.jac_f(&orb[x - 1]))?, [g * vs[0], g * vs[1]]);
    st[m - 1] = shrink(v);
    for i in (0..m - 1).rev() {
        let v = mat2_vec(&inv2(&map.jac_f(&orb[e + 1 + i]))?, st[i + 1]);
        st[i] = shrink([v[0] / th, v[1] / th]);
    }
    let mut charts =
        vec![Chart::new(zs.to_vec(), vec![vec![ru * vu[0], rs * vs[0]], vec![ru * vu[1], rs * vs[1]]], 1)?];
    for i in 0..m {
        charts.push(Chart::new(orb[e + 1 + i].clone(), vec![vec![u[i][0], st[i][0]], vec![u[i][1], st[i][1]]], 1)?);
    }
    Some((charts, learning_cover::snap_back_edges(m - 1), ru, rs))
}

/// Floating-point screen of a certificate (search layer, proves nothing): (M) and (S′) at the points of a
/// SCREEN × SCREEN grid of every edge's square. Returns, per edge, the worst sampled margin.
pub fn screen(map: &EnergyReturn, charts: &[Chart], edges: &[(usize, usize)]) -> Vec<f64> {
    const SCREEN: usize = 9;
    edges
        .iter()
        .map(|&(v, w)| {
            let (cv, cw) = (&charts[v], &charts[w]);
            let grid: Vec<f64> = (0..SCREEN).map(|i| -1.0 + 2.0 * i as f64 / (SCREEN - 1) as f64).collect();
            let ep = learning_cover::image_f(map, cv, cw, &[1.0, 0.0])[0];
            let em = learning_cover::image_f(map, cv, cw, &[-1.0, 0.0])[0];
            let sg = if ep >= em { 1.0 } else { -1.0 };
            let pts: Vec<(f64, f64)> = grid.iter().flat_map(|&a| grid.iter().map(move |&b| (a, b))).collect();
            pts.par_iter()
                .map(|&(a, b)| {
                    let f = learning_cover::image_f(map, cv, cw, &[a, b]);
                    if !(f[0].is_finite() && f[1].is_finite()) {
                        return f64::NEG_INFINITY;
                    }
                    let s_prime = (f[0].abs() - 1.0).max(1.0 - f[1].abs());
                    if a.abs() == 1.0 {
                        s_prime.min(sg * a * f[0] - 1.0)
                    } else {
                        s_prime
                    }
                })
                .reduce(|| f64::INFINITY, f64::min)
        })
        .collect()
}

fn parse_edges(v: &Value) -> Result<Vec<(usize, usize)>, String> {
    v.as_array()
        .ok_or("return_cover: edges missing")?
        .iter()
        .map(|e| {
            Ok((
                e[0].as_u64().ok_or("return_cover: edge")? as usize,
                e[1].as_u64().ok_or("return_cover: edge")? as usize,
            ))
        })
        .collect()
}

/// JSON entry point: task "verify" (charts, edges) or "search" (region).
pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard();
    let map = EnergyReturn::from_json(d, rules.clone())?;
    let report = |charts: &[Chart], edges: &[(usize, usize)], extra: Value| -> Value {
        let rep = judge(&map, charts, edges);
        json!({"proved": rep["proved"], "report": rep,
               "charts": charts.iter().map(|c| c.to_json()).collect::<Vec<_>>(),
               "edges": edges.iter().map(|(a, b)| json!([a, b])).collect::<Vec<_>>(),
               "search": extra, "rules": rules.to_json()})
    };
    match d["task"].as_str().ok_or("return_cover: task missing (search | verify)")? {
        "verify" => {
            let charts: Vec<Chart> = d["charts"]
                .as_array()
                .ok_or("return_cover: charts missing")?
                .iter()
                .map(Chart::from_json)
                .collect::<Result<_, _>>()?;
            let edges = parse_edges(&d["edges"])?;
            if edges.iter().any(|&(a, b)| a >= charts.len() || b >= charts.len())
                || charts.iter().any(|c| c.c.len() != map.k())
            {
                return Err("return_cover: edges or chart dimensions do not match".into());
            }
            Ok(report(&charts, &edges, Value::Null))
        }
        "search" => {
            if map.k() != 2 {
                return Err("return_cover: search is written for two degrees of freedom only".into());
            }
            let region: Vec<(f64, f64)> = d["region"]
                .as_array()
                .ok_or("return_cover: region missing (search)")?
                .iter()
                .map(|b| Ok((q_of(&b[0])?.to_f64(), q_of(&b[1])?.to_f64())))
                .collect::<Result<_, String>>()?;
            if region.len() != 2 {
                return Err("return_cover: region must have 2 intervals".into());
            }
            let sad = saddles(&map, &region);
            let mut tried = vec![];
            for (zs, lams, vecs) in sad.iter().take(2) {
                let orbs = homoclinic_orbits(&map, zs, lams[0], vecs);
                let mut orbs: Vec<_> = orbs.into_iter().filter(|o| o.len() <= 8).collect();
                orbs.sort_by_key(|o| o.len());
                for orb in orbs.iter().take(4) {
                    for &th in &rules.thetas {
                        if let Some((charts, edges, ru, rs)) = homoclinic_certificate(&map, zs, vecs, orb, th) {
                            let sc = screen(&map, &charts, &edges);
                            let radius = json!([ru, rs]);
                            if sc.iter().any(|m| !(*m > 0.0)) {
                                tried.push(json!({"saddle": zs, "radius": radius, "theta": th, "screen": sc}));
                                continue;
                            }
                            let out = report(
                                &charts,
                                &edges,
                                json!({"saddle": zs, "multipliers": lams, "radius": radius, "theta": th,
                                       "orbit": orb}),
                            );
                            tried.push(json!({"saddle": zs, "radius": radius, "theta": th, "proved": out["proved"],
                                              "margins": out["report"]["edge_margins"],
                                              "disjoint": out["report"]["disjoint"]}));
                            if out["proved"] == true {
                                let mut o = out;
                                o["tried"] = json!(tried);
                                return Ok(o);
                            }
                        }
                    }
                }
            }
            Ok(
                json!({"proved": false, "saddles": sad.iter().map(|s| json!({"z": s.0, "lambda": s.1})).collect::<Vec<_>>(),
                      "tried": tried, "rules": rules.to_json()}),
            )
        }
        o => Err(format!("return_cover: task \"{o}\" (search | verify)")),
    }
}
