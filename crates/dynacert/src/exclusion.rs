//! Certified exclusion of periodic orbits away from equilibria and at infinity, in any dimension
//! (pistes/exclusion-cycles/THEORIE-EX.md).
//!
//! Input: a polynomial field X(x; q) on ℝⁿ with parameters q in a box Π (format `probleme/1` of FORMAT-ZONES),
//! and closed boxes ("holes") H_1..H_h. Region Ω = ℝⁿ minus the open holes. The module looks for a polynomial
//! V(x; q) and κ with W = ⟨∇V, X⟩ + κ V div X > 0 on Ω × Π, boundary at infinity included (2n Poincaré charts).
//! Conclusions (for every q ∈ Π, periodic orbits contained in Ω, i.e. the class "avoids the holes", `evite` in FORMAT-ZONES):
//!   κ = 0 (any n): none (theorem EX-1: no compact invariant set in Ω);
//!   κ > 0 (n = 2): at most h; κ < 0 (n = 2): at most s + h, s = number of ovals of {V = 0} (theorem EX-2).
//!
//! Pipeline (zero settings, `Rules::standard()`): pieces (central grid boxes outside the holes + 2n charts),
//! screening of finite equilibria, then for each κ and degree of the rule: LP (`crate::lp`, one row per Bernstein
//! coefficient of each basis function 𝔏_κ(x^α q^β) on each cell) → V rounded to dyadics → exact judge
//! (`verdict::positive_auto`) on every piece × Π; unresolved cells are added to the LP for a fixed number of rounds.
//! The LP proves nothing; the judge does. On failure the report gives the discrete dual mass per piece.
use crate::algebra::{self as al, P};
use crate::arith::Iv;
use crate::bernstein::Prepare;
use crate::lp::{self, Engine, Form, LpProblem, Status};
use crate::nonexistence::monomials;
use crate::poly::BoxDomain;
use crate::verdict::{positive_auto, Issue};
use rayon::prelude::*;
use rug::Rational;
use serde_json::{json, Value};

/// Fixed internal settings (REGLES-CODE §2); the report returns them.
#[derive(Clone, Debug)]
pub struct Rules {
    /// κ tried in the plane, in this order (best bound first: 0 gives 0 orbits, κ > 0 gives h)
    pub plane_kappas: Vec<i64>,
    /// total degrees of V in x tried, in this order
    pub x_degrees: Vec<usize>,
    /// total degrees of V in q tried (0: V fixed, 1: V affine in q, THEORIE-B theorem P)
    pub q_degrees: Vec<usize>,
    /// initial halvings of each piece (in x only) for the LP cells
    pub lp_halvings: usize,
    /// dyadic rounding of the LP solution: a_k ∈ 2^-bits Z
    pub rounding_bits: u32,
    /// interval subdivision depth of the judge, then exact depth on unresolved cells
    pub depth: usize,
    pub exact_depth: usize,
    /// rounds "judge → add unresolved cells to the LP"
    pub rounds: usize,
    /// cap on the cells added per round (largest first)
    pub cells_per_round: usize,
    /// share of the dual mass above which a cell is refined after a failed LP
    pub mass_threshold: f64,
    /// equal pieces of each ray segment for the zero count of theorem EX-2-I
    pub ray_pieces: usize,
}

impl Rules {
    pub fn standard() -> Self {
        Rules {
            plane_kappas: vec![0, 1, -1],
            x_degrees: vec![2, 4, 6],
            q_degrees: vec![0, 1],
            lp_halvings: 2,
            rounding_bits: 40,
            depth: 10,
            exact_depth: 3,
            rounds: 6,
            cells_per_round: 64,
            mass_threshold: 1e-3,
            ray_pieces: 16,
        }
    }
    fn json(&self) -> Value {
        json!({"plane_kappas": self.plane_kappas, "x_degrees": self.x_degrees, "q_degrees": self.q_degrees,
               "lp_halvings": self.lp_halvings, "rounding_bits": self.rounding_bits, "depth": self.depth,
               "exact_depth": self.exact_depth, "rounds": self.rounds, "cells_per_round": self.cells_per_round,
               "mass_threshold": self.mass_threshold, "ray_pieces": self.ray_pieces})
    }
}

/// The problem: dimension n, m parameters, box Π, field (polynomials in n + m variables, x first then q).
#[derive(Clone, Debug)]
pub struct Problem {
    pub n: usize,
    pub m: usize,
    pub pbox: BoxDomain,
    pub field: Vec<P>,
}

/// A piece of the compactified region: a central box, or chart (i, σ) of infinity.
#[derive(Clone, Debug)]
pub enum Piece {
    Central(BoxDomain),
    Chart { i: usize, sigma: i32 },
}

impl Piece {
    pub fn name(&self) -> String {
        match self {
            Piece::Central(b) => {
                let s: Vec<String> = b.iter().map(|(l, h)| format!("[{l},{h}]")).collect();
                format!("box {}", s.join("x"))
            }
            Piece::Chart { i, sigma } => format!("infinity x{}{}", i + 1, if *sigma > 0 { "+" } else { "-" }),
        }
    }
    /// box of the piece in its own variables (x, or (u, v)), without the parameters
    pub fn domain(&self, n: usize) -> BoxDomain {
        match self {
            Piece::Central(b) => b.clone(),
            Piece::Chart { .. } => {
                let mut b = vec![(Rational::new(), Rational::from(1))];
                for _ in 1..n {
                    b.push((Rational::from(-1), Rational::from(1)));
                }
                b
            }
        }
    }
}

// ---------------------------------------------------------------- reading

/// English key, or the French key of FORMAT-ZONES (the shared data format of the zones).
fn key<'a>(v: &'a Value, en: &str, fr: &str) -> &'a Value {
    if v[en].is_null() {
        &v[fr]
    } else {
        &v[en]
    }
}

fn rational(v: &Value) -> Result<Rational, String> {
    match v {
        Value::String(s) => s.parse::<Rational>().map_err(|_| format!("unreadable rational: {s}")),
        Value::Number(n) => {
            n.as_i64().map(Rational::from).ok_or_else(|| format!("non-integer number refused (give \"p/q\"): {n}"))
        }
        _ => Err("rational expected (string \"p/q\" or integer)".into()),
    }
}

fn interval(v: &Value) -> Result<(Rational, Rational), String> {
    let a = v.as_array().filter(|a| a.len() == 2).ok_or("interval [lo, hi] expected")?;
    let (lo, hi) = (rational(&a[0])?, rational(&a[1])?);
    if lo > hi {
        return Err(format!("empty interval [{lo}, {hi}]"));
    }
    Ok((lo, hi))
}

fn domain(v: &Value, dim: usize) -> Result<BoxDomain, String> {
    let a = v.as_array().ok_or("box expected (list of intervals)")?;
    if a.len() != dim {
        return Err(format!("box of dimension {} instead of {dim}", a.len()));
    }
    a.iter().map(interval).collect()
}

/// Polynomial in the FORMAT-ZONES format: [[exponents of x], [exponents of q], "coefficient"].
pub fn read_polynomial(v: &Value, n: usize, m: usize) -> Result<P, String> {
    let a = v.as_array().ok_or("polynomial: list of monomials expected")?;
    let mut mon = vec![];
    for t in a {
        let t = t.as_array().filter(|t| t.len() == 3).ok_or("monomial [[ex], [eq], \"c\"] expected")?;
        let ex = t[0].as_array().filter(|e| e.len() == n).ok_or("variable exponents: length n expected")?;
        let eq = t[1].as_array().filter(|e| e.len() == m).ok_or("parameter exponents: length m expected")?;
        let mut e = vec![];
        for k in ex.iter().chain(eq) {
            e.push(k.as_u64().ok_or("integer exponent >= 0 expected")? as usize);
        }
        mon.push((e, rational(&t[2])?));
    }
    let mut deg = vec![0; n + m];
    for (e, _) in &mon {
        for (d, k) in deg.iter_mut().zip(e) {
            *d = (*d).max(*k);
        }
    }
    Ok(al::compact(&P::from_monomials(deg, &mon)))
}

/// Inverse of `lire_polynome` (non-zero monomials, exact coefficients as strings).
pub fn write_polynomial(p: &P, n: usize) -> Value {
    Value::Array(
        monomials(p).into_iter().map(|(e, c)| json!([e[..n].to_vec(), e[n..].to_vec(), c.to_string()])).collect(),
    )
}

pub fn read_problem(v: &Value) -> Result<Problem, String> {
    if !matches!(v["format"].as_str(), Some("probleme/1") | Some("problem/1")) {
        return Err("problem: \"format\" must be \"problem/1\" (or \"probleme/1\")".into());
    }
    let n = v["n"].as_u64().ok_or("problem: \"n\" missing")? as usize;
    let m = key(v, "parameters", "parametres").as_array().map(|a| a.len()).unwrap_or(0);
    let pbox = domain(&v["box"], m)?;
    let ch = key(v, "field", "champ")
        .as_array()
        .filter(|c| c.len() == n)
        .ok_or("problem: \"field\" of length n expected")?;
    let field = ch.iter().map(|c| read_polynomial(c, n, m)).collect::<Result<Vec<_>, _>>()?;
    match key(v, "domain", "domaine") {
        Value::Null => {}
        Value::String(s) if s == "R^n" => {}
        _ => return Err("problem: only the domain \"R^n\" is handled by exclusion".into()),
    }
    Ok(Problem { n, m, pbox, field })
}

// ---------------------------------------------------------------- algebra

fn power(x: &Rational, k: usize) -> Rational {
    let mut r = Rational::from(1);
    for _ in 0..k {
        r *= x;
    }
    r
}

fn total_x_degree(p: &P, n: usize) -> usize {
    monomials(p).iter().map(|(e, _)| e[..n].iter().sum::<usize>()).max().unwrap_or(0)
}

fn divergence(pb: &Problem) -> P {
    let nv = pb.n + pb.m;
    (0..pb.n).fold(al::constant(nv, Rational::new()), |acc, i| al::sum_(&acc, &al::derivative(&pb.field[i], i)))
}

/// 𝔏_κ V = ⟨∇V, X⟩ + κ V div X
pub fn operator(pb: &Problem, v: &P, kappa: &Rational, div: &P) -> P {
    let nv = pb.n + pb.m;
    let mut w = al::constant(nv, Rational::new());
    for i in 0..pb.n {
        w = al::sum_(&w, &al::product_(&al::derivative(v, i), &pb.field[i]));
    }
    if kappa.cmp0() != std::cmp::Ordering::Equal {
        w = al::sum_(&w, &al::scale(&al::product_(v, div), kappa));
    }
    al::compact(&w)
}

/// Polynomial of the piece: identity on a central box; on chart (i, σ), N = u^D W(x(u, v)) with
/// x_i = σ R0 / u, x_j = R0 v_j / u. Variable order: (u, v_j for j ≠ i in order, q).
pub fn on_piece(p: &P, n: usize, m: usize, piece: &Piece, dd: usize, r0: &Rational) -> P {
    match piece {
        Piece::Central(_) => p.clone(),
        Piece::Chart { i, sigma } => {
            let mut mon = vec![];
            for (e, c) in monomials(p) {
                let a: usize = e[..n].iter().sum();
                assert!(a <= dd, "total degree beyond D");
                let mut ne = vec![dd - a];
                for j in 0..n {
                    if j != *i {
                        ne.push(e[j]);
                    }
                }
                ne.extend_from_slice(&e[n..]);
                let mut k = c * power(r0, a);
                if *sigma < 0 && e[*i] % 2 == 1 {
                    k = -k;
                }
                mon.push((ne, k));
            }
            let mut deg = vec![0; n + m];
            for (e, _) in &mon {
                for (d, k) in deg.iter_mut().zip(e) {
                    *d = (*d).max(*k);
                }
            }
            al::compact(&P::from_monomials(deg, &mon))
        }
    }
}

/// Monomials x^α q^β with |α| ≤ dx, |β| ≤ dq (exponent vectors of length n + m), constant excluded.
pub fn basis(n: usize, m: usize, dx: usize, dq: usize) -> Vec<Vec<usize>> {
    fn rec(k: usize, reste: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if k == 0 {
            out.push(cur.clone());
            return;
        }
        for a in 0..=reste {
            cur.push(a);
            rec(k - 1, reste - a, cur, out);
            cur.pop();
        }
    }
    let (mut ax, mut aq) = (vec![], vec![]);
    rec(n, dx, &mut vec![], &mut ax);
    rec(m, dq, &mut vec![], &mut aq);
    let mut out = vec![];
    for a in &ax {
        for b in &aq {
            if a.iter().sum::<usize>() == 0 {
                continue; // constants in x: 𝔏_0 annihilates them; for κ ≠ 0 they are kept below
            }
            let mut e = a.clone();
            e.extend_from_slice(b);
            out.push(e);
        }
    }
    out
}

fn monomial(e: &[usize]) -> P {
    P::from_monomials(e.to_vec(), &[(e.to_vec(), Rational::from(1))])
}

// ---------------------------------------------------------------- region

/// R0: smallest power of 2 ≥ 2 · max |hole coordinate|, at least 1.
pub fn radius_r0(holes: &[BoxDomain]) -> Rational {
    let mut mx = Rational::new();
    for t in holes {
        for (l, h) in t {
            mx = mx.max(Rational::from(l.abs_ref())).max(Rational::from(h.abs_ref()));
        }
    }
    let target = mx * 2u32;
    let mut r = Rational::from(1);
    while r < target {
        r *= 2u32;
    }
    r
}

/// Central pieces: the grid given by ±R0 and the hole sides cuts [−R0, R0]ⁿ; the cells not inside a hole are kept.
pub fn pieces(n: usize, holes: &[BoxDomain], r0: &Rational) -> Vec<Piece> {
    let mut grids: Vec<Vec<Rational>> = vec![];
    for i in 0..n {
        let mut g = vec![Rational::from(-r0), r0.clone()];
        for t in holes {
            for x in [&t[i].0, &t[i].1] {
                if *x > Rational::from(-r0) && x < r0 {
                    g.push(x.clone());
                }
            }
        }
        g.sort();
        g.dedup();
        grids.push(g);
    }
    let mut cells: Vec<BoxDomain> = vec![vec![]];
    for g in &grids {
        let mut nv = vec![];
        for c in &cells {
            for w in g.windows(2) {
                let mut c2 = c.clone();
                c2.push((w[0].clone(), w[1].clone()));
                nv.push(c2);
            }
        }
        cells = nv;
    }
    let inside = |c: &BoxDomain, t: &BoxDomain| c.iter().zip(t).all(|((a, b), (l, h))| a >= l && b <= h);
    let mut out: Vec<Piece> =
        cells.into_iter().filter(|c| !holes.iter().any(|t| inside(c, t))).map(Piece::Central).collect();
    for i in 0..n {
        for sigma in [1, -1] {
            out.push(Piece::Chart { i, sigma });
        }
    }
    out
}

fn with_pbox(b: &BoxDomain, pbox: &BoxDomain) -> BoxDomain {
    let mut r = b.clone();
    r.extend(pbox.iter().cloned());
    r
}

/// Halve the widest of the first `nx` axes, `k` times: 2^k cells.
fn subdivide(b: &BoxDomain, nx: usize, k: usize) -> Vec<BoxDomain> {
    let mut cs = vec![b.clone()];
    for _ in 0..k {
        let mut nv = vec![];
        for c in cs {
            let axe = (0..nx)
                .max_by(|&i, &j| Rational::from(&c[i].1 - &c[i].0).cmp(&Rational::from(&c[j].1 - &c[j].0)))
                .unwrap();
            let mil = Rational::from(&c[axe].0 + &c[axe].1) / 2u32;
            let (mut g, mut d) = (c.clone(), c);
            g[axe].1 = mil.clone();
            d[axe].0 = mil;
            nv.push(g);
            nv.push(d);
        }
        cs = nv;
    }
    cs
}

// ---------------------------------------------------------------- screening (EX-3)

/// Is Σ X_i² (+ (div X)² if `avec_div`) > 0 on every central piece × Π? Returns (proved, report per failing piece).
pub fn screening(pb: &Problem, pcs: &[Piece], with_div: bool, r: &Rules) -> (bool, Vec<Value>) {
    let nv = pb.n + pb.m;
    let mut e = al::constant(nv, Rational::new());
    for x in &pb.field {
        e = al::sum_(&e, &al::product_(x, x));
    }
    if with_div {
        let d = divergence(pb);
        e = al::sum_(&e, &al::product_(&d, &d));
    }
    let e = al::compact(&e);
    let failures: Vec<Value> = pcs
        .par_iter()
        .filter_map(|p| match p {
            Piece::Central(b) => {
                let bb = with_pbox(b, &pb.pbox);
                let (ri, rx) = positive_auto(&e, &bb, r.depth, r.exact_depth);
                let is_ = rx.map(|x| x.outcome).unwrap_or(ri.outcome);
                match is_ {
                    Issue::Proved => None,
                    Issue::False { witness } => Some(json!({"piece": p.name(), "outcome": "false",
                        "witness": witness.iter().map(|x| x.to_string()).collect::<Vec<_>>()})),
                    Issue::NotConcluded => Some(json!({"piece": p.name(), "outcome": "not_concluded"})),
                }
            }
            _ => None,
        })
        .collect();
    (failures.is_empty(), failures)
}

// ---------------------------------------------------------------- LP + judge

struct Cell {
    piece: usize,
    domain: BoxDomain,
}

fn lp_rows(gs: &[P], cells: &[Cell], prep: &[Vec<Prepare<Iv>>]) -> (Vec<(usize, usize, f64)>, usize, Vec<usize>) {
    let mid = |v: &Iv| 0.5 * (v.lo + v.hi);
    let blocks: Vec<Vec<Vec<f64>>> = cells
        .par_iter()
        .map(|c| prep[c.piece].iter().map(|p| p.coefficients(&c.domain).c.iter().map(mid).collect()).collect())
        .collect();
    let (mut l, mut n, mut owner) = (vec![], 0usize, vec![]);
    for (ci, cg) in blocks.iter().enumerate() {
        let nl = cg[0].len();
        for j in 0..nl {
            // positive scaling of each row (does not change feasibility of "> 0")
            let s = (0..gs.len()).map(|k| cg[k][j].abs()).fold(0.0f64, f64::max);
            if s == 0.0 {
                continue;
            }
            for k in 0..gs.len() {
                let v = cg[k][j] / s;
                if v != 0.0 {
                    l.push((n, k, v));
                }
            }
            owner.push(ci);
            n += 1;
        }
    }
    (l, n, owner)
}

fn dyadic(x: f64, bits: u32) -> Rational {
    let s = (x * 2f64.powi(bits as i32)).round();
    Rational::from_f64(s).unwrap_or_default() / power(&Rational::from(2), bits as usize)
}

/// Exact kernel of a ↦ (terms of x-degree > dd of Σ a_k g_k): columns of rationals (reduced row echelon form).
fn high_degree_kernel(gs: &[P], n: usize, dd: usize) -> Vec<Vec<Rational>> {
    use std::collections::BTreeMap;
    let k = gs.len();
    let mut rows: BTreeMap<Vec<usize>, Vec<Rational>> = BTreeMap::new();
    for (j, g) in gs.iter().enumerate() {
        for (e, c) in monomials(g) {
            if e[..n].iter().sum::<usize>() > dd {
                rows.entry(e).or_insert_with(|| vec![Rational::new(); k])[j] = c;
            }
        }
    }
    let mut a: Vec<Vec<Rational>> = rows.into_values().collect();
    // row echelon form
    let mut pivots = vec![];
    let mut r = 0;
    for col in 0..k {
        let Some(p) = (r..a.len()).find(|&i| a[i][col].cmp0() != std::cmp::Ordering::Equal) else { continue };
        a.swap(r, p);
        let inv = Rational::from(1) / a[r][col].clone();
        for x in a[r].iter_mut() {
            *x *= &inv;
        }
        for i in 0..a.len() {
            if i != r && a[i][col].cmp0() != std::cmp::Ordering::Equal {
                let f = a[i][col].clone();
                for j in 0..k {
                    let t = Rational::from(&f * &a[r][j]);
                    a[i][j] -= t;
                }
            }
        }
        pivots.push(col);
        r += 1;
        if r == a.len() {
            break;
        }
    }
    let free: Vec<usize> = (0..k).filter(|c| !pivots.contains(c)).collect();
    free.iter()
        .map(|&f| {
            let mut v = vec![Rational::new(); k];
            v[f] = Rational::from(1);
            for (i, &pc) in pivots.iter().enumerate() {
                v[pc] = -a[i][f].clone();
            }
            v
        })
        .collect()
}

/// One attempt for fixed (κ, dx, dq). Returns the JSON report and whether it is proved.
fn attempt(pb: &Problem, pcs: &[Piece], r0: &Rational, kappa: i64, dx: usize, dq: usize, r: &Rules) -> (bool, Value) {
    let (n, m) = (pb.n, pb.m);
    let kq = Rational::from(kappa);
    let div = divergence(pb);
    let mut exps = basis(n, m, dx, dq);
    if kappa != 0 {
        // constants in x matter for κ ≠ 0 (V = const gives κ c div X)
        let mut aq = vec![];
        fn rec(k: usize, reste: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
            if k == 0 {
                out.push(cur.clone());
                return;
            }
            for a in 0..=reste {
                cur.push(a);
                rec(k - 1, reste - a, cur, out);
                cur.pop();
            }
        }
        rec(m, dq, &mut vec![], &mut aq);
        for b in aq {
            let mut e = vec![0; n];
            e.extend(b);
            exps.push(e);
        }
    }
    let g0: Vec<P> = exps.par_iter().map(|e| operator(pb, &monomial(e), &kq, &div)).collect();
    let dmax = g0.iter().map(|g| total_x_degree(g, n)).max().unwrap_or(0);
    // the top form of W must be > 0 in every direction, so its degree D is even: keep only the combinations of
    // the basis whose terms of degree > D cancel (exact kernel), D = largest even ≤ dmax
    let dd = dmax - dmax % 2;
    let kernel = high_degree_kernel(&g0, n, dd);
    let vbasis: Vec<P> = kernel
        .iter()
        .map(|col| {
            let mut v = al::constant(n + m, Rational::new());
            for (e, c) in exps.iter().zip(col) {
                if c.cmp0() != std::cmp::Ordering::Equal {
                    v = al::sum_(&v, &al::scale(&monomial(e), c));
                }
            }
            al::compact(&v)
        })
        .collect();
    let gs: Vec<P> = vbasis.par_iter().map(|v| operator(pb, v, &kq, &div)).collect();
    if gs.is_empty() {
        return (
            false,
            json!({"kappa": kappa, "x_degree": dx, "q_degree": dq, "D": dd, "outcome": "not_concluded",
            "reason": "no combination of even degree at infinity"}),
        );
    }
    // per piece, polynomials of the basis embedded to a common degree
    let prep_q: Vec<Vec<P>> = pcs
        .par_iter()
        .map(|pc| {
            let ps: Vec<P> = gs.iter().map(|g| on_piece(g, n, m, pc, dd, r0)).collect();
            let deg: Vec<usize> = (0..n + m).map(|i| ps.iter().map(|p| p.deg[i]).max().unwrap_or(0)).collect();
            ps.iter().map(|p| al::embed(p, &deg)).collect()
        })
        .collect();
    let prep: Vec<Vec<Prepare<Iv>>> = prep_q.iter().map(|ps| ps.iter().map(Prepare::new).collect()).collect();
    let mut cells: Vec<Cell> = vec![];
    for (k, pc) in pcs.iter().enumerate() {
        for b in subdivide(&pc.domain(n), n, r.lp_halvings) {
            cells.push(Cell { piece: k, domain: with_pbox(&b, &pb.pbox) });
        }
    }
    let mut log = vec![];
    for round in 0..=r.rounds {
        let (l, nl, owner) = lp_rows(&gs, &cells, &prep);
        let prob = LpProblem { n_rows: nl, n_base: gs.len(), l, psi: vec![0.0; nl], c: 0.0, form: Form::Margin };
        let sol = lp::solve_lp(&prob, Engine::Defect);
        let mut entry = json!({"round": round, "cells": cells.len(), "rows": nl, "basis": gs.len(),
            "status": format!("{:?}", sol.status), "margin": sol.margin, "seconds": sol.seconds});
        // dual mass per piece (diagnostic)
        if sol.dual.len() == nl {
            let mut mass = vec![0.0f64; pcs.len()];
            let mut per_cell = vec![0.0f64; cells.len()];
            for (i, y) in sol.dual.iter().enumerate() {
                mass[cells[owner[i]].piece] += y;
                per_cell[owner[i]] += y;
            }
            let tot: f64 = mass.iter().sum::<f64>().max(1e-300);
            let mut mp: Vec<(f64, String)> = mass
                .iter()
                .enumerate()
                .filter(|(_, x)| **x / tot > 1e-3)
                .map(|(k, x)| (*x / tot, pcs[k].name()))
                .collect();
            mp.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
            let mut mc: Vec<(f64, usize)> = per_cell.iter().enumerate().map(|(k, x)| (*x / tot, k)).collect();
            mc.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
            entry["dual_per_piece"] = json!(mp.iter().map(|(x, s)| json!([s, x])).collect::<Vec<_>>());
            entry["dual_cells"] = json!(mc
                .iter()
                .take(5)
                .filter(|(x, _)| *x > 1e-3)
                .map(|(x, k)| json!({"mass": x, "piece": pcs[cells[*k].piece].name(),
                    "box": cells[*k].domain[..n].iter().map(|(a, b)| [a.to_f64(), b.to_f64()]).collect::<Vec<_>>()}))
                .collect::<Vec<_>>());
        }
        if sol.status == Status::Optimal && !(sol.margin > 0.0) && round < r.rounds && sol.dual.len() == nl {
            // dual-guided refinement: halve (in x) the cells that carry the dual mass
            let mut per_cell = vec![0.0f64; cells.len()];
            for (i, y) in sol.dual.iter().enumerate() {
                per_cell[owner[i]] += y;
            }
            let tot: f64 = per_cell.iter().sum::<f64>().max(1e-300);
            let mut order: Vec<usize> = (0..cells.len()).filter(|&k| per_cell[k] / tot > r.mass_threshold).collect();
            order.sort_by(|&a, &b| per_cell[b].partial_cmp(&per_cell[a]).unwrap());
            order.truncate(r.cells_per_round);
            if !order.is_empty() {
                let mut new_cells = vec![];
                let mut keep = vec![true; cells.len()];
                for &k in &order {
                    keep[k] = false;
                    for b in subdivide(&cells[k].domain, n, n) {
                        new_cells.push(Cell { piece: cells[k].piece, domain: b });
                    }
                }
                let mut c2: Vec<Cell> = cells.into_iter().zip(keep).filter(|(_, g)| *g).map(|(c, _)| c).collect();
                c2.extend(new_cells);
                cells = c2;
                entry["dual_refinement"] = json!(order.len());
                log.push(entry);
                continue;
            }
        }
        if sol.status != Status::Optimal || !(sol.margin > 0.0) {
            log.push(entry);
            return (
                false,
                json!({"kappa": kappa, "x_degree": dx, "q_degree": dq, "D": dd, "log": log,
                "outcome": "not_concluded", "reason": "LP without positive margin"}),
            );
        }
        // round and judge exactly
        let amax = sol.primal.iter().fold(0.0f64, |a, x| a.max(x.abs())).max(1e-300);
        let a: Vec<Rational> = sol.primal.iter().map(|x| dyadic(x / amax, r.rounding_bits)).collect();
        let nv = n + m;
        let mut v = al::constant(nv, Rational::new());
        for (vb, ak) in vbasis.iter().zip(&a) {
            if ak.cmp0() != std::cmp::Ordering::Equal {
                v = al::sum_(&v, &al::scale(vb, ak));
            }
        }
        let v = al::compact(&v);
        let w = operator(pb, &v, &kq, &div);
        let results: Vec<(Issue, Vec<BoxDomain>)> = pcs
            .par_iter()
            .map(|pc| {
                let pw = on_piece(&w, n, m, pc, dd, r0);
                let bb = with_pbox(&pc.domain(n), &pb.pbox);
                let (ri, rx) = positive_auto(&pw, &bb, r.depth, r.exact_depth);
                match rx {
                    None => (ri.outcome, vec![]),
                    Some(x) => (x.outcome, x.remaining),
                }
            })
            .collect();
        let failures: Vec<Value> = results
            .iter()
            .enumerate()
            .filter(|(_, (is_, _))| *is_ != Issue::Proved)
            .map(|(k, (is_, rs))| {
                json!({"piece": pcs[k].name(), "outcome": match is_ { Issue::False{..} => "false", _ => "not_concluded" },
                "remaining": rs.len()})
            })
            .collect();
        entry["judge_failures"] = json!(failures);
        log.push(entry);
        if failures.is_empty() {
            return (
                true,
                json!({"kappa": kappa, "x_degree": dx, "q_degree": dq, "D": dd, "log": log,
                "outcome": "proved", "V": write_polynomial(&v, n), "V_storage_degrees": v.deg.clone()}),
            );
        }
        // add the unresolved cells (and a halving of each failing piece) to the LP
        let mut added = 0;
        for (k, (is_, rs)) in results.iter().enumerate() {
            if *is_ == Issue::Proved {
                continue;
            }
            let mut rs = rs.clone();
            if rs.is_empty() {
                rs = subdivide(&with_pbox(&pcs[k].domain(n), &pb.pbox), n, r.lp_halvings + round + 1);
            }
            for b in rs.into_iter().take(r.cells_per_round) {
                cells.push(Cell { piece: k, domain: b });
                added += 1;
            }
        }
        if added == 0 {
            break;
        }
    }
    (
        false,
        json!({"kappa": kappa, "x_degree": dx, "q_degree": dq, "D": dd, "log": log, "outcome": "not_concluded",
        "reason": "judge not concluded after the rounds of the rule"}),
    )
}

/// Uniform bound on the number of ovals s of {V = 0} (n = 2): 1 if V is quadratic in x with a definite form on Π
/// (proved by Bernstein), else Harnack's bound (d − 1)(d − 2)/2 + 1.
fn oval_bound(v: &P, pb: &Problem, r: &Rules) -> (usize, &'static str) {
    let d = total_x_degree(v, 2);
    if d == 2 {
        let nv = 2 + pb.m;
        let coef = |a: usize, b: usize| {
            let mut c = al::constant(nv, Rational::new());
            for (e, k) in monomials(v) {
                if e[0] == a && e[1] == b {
                    let mut e2 = e.clone();
                    e2[0] = 0;
                    e2[1] = 0;
                    c = al::sum_(&c, &al::scale(&monomial(&e2), &k));
                }
            }
            c
        };
        let (a, b, c) = (coef(2, 0), coef(1, 1), coef(0, 2));
        let disc =
            al::compact(&al::difference(&al::scale(&al::product_(&a, &c), &Rational::from(4)), &al::product_(&b, &b)));
        // disc depends on q only: test on the box with dummy x
        let bb = with_pbox(&vec![(Rational::new(), Rational::from(1)); 2], &pb.pbox);
        let (ri, rx) = positive_auto(&disc, &bb, r.depth, r.exact_depth);
        if rx.map(|x| x.outcome).unwrap_or(ri.outcome) == Issue::Proved {
            return (1, "definite quadratic form on the whole box: at most one oval");
        }
    }
    // Harnack on the real normalisation of each factor of degree ≥ 2 (THEORIE-EX §4): s ≤ (d−1)(d−2)/2 + 1
    ((d.saturating_sub(1)) * (d.saturating_sub(2)) / 2 + 1, "Harnack bound (d-1)(d-2)/2 + 1")
}

// ---------------------------------------------------------------- EX-2-I: count on a ray (plane, index hypothesis)

/// Binomial coefficient as a rational.
fn binom(a: usize, l: usize) -> Rational {
    let mut r = Rational::from(1);
    for k in 0..l {
        r *= Rational::from(a - k);
        r /= Rational::from(k + 1);
    }
    r
}

/// Restriction of V to the axis ray x = c + σ t e_i, as a polynomial in (t, q) (t first).
/// With `tail = Some(dd)`: u^dd · V(c + (σ/u) e_i), polynomial in (u, q), for t = 1/u ≥ T.
fn on_ray(v: &P, n: usize, m: usize, c: &[Rational], i: usize, sigma: i64, tail: Option<usize>) -> P {
    let mut mon: Vec<(Vec<usize>, Rational)> = vec![];
    for (e, k) in monomials(v) {
        let mut kk = k.clone();
        for j in 0..n {
            if j != i {
                kk *= power(&c[j], e[j]);
            }
        }
        let a = e[i];
        for l in 0..=a {
            // (c_i + σ t)^a = Σ binom(a, l) c_i^(a−l) σ^l t^l
            let mut coef = kk.clone() * binom(a, l);
            let (ex_t, pc, ps) = match tail {
                None => (l, a - l, l),
                // (c_i u + σ)^a u^(dd − a) = Σ binom(a, l) c_i^l σ^(a−l) u^(l + dd − a)
                Some(dd) => (l + dd - a, l, a - l),
            };
            coef *= power(&c[i], pc);
            if sigma < 0 && ps % 2 == 1 {
                coef = -coef;
            }
            if coef == 0 {
                continue;
            }
            let mut ne = vec![ex_t];
            ne.extend_from_slice(&e[n..]);
            mon.push((ne, coef));
        }
    }
    let mut deg = vec![0; 1 + m];
    for (e, _) in &mon {
        for (d, k) in deg.iter_mut().zip(e) {
            *d = (*d).max(*k);
        }
    }
    if mon.is_empty() {
        return al::constant(1 + m, Rational::new());
    }
    al::compact(&P::from_monomials(deg, &mon))
}

/// Upper bound on the zeros of g(t; q) for t in [lo, hi], uniform in q ∈ Π: 0 if g has a proved constant sign,
/// 1 if ∂_t g has one (Rolle), else the degree in t.
fn zeros_upper(g: &P, lo: &Rational, hi: &Rational, pbox: &BoxDomain, r: &Rules) -> usize {
    let bb = with_pbox(&vec![(lo.clone(), hi.clone())], pbox);
    let fixed_sign = |h: &P| {
        [h.clone(), al::scale(h, &Rational::from(-1))].iter().any(|x| {
            let (ri, rx) = positive_auto(x, &bb, r.depth, r.exact_depth);
            rx.map(|y| y.outcome).unwrap_or(ri.outcome) == Issue::Proved
        })
    };
    if fixed_sign(g) {
        return 0;
    }
    if fixed_sign(&al::compact(&al::derivative(g, 0))) {
        return 1;
    }
    monomials(g).iter().map(|(e, _)| e[0]).max().unwrap_or(0)
}

/// Theorem EX-2-I (THEORIE-EX §4): under the index hypothesis (I) on hole `j`, at most 1 + (h − 1) + N_ℓ periodic
/// orbits avoid the holes, N_ℓ = zeros of V on a ray from the centre of H_j, outside the open holes. The 2n axis
/// rays are tried; the smallest bound is kept (the theorem holds for every ray).
pub fn index_bound(v: &P, pb: &Problem, holes: &[BoxDomain], j: usize, with_eq: &[usize], r: &Rules) -> Value {
    let n = pb.n;
    let h1 = &holes[j];
    let c: Vec<Rational> = h1.iter().map(|(a, b)| Rational::from(a + b) / 2).collect();
    let tt = Rational::from(2) * radius_r0(holes);
    let mut best: Option<(usize, Value)> = None;
    for i in 0..n {
        for sigma in [1i64, -1] {
            let t1: Rational = Rational::from(&h1[i].1 - &h1[i].0) / 2;
            // open t-intervals of the ray inside other holes
            let mut cut: Vec<(Rational, Rational)> = vec![];
            for (k, hk) in holes.iter().enumerate() {
                if k == j || !(0..n).all(|l| l == i || (hk[l].0 < c[l] && c[l] < hk[l].1)) {
                    continue;
                }
                let (a, b) = if sigma > 0 {
                    (Rational::from(&hk[i].0 - &c[i]), Rational::from(&hk[i].1 - &c[i]))
                } else {
                    (Rational::from(&c[i] - &hk[i].1), Rational::from(&c[i] - &hk[i].0))
                };
                cut.push((a, b));
            }
            cut.sort_by(|x, y| x.0.cmp(&y.0));
            let mut segs: Vec<(Rational, Rational)> = vec![];
            let mut cur = t1.clone();
            for (a, b) in &cut {
                if *b <= cur {
                    continue;
                }
                if *a > cur {
                    segs.push((cur.clone(), a.clone().min(tt.clone())));
                }
                cur = cur.max(b.clone());
            }
            if cur < tt {
                segs.push((cur, tt.clone()));
            }
            let g = on_ray(v, n, pb.m, &c, i, sigma, None);
            let mut count = 0usize;
            for (a, b) in &segs {
                for k in 0..r.ray_pieces {
                    let w: Rational = Rational::from(b - a) / r.ray_pieces as u32;
                    let lo: Rational = Rational::from(a + &(w.clone() * k as u32));
                    let hi: Rational = Rational::from(&lo + &w);
                    count += zeros_upper(&g, &lo, &hi, &pb.pbox, r);
                }
            }
            let dd = monomials(v).iter().map(|(e, _)| e[i]).max().unwrap_or(0);
            let gt = on_ray(v, n, pb.m, &c, i, sigma, Some(dd));
            count += zeros_upper(&gt, &Rational::new(), &(Rational::from(1) / &tt), &pb.pbox, r);
            let info = json!({"axis": i, "sigma": sigma, "from": c.iter().map(|x| x.to_string()).collect::<Vec<_>>(),
                              "t_exit": t1.to_string(), "T": tt.to_string(), "zeros": count});
            if best.as_ref().is_none_or(|(b, _)| count < *b) {
                best = Some((count, info));
            }
        }
    }
    let (nl, ray) = best.unwrap();
    let h = holes.len();
    // a hole known to hold an equilibrium (of index −1 under (I)) never lies between two cycles (THEORIE-EX EX-2-I)
    let mut distinct: Vec<usize> = with_eq.iter().copied().filter(|&i| i != j).collect();
    distinct.sort_unstable();
    distinct.dedup();
    let k = distinct.len();
    json!({"theorem": "EX-2-I", "index_hole": j, "holes_with_equilibrium": with_eq, "n_ray": nl, "ray": ray,
           "bound": 1 + (h - 1 - k) + nl,
           "hypothesis": format!("(I) for every q in the box: the equilibria of positive index lie in the interior of hole {j} with total index +1, all other equilibria have index -1 (not checked by this module); the holes listed in holes_with_equilibrium contain an equilibrium (not checked either)")})
}

/// JSON entry: {"problem": problem/1, "holes": [[[lo, hi] × n], …], "box": optional sub-box}. The keys of the
/// shared data format FORMAT-ZONES ("probleme", "trous", "champ", "parametres", "domaine") are accepted too.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let pb = read_problem_and_box(d)?;
    let holes: Vec<BoxDomain> = match key(d, "holes", "trous").as_array() {
        None => vec![],
        Some(a) => a.iter().map(|t| domain(t, pb.n)).collect::<Result<_, _>>()?,
    };
    let index_hole = index_hole(d, &pb, &holes)?;
    let r = Rules::standard();
    let r0 = radius_r0(&holes);
    let pcs = pieces(pb.n, &holes, &r0);
    let kappas: Vec<i64> = if pb.n == 2 { r.plane_kappas.clone() } else { vec![0] };
    let t0 = std::time::Instant::now();
    let (screen0, failures0) = screening(&pb, &pcs, false, &r);
    let (screen1, failures1) = if screen0 { (true, vec![]) } else { screening(&pb, &pcs, true, &r) };
    let mut attempts = vec![];
    let class = json!({"kind": "avoids", "region": {"boxes": holes.iter().map(|t|
        t.iter().map(|(a, b)| [a.to_string(), b.to_string()]).collect::<Vec<_>>()).collect::<Vec<_>>()}});
    let base_report = |attempts: &Vec<Value>| {
        json!({"module": "exclusion", "r0": r0.to_string(), "pieces": pcs.iter().map(|p| p.name()).collect::<Vec<_>>(),
            "screening": {"scope": "central boxes only (not the charts)", "no_equilibrium_central": screen0, "no_zero_divergence_equilibrium_central": screen1,
                         "failures": if screen0 { json!([]) } else if screen1 { json!(failures0) } else { json!(failures1) }},
            "class": class, "box": pb.pbox.iter().map(|(a, b)| [a.to_string(), b.to_string()]).collect::<Vec<_>>(),
            "attempts": attempts, "rules": r.json(), "seconds": t0.elapsed().as_secs_f64()})
    };
    for &kappa in &kappas {
        // screening blocks only on an exact witness ("false"); "not concluded" leaves the decision to the judge
        let has_false = |e: &Vec<Value>| e.iter().any(|x| x["outcome"] == "false");
        if kappa == 0 && has_false(&failures0) {
            attempts.push(
                json!({"kappa": 0, "outcome": "skipped", "reason": "finite equilibrium possible in Omega (EX-3)"}),
            );
            continue;
        }
        if kappa != 0 && !screen1 && has_false(&failures1) {
            attempts.push(json!({"kappa": kappa, "outcome": "skipped", "reason": "zero-divergence equilibrium possible in Omega (EX-3)"}));
            continue;
        }
        for &dx in &r.x_degrees {
            for &dq in &r.q_degrees {
                if pb.m == 0 && dq > 0 {
                    continue;
                }
                let (ok, rep) = attempt(&pb, &pcs, &r0, kappa, dx, dq, &r);
                attempts.push(rep.clone());
                if ok {
                    let h = holes.len();
                    let (bound, s_info) = if kappa == 0 {
                        (0usize, json!(null))
                    } else if kappa > 0 {
                        (h, json!(null))
                    } else {
                        let vv = read_polynomial(&rep["V"], pb.n, pb.m)?;
                        let (s, txt) = oval_bound(&vv, &pb, &r);
                        (s + h, json!({"s": s, "justification": txt}))
                    };
                    let mut out = base_report(&attempts);
                    out["outcome"] = json!("proved");
                    out["bound"] = json!(bound);
                    out["kappa"] = json!(kappa);
                    out["V"] = rep["V"].clone();
                    out["ovals"] = s_info;
                    out["theorem"] = json!(if kappa == 0 { "EX-1" } else { "EX-2" });
                    out["multiplicity"] = json!(false);
                    if let (Some(j), true) = (index_hole, kappa < 0) {
                        let vv = read_polynomial(&rep["V"], pb.n, pb.m)?;
                        out["index_bound"] = index_bound(&vv, &pb, &holes, j, &holes_with_eq(d, holes.len())?, &r);
                    }
                    return Ok(out);
                }
            }
        }
    }
    let mut out = base_report(&attempts);
    out["outcome"] = json!("not_concluded");
    Ok(out)
}

/// The problem, restricted to the optional sub-box "box" of the parameters.
fn read_problem_and_box(d: &Value) -> Result<Problem, String> {
    let mut pb = read_problem(key(d, "problem", "probleme"))?;
    if !d["box"].is_null() {
        let sp = domain(&d["box"], pb.m)?;
        for ((a, b), (l, h)) in sp.iter().zip(&pb.pbox) {
            if a < l || b > h {
                return Err("sub-box outside the box of the problem".into());
            }
        }
        pb.pbox = sp;
    }
    Ok(pb)
}

/// Optional "index_hole": the hole that holds the equilibria of positive index (hypothesis (I) of EX-2-I).
fn index_hole(d: &Value, pb: &Problem, holes: &[BoxDomain]) -> Result<Option<usize>, String> {
    match d["index_hole"].as_u64() {
        None if d["index_hole"].is_null() => Ok(None),
        None => Err("index_hole: hole number expected".into()),
        Some(j) if (j as usize) < holes.len() && pb.n == 2 => Ok(Some(j as usize)),
        Some(_) => Err("index_hole: needs n = 2 and a hole number below the number of holes".into()),
    }
}

/// Optional "holes_with_equilibrium": holes that the caller certifies to contain an equilibrium (EX-2-I).
fn holes_with_eq(d: &Value, h: usize) -> Result<Vec<usize>, String> {
    match &d["holes_with_equilibrium"] {
        Value::Null => Ok(vec![]),
        Value::Array(a) => a
            .iter()
            .map(|x| match x.as_u64() {
                Some(k) if (k as usize) < h => Ok(k as usize),
                _ => Err("holes_with_equilibrium: hole numbers below the number of holes expected".to_string()),
            })
            .collect(),
        _ => Err("holes_with_equilibrium: list of hole numbers expected".into()),
    }
}

/// Judge only: check a given certificate {"problem", "holes", "kappa", "V"} (no LP).
pub fn judge_json(d: &Value) -> Result<Value, String> {
    let pb = read_problem_and_box(d)?;
    let holes: Vec<BoxDomain> = match key(d, "holes", "trous").as_array() {
        None => vec![],
        Some(a) => a.iter().map(|t| domain(t, pb.n)).collect::<Result<_, _>>()?,
    };
    let kappa = rational(&d["kappa"])?;
    if pb.n != 2 && kappa.cmp0() != std::cmp::Ordering::Equal {
        return Err("kappa != 0 is valid only in dimension 2 (THEORIE-EX section 4)".into());
    }
    let v = read_polynomial(&d["V"], pb.n, pb.m)?;
    let r = Rules::standard();
    let r0 = radius_r0(&holes);
    let pcs = pieces(pb.n, &holes, &r0);
    let w = operator(&pb, &v, &kappa, &divergence(&pb));
    let dd = total_x_degree(&w, pb.n);
    let res: Vec<Value> = pcs
        .par_iter()
        .map(|pc| {
            let pw = on_piece(&w, pb.n, pb.m, pc, dd, &r0);
            let bb = with_pbox(&pc.domain(pb.n), &pb.pbox);
            let (ri, rx) = positive_auto(&pw, &bb, r.depth, r.exact_depth);
            let is_ = rx.map(|x| x.outcome).unwrap_or(ri.outcome);
            json!({"piece": pc.name(), "outcome": match is_ { Issue::Proved => "proved", Issue::False{..} => "false", _ => "not_concluded" }})
        })
        .collect();
    let ok = res.iter().all(|x| x["outcome"] == "proved");
    let mut out =
        json!({"outcome": if ok { "proved" } else { "not_concluded" }, "pieces": res, "D": dd, "r0": r0.to_string()});
    if let (Some(j), true) = (index_hole(d, &pb, &holes)?, ok && kappa.cmp0() == std::cmp::Ordering::Less) {
        out["index_bound"] = index_bound(&v, &pb, &holes, j, &holes_with_eq(d, holes.len())?, &r);
    }
    Ok(out)
}
