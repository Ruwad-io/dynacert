//! Exact contact or separation of finitely many rational observations.
//!
//! Given rows F_i, certify min_p ||sum p_i F_i||_1 over probabilities p.
//! A certificate contains p and a vector a in [-1,1]^d. Equality between
//! the norm and min_i F_i.a proves both optima. In particular a zero
//! defect gives a common law annihilating *all* the observations. The
//! positive case supplies a strict separator with an attained margin.
//!
//! The optional bilinear format uses F_ij = sign_ij * left_i ⊗ right_j.
//! This is the finite cancellation question in LARGEUR-LIBRE.md.
//! The numerical LP and the affine projections only propose candidates.
//! Neither participates in replay, which uses the original rationals.
//! A prescribed positive integer total selects the exact count variant.
use super::binary::{fields, signs, tuple};
use crate::api::q;
use crate::graph::{Mat, VecQ};
use crate::lp::{self, Engine, Form, LpProblem, Status};
use crate::witness::{nearest_rational, project_affine};
use rug::{Integer, Rational as Q};
use serde_json::{json, Value};

mod integer;

enum Geometry {
    Rows(Mat),
    Bilinear { table: Vec<Vec<u8>>, left: Mat, right: Mat },
}

struct Problem {
    data: Geometry,
    rows: usize,
    cols: usize,
}

struct Certificate {
    p: VecQ,
    a: VecQ,
}

struct ResultPair {
    defect: Q,
    moments: VecQ,
}

fn matrix(v: &Value) -> Result<Mat, String> {
    let a = v.as_array().filter(|a| !a.is_empty()).ok_or("expected nonempty rational matrix")?;
    let n = a[0].as_array().ok_or("expected rows of rationals")?.len();
    a.iter().map(|r| tuple(r, n)?.iter().map(q).collect()).collect()
}

fn strings(v: &[Q]) -> Vec<String> {
    v.iter().map(ToString::to_string).collect()
}

fn objective(v: &[Q]) -> Q {
    v.iter().fold(Q::new(), |s, x| s + x.clone().abs())
}

fn sign(v: &Q) -> Q {
    if v > &0 {
        1.into()
    } else if v < &0 {
        (-1).into()
    } else {
        Q::new()
    }
}

impl Problem {
    fn read(d: &Value) -> Result<Self, String> {
        if let Some(v) = d.get("vectors") {
            fields(d, &["vectors", "certificate"])?;
            let table = matrix(v)?;
            return Ok(Self { rows: table.len(), cols: table[0].len(), data: Geometry::Rows(table) });
        }
        fields(d, &["signs", "left", "right", "certificate"])?;
        let table = signs(&d["signs"])?;
        let left = matrix(&d["left"])?;
        let right = matrix(&d["right"])?;
        if left.len() != table.len() || right.len() != table[0].len() {
            return Err("sign dimensions do not match feature rows".into());
        }
        let rows = left.len().checked_mul(right.len()).ok_or("too many pairs")?;
        let cols = left[0].len().checked_mul(right[0].len()).ok_or("too many products")?;
        Ok(Self { rows, cols, data: Geometry::Bilinear { table, left, right } })
    }

    fn coefficient(&self, i: usize, j: usize) -> Q {
        match &self.data {
            Geometry::Rows(f) => f[i][j].clone(),
            Geometry::Bilinear { table, left, right } => {
                let (x, y) = (i / right.len(), i % right.len());
                let (u, v) = (j / right[0].len(), j % right[0].len());
                let z = Q::from(&left[x][u] * &right[y][v]);
                if table[x][y] == b'+' {
                    z
                } else {
                    -z
                }
            }
        }
    }

    fn certificate(&self, v: &Value) -> Result<Certificate, String> {
        fields(v, &["law", "weights"])?;
        let p = tuple(&v["law"], self.rows)?.iter().map(q).collect::<Result<_, _>>()?;
        let a = tuple(&v["weights"], self.cols)?.iter().map(q).collect::<Result<_, _>>()?;
        Ok(Certificate { p, a })
    }

    fn moments(&self, p: &[Q]) -> Option<VecQ> {
        if p.len() != self.rows || p.iter().any(|a| a < &0) || p.iter().fold(Q::new(), |s, x| s + x) != 1 {
            return None;
        }
        let mut v = vec![Q::new(); self.cols];
        for (i, t) in p.iter().enumerate().filter(|(_, t)| **t != 0) {
            for (j, m) in v.iter_mut().enumerate() {
                *m += self.coefficient(i, j) * t;
            }
        }
        Some(v)
    }

    fn dot(&self, i: usize, a: &[Q]) -> Q {
        a.iter().enumerate().filter(|(_, x)| **x != 0).fold(Q::new(), |s, (j, t)| s + self.coefficient(i, j) * t)
    }

    fn check(&self, c: &Certificate) -> Option<ResultPair> {
        if c.a.len() != self.cols || c.a.iter().any(|v| !(-1..=1).contains(v)) {
            return None;
        }
        let moments = self.moments(&c.p)?;
        let defect = objective(&moments);
        if (0..self.rows).any(|i| self.dot(i, &c.a) < defect) {
            return None;
        }
        Some(ResultPair { defect, moments })
    }

    fn atom(&self, i: usize) -> Certificate {
        let mut p = vec![Q::new(); self.rows];
        p[i] = 1.into();
        let a = (0..self.cols).map(|j| sign(&self.coefficient(i, j))).collect();
        Certificate { p, a }
    }

    // One observation has a closed form even for arbitrarily large
    // denominators or a gap too small to see as a double.
    fn scalar(&self) -> Certificate {
        let (mut lo, mut hi) = (0, 0);
        let mut x = self.coefficient(0, 0);
        let mut y = x.clone();
        for i in 1..self.rows {
            let z = self.coefficient(i, 0);
            if z < x {
                x = z;
                lo = i;
            } else if z > y {
                y = z;
                hi = i;
            }
        }
        if x >= 0 {
            return self.atom(lo);
        }
        if y <= 0 {
            return self.atom(hi);
        }
        let mut p = vec![Q::new(); self.rows];
        p[lo] = &y / Q::from(&y - &x);
        p[hi] = Q::from(1u32 - &p[lo]);
        Certificate { p, a: vec![Q::new()] }
    }

    // On a line segment the optimum is a clipped weighted median of
    // the zero crossings. A subgradient supplies the dual even at ties.
    fn segment(&self) -> Certificate {
        let mut crossings = Vec::new();
        let mut delta = Vec::with_capacity(self.cols);
        for j in 0..self.cols {
            let x = self.coefficient(0, j);
            let slope = self.coefficient(1, j) - &x;
            if slope != 0 {
                crossings.push((-x / &slope, slope.clone().abs()));
            }
            delta.push(slope);
        }
        crossings.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        let mut remaining = objective(&delta);
        let mut t = Q::new();
        for (root, w) in crossings {
            remaining -= w * 2;
            if remaining <= 0 {
                t = std::cmp::Ord::clamp(root, Q::new(), 1.into());
                break;
            }
        }
        let mut a: VecQ =
            delta.iter().enumerate().map(|(j, d)| sign(&(self.coefficient(0, j) + Q::from(&t * d)))).collect();
        let mut derivative = Q::new();
        let mut slack = Q::new();
        for (d, v) in delta.iter().zip(&a) {
            derivative += Q::from(d * v);
            if v == &0 {
                slack += d.clone().abs();
            }
        }
        if slack > 0 {
            let adjustment = std::cmp::Ord::clamp(-derivative / slack, (-1).into(), 1.into());
            for (d, v) in delta.iter().zip(&mut a) {
                if *v == 0 {
                    *v = sign(d) * &adjustment;
                }
            }
        }
        Certificate { p: vec![Q::from(1u32 - &t), t], a }
    }

    fn proposal(&self) -> Option<lp::SolutionLp> {
        let cap = self.rows.checked_mul(self.cols)?.checked_add(self.rows)?.checked_add(self.cols.checked_mul(2)?)?;
        i32::try_from(cap).ok()?;
        let scale = (0..self.rows).flat_map(|i| (0..self.cols).map(move |j| self.coefficient(i, j).abs())).max()?;
        if scale == 0 {
            return None;
        }
        let mut l = Vec::new();
        for i in 0..self.rows {
            for j in 0..self.cols {
                let v = (self.coefficient(i, j) / &scale).to_f64();
                if v != 0.0 {
                    l.push((i, j, v));
                }
            }
        }
        let problem = LpProblem {
            n_rows: self.rows,
            n_base: self.cols,
            l,
            psi: vec![0.0; self.rows],
            c: 0.0,
            form: Form::Margin,
        };
        // The unit box is part of the mathematical statement. Do not
        // enlarge it when a positive defect makes the box active.
        let rules = lp::Rules { max_doublings: 0, ..lp::Rules::standard() };
        let r = lp::solve_with(&problem, Engine::Auto, &rules);
        (r.status == Status::Optimal
            && r.primal.len() == self.cols
            && r.dual.len() == self.rows
            && r.primal.iter().chain(&r.dual).all(|x| x.is_finite()))
        .then_some(r)
    }

    // Complementary slackness identifies candidate affine faces. Project
    // both sides over Q, using only the indicated support and free columns.
    // The tolerances guess the faces; they do not occur in check().
    fn project(&self, sol: &lp::SolutionLp, seed: &Certificate, eps: f64, use_dual: bool) -> Option<Certificate> {
        let active: Vec<_> = (0..self.rows).filter(|&i| sol.dual[i] > eps).collect();
        if active.is_empty() {
            return None;
        }
        let mut eq = vec![vec![Q::from(1); active.len()]];
        let mut rhs = vec![Q::from(1)];
        for j in 0..self.cols {
            if sol.primal[j].abs() < 1.0 - eps || (use_dual && sol.box_dual.get(j)?.abs() <= eps) {
                eq.push(active.iter().map(|&i| self.coefficient(i, j)).collect());
                rhs.push(Q::new());
            }
        }
        let start: VecQ = active.iter().map(|&i| seed.p[i].clone()).collect();
        let x = project_affine(&eq, &rhs, &start)?;
        let mut p = vec![Q::new(); self.rows];
        for (&i, t) in active.iter().zip(x) {
            p[i] = t;
        }
        let moments = self.moments(&p)?;
        let defect = objective(&moments);
        let mut a = vec![Q::new(); self.cols];
        if defect == 0 {
            return Some(Certificate { p, a });
        }
        let mut free = Vec::new();
        for (j, m) in moments.iter().enumerate() {
            if m != &0 {
                a[j] = sign(m);
            } else if sol.primal[j].abs() >= 1.0 - eps {
                a[j] = sign(&seed.a[j]);
            } else {
                free.push(j);
            }
        }
        if !free.is_empty() {
            eq.clear();
            rhs.clear();
            for &i in &active {
                eq.push(free.iter().map(|&j| self.coefficient(i, j)).collect());
                rhs.push(defect.clone() - self.dot(i, &a));
            }
            let start: VecQ = free.iter().map(|&j| seed.a[j].clone()).collect();
            let x = project_affine(&eq, &rhs, &start)?;
            for (&j, t) in free.iter().zip(x) {
                a[j] = t;
            }
        }
        Some(Certificate { p, a })
    }

    fn discover(&self) -> Option<(Certificate, ResultPair)> {
        let easy = if self.cols == 1 {
            self.scalar()
        } else if self.rows == 2 {
            self.segment()
        } else {
            let i = (0..self.rows)
                .min_by_key(|&i| (0..self.cols).fold(Q::new(), |s, j| s + self.coefficient(i, j).abs()))?;
            self.atom(i)
        };
        if let Some(result) = self.check(&easy) {
            return Some((easy, result));
        }
        let sol = self.proposal()?;
        for exponent in crate::witness::Rules::standard().denominators_log2 {
            let bound = Integer::from(1) << exponent;
            let round = |v: &[f64]| v.iter().map(|&x| nearest_rational(x, &bound)).collect::<VecQ>();
            let mut start = Certificate { p: round(&sol.dual), a: round(&sol.primal) };
            if self.moments(&start.p).is_some_and(|v| objective(&v) == 0) {
                start.a.fill(Q::new());
            }
            if let Some(result) = self.check(&start) {
                return Some((start, result));
            }
            for eps in [1e-8, 1e-11, 0.] {
                for use_dual in [true, false] {
                    if let Some(c) = self.project(&sol, &start, eps, use_dual) {
                        if let Some(result) = self.check(&c) {
                            return Some((c, result));
                        }
                    }
                }
            }
        }
        None
    }
}

/// A missing certificate requests discovery. Failed discovery is inconclusive.
/// Replay rejects malformed data or a gap between the two rational bounds.
pub fn call_json(d: &Value) -> Result<Value, String> {
    if d.get("total").is_some() {
        return integer::call_json(d);
    }
    let prob = Problem::read(d)?;
    let (c, r) = if let Some(v) = d.get("certificate") {
        let c = prob.certificate(v)?;
        let r = prob.check(&c).ok_or("invalid probability, weights, or nonzero duality gap")?;
        (c, r)
    } else if let Some(pair) = prob.discover() {
        pair
    } else {
        return Ok(json!({"verdict":"not_concluded"}));
    };
    Ok(json!({
        "verdict":"proved",
        "outcome":if r.defect==0 {"contact"} else {"separated"},
        "defect":r.defect.to_string(),
        "moments":strings(&r.moments),
        "certificate":{"law":strings(&c.p),"weights":strings(&c.a)}
    }))
}
