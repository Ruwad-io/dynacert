//! Sharp worst floor from block energies and products of weighted norms.
//! A conic proposal, then two independent rational inequalities.
use super::{
    binary::{fields, tuple},
    local_repair::approx,
};
use crate::{
    api::q,
    lp::{
        conic::{self, Cone, ConicProblem},
        Rules, Status,
    },
};
use rug::{Integer, Rational as Q};
use serde_json::{json, Value};

const MAX_DIGITS: usize = 160;
const MAX_SIZE: usize = 512;
// Precision of a one-sided dyadic bound on square roots, not a sign tolerance.
const BITS: u32 = 128;

type Pair = (Vec<Q>, Vec<Q>);
struct Model {
    d: Vec<Q>,
    channels: Vec<Pair>,
    controls: Vec<Vec<Q>>,
}

fn vector(v: &Value, n: usize) -> Result<Vec<Q>, String> {
    tuple(v, n)?
        .iter()
        .map(|x| {
            if x.as_str().is_some_and(|s| s.len() > MAX_DIGITS) {
                return Err("coefficient too long".into());
            }
            q(x)
        })
        .collect()
}
fn dot(a: &[Q], b: &[Q]) -> Q {
    a.iter().zip(b).map(|(x, y)| x.clone() * y).sum()
}
fn strings(x: &[Q]) -> Vec<String> {
    x.iter().map(ToString::to_string).collect()
}

impl Model {
    fn read(v: &Value) -> Result<Self, String> {
        let n =
            v["diagonal"].as_array().filter(|a| !a.is_empty() && a.len() <= MAX_SIZE).ok_or("invalid diagonal")?.len();
        let d = vector(&v["diagonal"], n)?;
        let pairs = v["channels"].as_array().filter(|a| a.len() <= MAX_SIZE).ok_or("invalid channel count")?;
        let mut channels = Vec::new();
        for pair in pairs {
            let ab = tuple(pair, 2)?;
            let a = vector(&ab[0], n)?;
            let b = vector(&ab[1], n)?;
            if a.iter().chain(&b).any(|x| *x < 0) {
                return Err("negative squared norm weight".into());
            }
            channels.push((a, b));
        }
        let mut controls = Vec::new();
        if let Some(h) = v.get("controls") {
            for raw in h.as_array().filter(|v| !v.is_empty() && v.len() <= MAX_SIZE).ok_or("invalid control count")? {
                let profile = vector(raw, n)?;
                if profile.iter().any(|x| *x < 0) {
                    return Err("negative control".into());
                }
                controls.push(profile);
            }
        }
        Ok(Self { d, channels, controls })
    }

    fn program(&self) -> ConicProblem {
        // Maximize g with g + sum(t A + s B) <= d.  t s >= 1
        // is the Lorentz constraint (t+s, t-s, 2).
        let n = self.d.len();
        let start = 1 + 2 * self.channels.len();
        let dim = start + self.controls.len();
        let mut objective = vec![0.; dim];
        objective[0] = -1.;
        let mut p = ConicProblem {
            n_vars: dim,
            q: objective,
            a: (0..n).map(|i| (i, 0, 1.)).collect(),
            b: self.d.iter().map(Q::to_f64).collect(),
            cones: vec![Cone::Nonnegative(n)],
        };
        for (e, (a, b)) in self.channels.iter().enumerate() {
            let col = 1 + 2 * e;
            for (j, values) in [(col, a), (col + 1, b)] {
                for (i, c) in values.iter().enumerate() {
                    if *c != 0 {
                        p.a.push((i, j, c.to_f64()))
                    }
                }
            }
            let r = p.b.len();
            p.b.extend([0., 0., 2.]);
            p.a.extend([(r, col, -1.), (r, col + 1, -1.), (r + 1, col, -1.), (r + 1, col + 1, 1.)]);
            p.cones.push(Cone::Lorentz3);
        }
        if !self.controls.is_empty() {
            // The input profiles include the full budget. Nonnegative shares sum to at most one.
            let r = p.b.len();
            p.b.push(1.);
            p.b.resize(r + 1 + self.controls.len(), 0.);
            p.cones.push(Cone::Nonnegative(1 + self.controls.len()));
            for (j, h) in self.controls.iter().enumerate() {
                p.a.push((r, start + j, 1.));
                p.a.push((r + 1 + j, start + j, -1.));
                for (i, c) in h.iter().enumerate() {
                    if *c != 0 {
                        p.a.push((i, start + j, -c.to_f64()));
                    }
                }
            }
        }
        p
    }

    fn propose(&self) -> Value {
        let rules = Rules::standard();
        let n = self.d.len();
        let mut t = vec![Q::from(1); self.channels.len()];
        let mut p = vec![Q::new(); n];
        p[self.d.iter().enumerate().min_by_key(|(_, x)| *x).unwrap().0] = Q::from(1);
        let mut shares = vec![Q::from(1); self.controls.len()];
        if !self.channels.is_empty() || !shares.is_empty() {
            let sol = conic::solve(&self.program(), rules.tolerance, rules.max_iterations);
            if sol.status == Status::Optimal && sol.x.len() == 1 + 2 * t.len() + shares.len() && sol.z.len() >= n {
                for (e, x) in t.iter_mut().enumerate() {
                    if let Some(y) =
                        approx(sol.x[1 + 2 * e], 1e-10).filter(|v| v > &0 && v.to_string().len() <= MAX_DIGITS)
                    {
                        *x = y;
                    }
                }
                let weights: Vec<_> =
                    sol.x[1 + 2 * t.len()..].iter().map(|z| Q::from((z.clamp(0., 1.) * 1e12).round() as u64)).collect();
                if weights.iter().any(|x| *x > 0) {
                    shares = weights;
                }
                // A common denominator keeps exact replay compact.
                let mass: Vec<_> =
                    sol.z[..n].iter().map(|z| Q::from((z.clamp(0., 1.) * 1e12).round() as u64)).collect();
                if mass.iter().any(|a| *a > 0) {
                    p = mass
                }
            }
        }
        let mut c = json!({"multipliers":strings(&t),"mass":strings(&p)});
        if !shares.is_empty() {
            c["shares"] = json!(strings(&shares));
        }
        c
    }

    fn judge(&self, c: &Value) -> Result<Value, String> {
        let keys = ["multipliers", "mass", "shares"];
        fields(c, if self.controls.is_empty() { &keys[..2] } else { &keys })?;
        let t = vector(&c["multipliers"], self.channels.len())?;
        let mut p = vector(&c["mass"], self.d.len())?;
        let total = p.iter().cloned().sum::<Q>();
        if t.iter().any(|x| *x <= 0) || p.iter().any(|x| *x < 0) || total <= 0 {
            return Err("invalid multipliers or mass".into());
        }
        for z in &mut p {
            *z /= &total
        }
        let mut rows = self.d.clone();
        let mut upper = dot(&p, &self.d);
        for ((a, b), x) in self.channels.iter().zip(&t) {
            for ((g, u), v) in rows.iter_mut().zip(a).zip(b) {
                *g -= u.clone() * x + v.clone() / x;
            }
            let scaled = (dot(&p, a) * dot(&p, b)) << (2 * BITS);
            let root = Integer::from(scaled.numer() / scaled.denom()).sqrt();
            upper -= Q::from(root) >> (BITS - 1);
        }
        if !self.controls.is_empty() {
            let shares = vector(&c["shares"], self.controls.len())?;
            let sum = shares.iter().cloned().sum::<Q>();
            if sum <= 0 || shares.iter().any(|z| *z < 0) {
                return Err("invalid control shares".into());
            }
            // A feasible allocation gives a lower bound. On a given
            // distribution the best controller could spend everything on one profile.
            for (h, w) in self.controls.iter().zip(shares) {
                let fraction = w / &sum;
                for (row, v) in rows.iter_mut().zip(h) {
                    *row += v.clone() * &fraction;
                }
            }
            upper += self.controls.iter().map(|h| dot(&p, h)).max().unwrap();
        }
        let lower = rows.iter().min().unwrap();
        if lower > &upper {
            return Err("inconsistent bounds".into());
        }
        let verdict = if lower > &0 {
            "positive"
        } else if upper < 0 {
            "negative"
        } else if *lower == 0 && upper == 0 {
            "zero"
        } else {
            "inconclusive"
        };
        Ok(json!({"verdict":verdict,"lower":lower.to_string(),"upper":upper.to_string(),"certificate":c}))
    }
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let keys = ["task", "diagonal", "channels", "controls", "certificate"];
    let model = Model::read(d)?;
    match d["task"].as_str() {
        Some("search") => {
            fields(d, &keys[..4])?;
            model.judge(&model.propose())
        }
        Some("verify") => {
            fields(d, &keys)?;
            model.judge(&d["certificate"])
        }
        _ => Err("expected search or verify".into()),
    }
}
