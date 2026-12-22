//! Projection to a stable span of one or two affine observations. All
//! identities are checked coefficient by coefficient, including constants.
use super::{
    cone::{Cone, Matrix},
    fields, row,
    surd::Root,
    tuple, Row, Rules, Trace, Q,
};
use rug::Integer;
use serde_json::{json, Value};

pub(super) struct System {
    pub goal: Row,
    pub modes: Vec<Vec<Row>>,
}

pub(super) fn dot(r: &[Q], x: &[Q]) -> Q {
    debug_assert_eq!(r.len(), x.len() + 1);
    r[1..].iter().zip(x).fold(r[0].clone(), |v, (a, b)| v + a.clone() * b)
}

pub(super) fn pull(f: &[Q], m: &[Row]) -> Row {
    let mut res = vec![Q::new(); f.len()];
    res[0] = f[0].clone();
    for (a, r) in f[1..].iter().zip(m).filter(|(a, _)| **a != 0) {
        for (c, b) in res.iter_mut().zip(r) {
            *c += a.clone() * b;
        }
    }
    res
}

fn multiple(r: &[Q], f: &[Q]) -> Option<Q> {
    let a = f.iter().position(|v| v != &0).map(|p| r[p].clone() / &f[p]).unwrap_or_default();
    r.iter().zip(f).all(|(x, b)| x == &(a.clone() * b)).then_some(a)
}

pub(super) struct Chart {
    pub h: Row,
    pub g: Row,
    i: usize,
    j: usize,
    det: Q,
}

impl Chart {
    fn new(h: Row, g: Row) -> Option<Self> {
        // Prefer independent gradients. Column zero is the constant and
        // is used only if the chart has no two-dimensional affine image.
        let i = (1..h.len()).chain([0]).find(|&k| h[k] != 0)?;
        let (j, det) = (1..h.len()).chain([0]).find_map(|j| {
            let d = h[i].clone() * &g[j] - h[j].clone() * &g[i];
            (d != 0).then_some((j, d))
        })?;
        Some(Self { h, g, i, j, det })
    }

    pub(super) fn affine(&self, r: &[Q]) -> Option<([Q; 2], Q)> {
        let (i, j) = (self.i, self.j);
        let x = (r[i].clone() * &self.g[j] - r[j].clone() * &self.g[i]) / &self.det;
        let y = (self.h[i].clone() * &r[j] - self.h[j].clone() * &r[i]) / &self.det;
        if !self.h.iter().zip(&self.g).zip(r).skip(1).all(|((a, b), c)| x.clone() * a + y.clone() * b == *c) {
            return None;
        }
        let shift = r[0].clone() - x.clone() * &self.h[0] - y.clone() * &self.g[0];
        Some(([x, y], shift))
    }

    fn coordinates(&self, r: &[Q]) -> Option<[Q; 2]> {
        let (a, c) = self.affine(r)?;
        (c == 0).then_some(a)
    }

    fn transfers(&self, system: &System, cone: &Cone, trace: &mut Trace) -> bool {
        if !self.affine(&system.goal).is_some_and(|(a, c)| c >= 0 && cone.implies(&a)) {
            return false;
        }
        system.modes.iter().all(|m| {
            let Some((a, c)) = self.affine(&pull(&self.h, m)) else { return false };
            let Some((b, d)) = self.affine(&pull(&self.g, m)) else { return false };
            cone.contains(c, d) && cone.preserved(&[Matrix([a, b])], trace)
        })
    }

    fn project(&self, system: &System) -> Option<Vec<Matrix>> {
        system
            .modes
            .iter()
            .map(|m| Some(Matrix([self.coordinates(&pull(&self.h, m))?, self.coordinates(&pull(&self.g, m))?])))
            .collect()
    }
}

pub(super) enum Span {
    Line { rank: usize, nonnegative: bool },
    Plane { chart: Chart, modes: Vec<Matrix> },
    Higher,
}

impl System {
    pub fn read(d: &Value) -> Result<Self, String> {
        let width = d["goal"]
            .as_array()
            .filter(|a| (2..=Rules::DIMENSION + 1).contains(&a.len()))
            .ok_or("invalid goal dimension")?
            .len();
        let goal = row(&d["goal"], width, Rules::INPUT_BYTES)?;
        let list =
            d["modes"].as_array().filter(|v| (1..=Rules::MODES).contains(&v.len())).ok_or("invalid mode count")?;
        let modes = list
            .iter()
            .map(|m| {
                tuple(m, width - 1)?
                    .iter()
                    .map(|r| row(r, width, Rules::INPUT_BYTES))
                    .collect::<Result<Vec<_>, String>>()
            })
            .collect::<Result<Vec<_>, String>>()?;
        let obj = Self { goal, modes };
        obj.check_scale(&[])?;
        Ok(obj)
    }

    pub fn check_scale(&self, start: &[Q]) -> Result<(), String> {
        let mut common = Integer::from(1);
        for c in self.modes.iter().flatten().flatten().chain(&self.goal).chain(start) {
            common.lcm_mut(c.denom());
            if common.significant_bits() > Rules::SCALE_BITS {
                return Err("denominator scale too large".into());
            }
        }
        Ok(())
    }

    // With g = h after one letter, a common fixed value of (h,g)
    // has equal coordinates. The strengthened goal is sufficient only.
    pub fn strengthen(&self, trace: &mut Trace) -> Result<Option<Lemma>, String> {
        let Some(mut chart) = self
            .modes
            .iter()
            .filter_map(|m| Chart::new(self.goal.clone(), pull(&self.goal, m)))
            .find(|c| c.i > 0 && c.j > 0)
        else {
            return Ok(None);
        };
        let mut center = None;
        for m in &self.modes {
            for form in [&chart.h, &chart.g] {
                let Some(([a, b], offset)) = chart.affine(&pull(form, m)) else { return Ok(None) };
                let gap = Q::from(1) - a - b;
                if gap == 0 {
                    if offset != 0 {
                        return Ok(None);
                    }
                } else {
                    let p = offset / gap;
                    if p < 0 || center.as_ref().is_some_and(|q| *q != p) {
                        return Ok(None);
                    }
                    center = Some(p);
                }
            }
        }
        let Some(p) = center else { return Ok(None) };
        chart.h[0] -= &p;
        chart.g[0] -= p;
        if [&chart.h[0], &chart.g[0]].iter().any(|a| a.to_string().len() > Rules::FORM_BYTES) {
            return Ok(None);
        }
        let Some(modes) = chart.project(self) else { return Ok(None) };
        Ok(Some(Lemma::Plane { chart, cone: Box::new(Cone::greatest(&modes, trace)?) }))
    }

    pub fn span(&self) -> Span {
        let mut nonnegative = true;
        for m in &self.modes {
            let g = pull(&self.goal, m);
            if let Some(a) = multiple(&g, &self.goal) {
                nonnegative &= a >= 0;
            } else {
                let Some(chart) = Chart::new(self.goal.clone(), g) else { return Span::Higher };
                return match chart.project(self) {
                    None => Span::Higher,
                    Some(modes) => Span::Plane { chart, modes },
                };
            }
        }
        Span::Line { rank: usize::from(self.goal.iter().any(|a| a != &0)), nonnegative }
    }
}

pub(super) enum Lemma {
    Line { h: Row, equality: bool },
    Plane { chart: Chart, cone: Box<Cone> },
}

fn strings(r: &Row) -> Vec<String> {
    r.iter().map(ToString::to_string).collect()
}

impl Lemma {
    pub fn read(v: &Value) -> Result<Self, String> {
        let width = v["first"]
            .as_array()
            .filter(|a| (2..=Rules::DIMENSION + 1).contains(&a.len()))
            .ok_or("invalid first form")?
            .len();
        let h = row(&v["first"], width, Rules::FORM_BYTES)?;
        match v["shape"].as_str() {
            Some(shape @ ("halfspace" | "kernel")) => {
                fields(v, &["shape", "first"])?;
                Ok(Self::Line { h, equality: shape == "kernel" })
            }
            Some(shape @ ("apex" | "wedge")) => {
                let g = row(&v["second"], width, Rules::FORM_BYTES)?;
                let chart = Chart::new(h, g).ok_or("dependent forms")?;
                let cone = if shape == "apex" {
                    fields(v, &["shape", "first", "second"])?;
                    Cone::Apex
                } else {
                    fields(v, &["shape", "first", "second", "lower", "upper"])?;
                    Cone::valid_range(Root::read(&v["lower"])?, Root::read(&v["upper"])?)?
                };
                Ok(Self::Plane { chart, cone: Box::new(cone) })
            }
            _ => Err("invalid lemma type".into()),
        }
    }

    pub fn data(&self) -> Value {
        match self {
            Self::Line { h, equality } => json!({"shape":if *equality {"kernel"}else{"halfspace"},"first":strings(h)}),
            Self::Plane { chart, cone } => {
                let mut v = json!({"shape":"apex","first":strings(&chart.h),"second":strings(&chart.g)});
                if let Cone::Range { lower, upper } = cone.as_ref() {
                    v["shape"] = json!("wedge");
                    v["lower"] = lower.data();
                    v["upper"] = upper.data();
                }
                v
            }
        }
    }

    pub fn admits(&self, start: &[Q]) -> bool {
        match self {
            Self::Line { h, equality } => {
                if h.len() != start.len() + 1 {
                    return false;
                }
                let a = dot(h, start);
                a == 0 || (!*equality && a > 0)
            }
            Self::Plane { chart, cone } => {
                chart.h.len() == start.len() + 1 && cone.contains(dot(&chart.h, start), dot(&chart.g, start))
            }
        }
    }

    /// Sufficient local conditions only. The supplied forms need not be
    /// observations of the current alphabet. Trust no projection from disk.
    pub fn valid(&self, system: &System, trace: &mut Trace) -> bool {
        match self {
            Self::Line { h, equality } => {
                let covered = |r: &Row, invariant: bool| {
                    let Some(a) = multiple(&r[1..], &h[1..]) else { return false };
                    let slack = r[0].clone() - a.clone() * &h[0];
                    (*equality || a >= 0) && slack >= 0 && (!invariant || !*equality || slack == 0)
                };
                h.len() == system.goal.len()
                    && (if h[1..].iter().all(|x| *x == 0) {
                        let stable = |r: &Row| multiple(r, h).is_some_and(|a| *equality || a >= 0);
                        stable(&system.goal) && system.modes.iter().all(|m| stable(&pull(h, m)))
                    } else {
                        covered(&system.goal, false) && system.modes.iter().all(|m| covered(&pull(h, m), true))
                    })
            }
            Self::Plane { chart, cone } => chart.h.len() == system.goal.len() && chart.transfers(system, cone, trace),
        }
    }
}

impl Span {
    pub fn learn(self, system: &System, trace: &mut Trace) -> Result<Option<(usize, Lemma)>, String> {
        Ok(Some(match self {
            Self::Higher => return Ok(None),
            Self::Line { rank, nonnegative } => (rank, Lemma::Line { h: system.goal.clone(), equality: !nonnegative }),
            Self::Plane { chart, modes } => (2, Lemma::Plane { chart, cone: Box::new(Cone::greatest(&modes, trace)?) }),
        }))
    }
}
