//! Largest invariant cone in the nonnegative quadrant of a two-form chart.
use super::{surd::Root, Rules, Trace, Q};

#[derive(Clone, Debug)]
pub(super) struct Matrix(pub [[Q; 2]; 2]);

#[derive(Clone, Debug)]
pub(super) enum Cone {
    Apex,
    Range { lower: Root, upper: Root },
}

fn ray(start: i32) -> Root {
    Root::rational(Q::from(start))
}

fn eval(row: &[Q; 2], t: &Root) -> Root {
    t.affine(row[0].clone() - &row[1], &row[1])
}

impl Matrix {
    fn det(&self) -> Q {
        let [[a, b], [c, d]] = &self.0;
        a.clone() * d - b.clone() * c
    }

    fn product(&self, rhs: &Self) -> Self {
        Self(std::array::from_fn(|i| {
            std::array::from_fn(|j| self.0[i][0].clone() * &rhs.0[0][j] + self.0[i][1].clone() * &rhs.0[1][j])
        }))
    }

    // First coordinate and sum of the image of (t,1-t).
    fn image(&self, t: &Root) -> (Root, Root) {
        let [[a, b], [c, d]] = &self.0;
        (eval(&self.0[0], t), eval(&[a.clone() + c, b.clone() + d], t))
    }

    // det((t,1-t), B*(t,1-t)) = A t^2 + H t + K.
    // Includes kernel directions of rank-one matrices.
    fn fixed(&self, out: &mut Vec<Root>) {
        let [[a, b], [c, d]] = &self.0;
        let qa = a.clone() + c - b - d;
        let qh = d.clone() - a + b.clone() * 2i32;
        let qk = -b.clone();
        if qa == 0 {
            if qh != 0 {
                out.push(Root::rational(-qk / qh));
            }
            return;
        }
        let disc = qh.clone().square() - qa.clone() * qk * 4i32;
        if disc >= 0 {
            let factor = (qa * 2i32).recip();
            let x = -qh * &factor;
            out.push(Root::new(x.clone(), factor.clone(), disc.clone()));
            out.push(Root::new(x, -factor, disc));
        }
    }

    fn inverse_direction(&self, x: &Root) -> Option<Root> {
        let [[a, b], [c, d]] = &self.0;
        let adj = Self([[d.clone(), -b.clone()], [-c.clone(), a.clone()]]);
        let (y, s) = adj.image(x);
        y.ratio(&s)
    }
}

fn candidates(modes: &[Matrix]) -> Vec<Root> {
    let (zero, one) = (ray(0), ray(1));
    let inside = |v: &Root| v >= &zero && v <= &one;
    let mut anchors = vec![zero.clone(), one.clone()];
    for b in modes {
        b.fixed(&mut anchors);
    }
    anchors.retain(inside);
    anchors.sort();
    anchors.dedup();
    let mut out = anchors.clone();
    let reversing: Vec<_> = modes.iter().filter(|b| b.det() < 0).collect();
    for b in modes.iter().filter(|b| b.det() != 0) {
        out.extend(anchors.iter().filter_map(|x| b.inverse_direction(x)));
    }
    for b in &reversing {
        for c in &reversing {
            b.product(c).fixed(&mut out);
        }
    }
    out.retain(inside);
    out.sort();
    out.dedup();
    out
}

impl Cone {
    pub fn valid_range(lower: Root, upper: Root) -> Result<Self, String> {
        if lower < ray(0) || upper > ray(1) || lower > upper {
            return Err("invalid ray interval".into());
        }
        Ok(Self::Range { lower, upper })
    }

    fn test(y: &Root, s: &Root, lower: &Root, upper: &Root) -> bool {
        !s.sign().is_lt() && !Root::compare(y, s, lower).is_lt() && !Root::compare(y, s, upper).is_gt()
    }

    pub fn contains(&self, a: Q, b: Q) -> bool {
        match self {
            Self::Apex => a == 0 && b == 0,
            Self::Range { lower, upper } => {
                Self::test(&Root::rational(a.clone()), &Root::rational(a + b), lower, upper)
            }
        }
    }

    pub fn implies(&self, observation: &[Q; 2]) -> bool {
        match self {
            Self::Apex => true,
            Self::Range { lower, upper } => [lower, upper].iter().all(|t| !eval(observation, t).sign().is_lt()),
        }
    }

    pub fn preserved(&self, modes: &[Matrix], trace: &mut Trace) -> bool {
        match self {
            Self::Apex => true,
            Self::Range { lower, upper } => Self::stable(lower, upper, modes, trace),
        }
    }

    fn stable(lower: &Root, upper: &Root, modes: &[Matrix], trace: &mut Trace) -> bool {
        modes.iter().all(|b| {
            [lower, upper].iter().all(|t| {
                trace.images += 1;
                let (y, s) = b.image(t);
                Self::test(&y, &s, lower, upper)
            })
        })
    }

    /// The empty section denotes the origin, not the empty set.
    pub fn greatest(modes: &[Matrix], trace: &mut Trace) -> Result<Self, String> {
        let (zero, one) = (ray(0), ray(1));
        trace.intervals += 1;
        if Self::stable(&zero, &one, modes, trace) {
            return Ok(Self::Range { lower: zero, upper: one });
        }
        let all = candidates(modes);
        trace.directions += all.len();
        // Exhaustiveness comes from the boundary-contact theorem. A work
        // guard must never turn a truncated list into a maximality claim.
        for (i, lower) in all.iter().enumerate() {
            for upper in all[i..].iter().rev() {
                if i == 0 && upper == &one {
                    continue;
                }
                if trace.images >= Rules::IMAGES {
                    return Err("ray search limit".into());
                }
                trace.intervals += 1;
                if Self::stable(lower, upper, modes, trace) {
                    return Ok(Self::Range { lower: lower.clone(), upper: upper.clone() });
                }
            }
        }
        Ok(Self::Apex)
    }
}

impl Cone {
    // Independent of the traversal and choice of endpoints in greatest().
    // Any safe nonzero pair must belong to at least one candidate section.
    pub fn excludes(modes: &[Matrix], a: Q, b: Q, trace: &mut Trace) -> Result<bool, String> {
        if a < 0 || b < 0 {
            return Ok(true);
        }
        if a == 0 && b == 0 {
            return Ok(false);
        }
        let t = Root::rational(a.clone() / (a + b));
        let all = candidates(modes);
        trace.directions += all.len();
        for lower in all.iter().filter(|x| **x <= t) {
            for upper in all.iter().filter(|x| **x >= t) {
                if trace.images >= Rules::IMAGES {
                    return Err("ray exclusion limit".into());
                }
                trace.intervals += 1;
                if Self::stable(lower, upper, modes, trace) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}
