//! Candidate distributions for finite matrix games. Entries in [-1,1].
//! Only the shared LP interface is used. Callers must bound both payoffs
//! in exact rationals, even for an apparently optimal numerical solution.
use super::{
    local_repair::approx,
    probability::{dot, Matrix, Row},
};
use crate::lp::{self, Engine, Form, LpProblem, Status};
use rug::Rational as Q;

pub(super) struct Mix {
    pub row: Row,
    pub column: Row,
}

impl Mix {
    // Shift to [1,3]. For y=1+a in [0,2]^n, maximize the minimum of
    // all shifted payoffs and 1-sum(y). At optimum the latter is tight,
    // with 0<sum(y)<1. Normalizing y and the payoff multipliers therefore
    // gives the two strategies. The numerical result remains untrusted.
    const SHIFT: f64 = 2.;
    // Same proposals as local_repair. The last trial keeps all binary digits.
    const TOLERANCES: [f64; 3] = [1e-8, 1e-11, 0.];

    pub fn pure(n: usize, i: usize) -> Row {
        let mut r = vec![Q::new(); n];
        r[i] = Q::from(1);
        r
    }

    fn normalized(values: &[f64], eps: f64) -> Option<Row> {
        let mut w = values.iter().map(|&v| approx(v.max(0.), eps)).collect::<Option<Row>>()?;
        let sum: Q = w.iter().sum();
        if sum <= 0 || w.iter().any(|x| *x < 0) {
            return None;
        }
        for v in &mut w {
            *v /= &sum;
        }
        Some(w)
    }

    fn gap(&self, cols: &Matrix) -> Q {
        let low = cols.iter().map(|c| dot(c, &self.row)).min().unwrap();
        let high = (0..self.row.len())
            .map(|i| cols.iter().zip(&self.column).map(|(c, p)| p.clone() * &c[i]).sum::<Q>())
            .max()
            .unwrap();
        high - low
    }

    /// The row player maximizes, the column player minimizes. Columns
    /// are stored individually. A pure fallback always exists for a
    /// nonempty finite game and can be evaluated even if both LPs fail.
    pub fn propose(cols: &Matrix) -> Self {
        let n = cols[0].len();
        let m = cols.len();
        let (i, lo) = (0..n).map(|i| (i, cols.iter().map(|c| &c[i]).min().unwrap())).max_by_key(|x| x.1).unwrap();
        let (j, hi) =
            cols.iter().enumerate().map(|(j, col)| (j, col.iter().max().unwrap())).min_by_key(|x| x.1).unwrap();
        let mut best = Self { row: Self::pure(n, i), column: Self::pure(m, j) };
        if lo == hi {
            return best;
        }
        let mut l = Vec::with_capacity(n * (m + 1));
        let mut psi = Vec::with_capacity(m + 1);
        for (j, c) in cols.iter().enumerate() {
            let mut s = 0.;
            for (i, p) in c.iter().enumerate() {
                let v = Self::SHIFT + p.to_f64();
                s += v;
                l.push((j, i, v));
            }
            psi.push(s);
        }
        for i in 0..n {
            l.push((m, i, -1.));
        }
        psi.push(1. - n as f64);
        let problem = LpProblem { n_rows: m + 1, n_base: n, l, psi, c: 0., form: Form::Margin };
        let rules = lp::Rules { bound_a: 1., max_doublings: 0, ..lp::Rules::standard() };
        let sol = lp::solve_with(&problem, Engine::Auto, &rules);
        if sol.status != Status::Optimal || sol.primal.len() != n || sol.dual.len() != m + 1 {
            return best;
        }
        let y = sol.primal.iter().map(|a| 1. + a).collect::<Vec<_>>();
        let mut gap = hi.clone() - lo;
        for eps in Self::TOLERANCES {
            if let (Some(row), Some(column)) = (Self::normalized(&y, eps), Self::normalized(&sol.dual[..m], eps)) {
                let mix = Self { row, column };
                let d = mix.gap(cols);
                if d == 0 {
                    return mix;
                }
                if d < gap {
                    best = mix;
                    gap = d;
                }
            }
        }
        best
    }
}
