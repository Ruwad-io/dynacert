//! Sparse set covering for a family of candidate columns. Both runs use
//! the same incidence matrix. The caller must replay the integral selection
//! and all lower-bound certificates without trusting any solver status.
use highs::{ColProblem, HighsModelStatus, Sense};

pub(crate) struct Limits {
    pub nodes: i32,
    pub seconds: f64,
}

pub(crate) struct Problem<'a> {
    pub rows: usize,
    /// Row indices in each column. The caller supplies distinct, in-range entries.
    pub columns: &'a [Vec<usize>],
    /// Costs are small nonnegative integers. The integer objective breaks ties
    /// using the number of columns. Its multiplier dominates every tie score.
    pub costs: &'a [u64],
}

impl Problem<'_> {
    fn solve(&self, integer: bool, limits: &Limits) -> Option<highs::Solution> {
        if self.rows == 0 || self.columns.len() != self.costs.len() {
            return None;
        }
        let mut model = ColProblem::default();
        let rows: Vec<_> = (0..self.rows).map(|_| model.add_row(1.0..)).collect();
        let scale = self.columns.len() as f64 + 1.0;
        for (c, &price) in self.columns.iter().zip(self.costs) {
            let entries = c.iter().map(|&i| (rows[i], 1.0));
            if integer {
                model.add_integer_column(price as f64 * scale + 1.0, 0.0..=1.0, entries);
            } else {
                // In the relaxation a positive upper bound is unnecessary.
                // Omitting it makes row duals sufficient for a packing witness.
                model.add_column(price as f64, 0.0.., entries);
            }
        }
        let mut m = model.try_optimise(Sense::Minimise).ok()?;
        m.make_quiet();
        m.try_set_option("parallel", "off").ok()?;
        m.try_set_option("time_limit", limits.seconds).ok()?;
        if integer {
            m.try_set_option("mip_max_nodes", limits.nodes).ok()?;
            m.try_set_option("mip_rel_gap", 0.0).ok()?;
            m.try_set_option("mip_abs_gap", 0.0).ok()?;
        } else {
            m.try_set_option("solver", "simplex").ok()?;
        }
        let solved = m.try_solve().ok()?;
        if solved.status() != HighsModelStatus::Optimal {
            return None;
        }
        Some(solved.get_solution())
    }

    pub(crate) fn prices(&self, limits: &Limits) -> Option<Vec<f64>> {
        Some(self.solve(false, limits)?.dual_rows().to_vec())
    }

    pub(crate) fn selected(&self, limits: &Limits) -> Option<Vec<usize>> {
        let solution = self.solve(true, limits)?;
        Some(
            solution
                .columns()
                .iter()
                .enumerate()
                .filter_map(|(i, &v)| (v.is_finite() && v > 0.5).then_some(i))
                .collect(),
        )
    }
}
