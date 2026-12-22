//! Directed products of nonnegative transition matrices. The row
//! deficit contains the entire rounding error, including reused powers.
use super::{mechanical::Product, probability::Matrix};
use rug::{Integer, Rational as Q};

#[derive(Clone)]
pub(super) struct Grid {
    n: usize,
    bits: u32,
    data: Vec<Integer>,
}

impl Grid {
    /// Input has already been checked to be row stochastic.
    pub fn from_matrix(a: &Matrix, bits: u32) -> Self {
        debug_assert!(a.iter().all(|row| row.len() == a.len()));
        let data = a.iter().flatten().map(|x| Integer::from(x.numer() << bits) / x.denom()).collect();
        Self { n: a.len(), bits, data }
    }

    /// The exact total mass is one. The two lower bounds for the
    /// event and its complement determine an outward enclosure.
    pub fn read(&self, prior: &[Q], marked: &[bool]) -> (Q, Q) {
        debug_assert_eq!(prior.len(), self.n);
        debug_assert_eq!(marked.len(), self.n);
        let mut totals = [Q::new(), Q::new()];
        for (row, p) in self.data.chunks_exact(self.n).zip(prior) {
            if p == &0 {
                continue;
            }
            let mut line = [Integer::new(), Integer::new()];
            for (x, &yes) in row.iter().zip(marked) {
                line[usize::from(yes)] += x;
            }
            for (t, count) in totals.iter_mut().zip(line) {
                *t += p.clone() * count;
            }
        }
        let [no, yes] = totals;
        (yes >> self.bits, Q::from(1) - (no >> self.bits))
    }
}

impl Product for Grid {
    fn unit(&self) -> Self {
        let n = self.n;
        let mut data = vec![Integer::new(); n * n];
        for i in 0..n {
            data[i * (n + 1)] = Integer::from(1) << self.bits;
        }
        Self { n, bits: self.bits, data }
    }

    fn then(&self, other: &Self) -> Self {
        let n = self.n;
        debug_assert_eq!((n, self.bits), (other.n, other.bits));
        let mut data = vec![Integer::new(); n * n];
        for (row, dest) in self.data.chunks_exact(n).zip(data.chunks_exact_mut(n)) {
            for (x, right) in row.iter().zip(other.data.chunks_exact(n)) {
                if x == &0 {
                    continue;
                }
                for (acc, y) in dest.iter_mut().zip(right) {
                    if y != &0 {
                        *acc += x * y;
                    }
                }
            }
            for x in dest {
                *x >>= self.bits;
            }
        }
        Self { n, bits: self.bits, data }
    }
}
