//! An a priori horizon, a balanced table schedule and a dyadic rounding rule.
//! No word enumeration or floating-point logarithm is needed here.
use super::{Input, Matrix, Rules, Q};
use rug::{ops::Pow, Integer};
use serde_json::{json, Value};

fn power(k: u32) -> Integer {
    Integer::from(1) << k
}

fn log_up(n: &Integer) -> u32 {
    if n <= &1 {
        0
    } else {
        Integer::from(n - 1).significant_bits()
    }
}

// For 0<x<=1 this is the least k with 2^-k <= x.
fn reciprocal_bits(x: &Q) -> u32 {
    let n = x.numer();
    let d = x.denom();
    let shift = d.significant_bits() - n.significant_bits();
    shift + u32::from(Integer::from(n << shift) < *d)
}

fn ceil(x: Q) -> Integer {
    x.ceil().into_numer_denom().0
}

fn bounds(letters: &[Matrix]) -> (Q, Q) {
    let mut p = Q::from((1, 2));
    let mut kappa = Q::new();
    for a in letters {
        // For zero-sum triples the total variation norm is the largest
        // absolute coordinate. This gives the diameter of all rows.
        for j in 0..3 {
            let mut hi = Q::new();
            let mut lo = Q::from(1);
            for row in a {
                let x = &row[j];
                if *x > 0 && x < &p {
                    p = x.clone();
                }
                lo = lo.min(x.clone());
                hi = hi.max(x.clone());
            }
            kappa = kappa.max(hi - lo);
        }
    }
    (p, kappa)
}

pub(super) struct Step {
    pub size: Integer,
    pub parents: Option<(usize, usize)>,
}

fn schedule(h: &Integer) -> Vec<Step> {
    let mut steps = vec![Step { size: if h == &0 { 0.into() } else { 1.into() }, parents: None }];
    let mut accumulator: Option<usize> = None;
    let mut block = 0;
    for bit in 0..h.significant_bits() {
        if bit > 0 {
            steps.push(Step { size: power(bit), parents: Some((block, block)) });
            block = steps.len() - 1;
        }
        if h.get_bit(bit) {
            accumulator = Some(match accumulator {
                None => block,
                Some(i) => {
                    let size = Integer::from(&steps[i].size + &steps[block].size);
                    steps.push(Step { size, parents: Some((i, block)) });
                    steps.len() - 1
                }
            });
        }
    }
    steps
}

pub(super) struct Plan {
    pub target: Integer,
    pub unit: Q,
    pub tail: Q,
    pub budget: usize,
    pub steps: Vec<Step>,
    source: &'static str,
    min_positive: Q,
    contraction: Q,
    significant: u32,
    cutoff: u32,
}

fn horizon(input: &Input, p: &Q, kappa: &Q, q: u32, unit: &Q) -> (Integer, Q, &'static str) {
    if input.letters.is_empty() {
        return (0.into(), Q::new(), "empty_alphabet");
    }
    // Only the elementary contraction bound may shorten a finite request.
    if kappa < &1 {
        let reset = kappa == &0;
        let limit = if reset { Integer::from(1) } else { ceil(Q::from(q + 1) / (Q::from(1) - kappa)) };
        if input.horizon.as_ref().is_none_or(|h| h > &limit && input.tolerance > 0) {
            return (limit, if reset { Q::new() } else { unit.clone() / 2u32 }, "contraction");
        }
    }
    if let Some(h) = &input.horizon {
        return (h.clone(), Q::new(), "requested");
    }
    // The three-state horizon reserves half the dyadic tolerance for
    // truncation. Integer binary logarithms dominate natural logarithms.
    let k = ceil(Q::from(q + 2) / p.clone().pow(Rules::OVERLAP_POWER));
    let a = k + 1u32;
    let r = ceil(Q::from(q + Rules::REPEAT_MARGIN + log_up(&a)) / p);
    (a * (r + 1u32) * Rules::HORIZON_FACTOR, unit.clone() / 2u32, "three_state")
}

impl Plan {
    pub fn new(input: &Input) -> Self {
        let q = if input.tolerance == 0 { Rules::FALLBACK_BITS } else { reciprocal_bits(&input.tolerance) };
        let unit = Q::from((1, power(q)));
        let (p, kappa) = bounds(&input.letters);
        let (target, tail, source) = horizon(input, &p, &kappa, q, &unit);
        let m = log_up(&target);
        let g = log_up(&Integer::from(m + 1));
        let significant = q + 2 * g + Rules::MANTISSA_MARGIN;
        let cutoff = q + m + g + Rules::CUTOFF_MARGIN;
        let budget = input.budget.min(Rules::PRODUCT_BITS / (1 + cutoff as usize + significant as usize));
        let steps = schedule(&target);
        Self { target, unit, tail, budget, steps, source, min_positive: p, contraction: kappa, significant, cutoff }
    }

    pub fn summary(&self, input: &Input) -> Value {
        json!({"requested_horizon":input.horizon.as_ref().map(ToString::to_string),
        "target_horizon": self.target.to_string(),"source":self.source,
        "positive_lower_bound":self.min_positive.to_string(),"contraction":self.contraction.to_string(),
        "working_tolerance":self.unit.to_string(),"product_budget":self.budget,
        "significant_bits":self.significant,"cutoff_bits":self.cutoff})
    }

    pub fn round(&self, x: &mut Matrix) -> bool {
        let mut rounded = false;
        for row in x {
            // Small exact rational rows are themselves a polynomial-sized grid.
            if row.iter().all(|z| z.denom().significant_bits() <= self.significant) {
                continue;
            }
            let largest = row.iter().enumerate().max_by_key(|(_, q)| *q).unwrap().0;
            let mut residue = Q::from(1);
            for (j, a) in row.iter_mut().enumerate() {
                if j == largest || *a == 0 {
                    continue;
                }
                let exponent = reciprocal_bits(a);
                let b = self.significant + exponent;
                let next = if exponent > self.cutoff {
                    Q::new()
                } else {
                    // Absolute error < 2^-b <= 2^-significant times a.
                    let numerator = Integer::from(a.numer() << b) / a.denom();
                    Q::from((numerator, power(b)))
                };
                rounded |= *a != next;
                residue -= &next;
                *a = next;
            }
            row[largest] = residue;
        }
        rounded
    }
}
