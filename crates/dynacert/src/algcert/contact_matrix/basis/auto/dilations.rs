//! Infer scaled Laurent binomials from exponent triples. A proposal is
//! kept only after the whole polynomial cancels in the lattice quotient.
//! Keep integer cosets: x^2 = 2 does not give a rational value of x.
use super::{impose, reduce, relations, Constraints, SPoly, MAX_ENTRIES, MAX_STATES, MAX_VARIABLES, R};
use rug::ops::Pow;
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

type Atom = (Vec<i32>, R);
type Sparse = Vec<(usize, R)>;
const MAX_TERMS: usize = 192;
const MAX_TRIALS: usize = 32_768;
const MAX_POWER_BITS: u64 = 16_384;

fn support(e: &[u32]) -> usize {
    e.iter().enumerate().fold(0, |mask, (j, &n)| mask | (usize::from(n != 0) << j))
}

// For l, m, r with m-l = r-m and c_m^2=4 c_l c_r, try
// x^(m-l)=-2 c_l/c_m. Other terms may invalidate this guess.
fn proposals(f: &SPoly) -> Vec<(usize, Atom)> {
    let mut list = BTreeSet::new();
    let terms = f.t.iter().collect::<Vec<_>>();
    for (i, &(l, a)) in terms.iter().enumerate() {
        for &(r, b) in &terms[..i] {
            if l.iter().zip(r).any(|(x, y)| (x + y) % 2 != 0) {
                continue;
            }
            let mid: Vec<u32> = l.iter().zip(r).map(|(x, y)| (x + y) / 2).collect();
            let Some(c) = f.t.get(&mid) else { continue };
            if R::from(c * c) != R::from(a * b) * 4u32 {
                continue;
            }
            let exponent: Vec<_> = mid.iter().zip(l).map(|(x, y)| *x as i32 - *y as i32).collect();
            list.insert((support(l) | support(r), (exponent, -a.clone() * 2u32 / c)));
        }
    }
    list.into_iter().collect()
}

// The real logarithms of absolute values satisfy independent linear
// equations, hence are feasible. Check the signs separately, including
// negative Laurent exponents. At most 2^7 patterns.
fn feasible(mask: usize, atoms: &[&Atom]) -> bool {
    let mut bits = mask;
    loop {
        if atoms.iter().all(|(d, q)| {
            let negative = d.iter().enumerate().filter(|(i, k)| bits & (1usize << i) != 0 && **k % 2 != 0).count();
            (negative % 2 == 1) == (q < &0)
        }) {
            return true;
        }
        if bits == 0 {
            return false;
        }
        bits = (bits - 1) & mask;
    }
}

// Reduce [e,0] by the echelon rows [d_j,-unit_j]. The result is
// [e - sum(lambda_j d_j), lambda]. Retaining frac(lambda) distinguishes
// integer cosets even for a nonsaturated sublattice.
fn class(e: &[u32], rows: &Constraints, atoms: &[&Atom]) -> Result<(Vec<R>, R), &'static str> {
    let mut v = e.to_vec();
    v.resize(2 * e.len(), 0);
    let mut key = reduce(&v, rows);
    let mut scale = R::from(1);
    let mut bits = MAX_POWER_BITS;
    for (lambda, (_, q)) in key[e.len()..].iter_mut().zip(atoms) {
        let n = lambda.clone().floor();
        *lambda -= &n;
        let k = n.numer().to_i32().ok_or("dilation power budget")?;
        let size = q.numer().significant_bits().max(q.denom().significant_bits());
        bits = bits.checked_sub(u64::from(k.unsigned_abs()) * u64::from(size)).ok_or("dilation power budget")?;
        scale *= q.clone().pow(k);
    }
    Ok((key, scale))
}

#[derive(Default)]
struct Search {
    trials: usize,
    systems: usize,
    pieces: usize,
    dimension: usize,
    example: Value,
    equations: BTreeSet<Sparse>,
}

impl Search {
    fn visit(
        &mut self,
        f: &SPoly,
        mon: &[Vec<u32>],
        mask: usize,
        rows: &Constraints,
        atoms: &[&Atom],
        pool: &[&Atom],
    ) -> Result<(), &'static str> {
        self.systems += 1;
        if self.systems > MAX_STATES {
            return Err("dilation system budget");
        }
        let mut residual = BTreeMap::<Vec<R>, R>::new();
        for (e, c) in &f.t {
            if support(e) & !mask == 0 {
                let (key, scale) = class(e, rows, atoms)?;
                *residual.entry(key).or_default() += scale * c;
            }
        }
        if residual.values().all(|c| c == &0) {
            // Further equations would only cut down this zero family.
            return self.record(mon, mask, rows, atoms);
        }
        if atoms.len() == mask.count_ones() as usize {
            return Ok(());
        }
        for (i, &atom) in pool.iter().enumerate() {
            self.trials += 1;
            if self.trials > MAX_TRIALS {
                return Err("dilation proposal budget");
            }
            let mut line = atom.0.iter().copied().map(R::from).collect::<Vec<_>>();
            line.resize(2 * f.nv, R::new());
            line[f.nv + atoms.len()] = R::from(-1);
            let next = impose(rows, &line, &vec![R::new(); line.len()]);
            // A pivot in the auxiliary columns indicates that the
            // exponent differences are dependent. Ignore this subset.
            if next.iter().any(|row| row[..f.nv].iter().all(|r| r == &0)) {
                continue;
            }
            let mut chosen = atoms.to_vec();
            chosen.push(atom);
            if feasible(mask, &chosen) {
                self.visit(f, mon, mask, &next, &chosen, &pool[i + 1..])?;
            }
        }
        Ok(())
    }

    fn record(
        &mut self,
        mon: &[Vec<u32>],
        mask: usize,
        rows: &Constraints,
        atoms: &[&Atom],
    ) -> Result<(), &'static str> {
        let dim = mask.count_ones() as usize - atoms.len();
        if self.pieces == 0 || dim > self.dimension {
            self.dimension = dim;
            let active = (0..mon[0].len()).filter(|i| mask & (1 << i) != 0).collect::<Vec<_>>();
            let equations = atoms.iter().map(|(e, q)| json!([e, q.to_string()])).collect::<Vec<_>>();
            self.example = json!({"active_indices":active,"laurent_equations":equations});
        }
        self.pieces += 1;
        let mut blocks = BTreeMap::<Vec<R>, Sparse>::new();
        for (j, e) in mon.iter().enumerate() {
            if support(e) & !mask == 0 {
                let (key, scale) = class(e, rows, atoms)?;
                blocks.entry(key).or_default().push((j, scale));
            }
        }
        for mut row in blocks.into_values() {
            let pivot = row[0].1.clone();
            for (_, c) in &mut row {
                *c /= &pivot;
            }
            self.equations.insert(row);
            if self.equations.len() * mon.len() > MAX_ENTRIES {
                return Err("relation matrix budget");
            }
        }
        Ok(())
    }

    fn collect(&mut self, f: &SPoly, mon: &[Vec<u32>], log: &mut Value) -> Result<(), &'static str> {
        if f.nv > MAX_VARIABLES || f.t.len() > MAX_TERMS {
            return Err("dilation support budget");
        }
        let pool = proposals(f);
        log["proposals"] = json!(pool.len());
        for mask in 0..(1usize << f.nv) {
            let candidates = pool.iter().filter(|(m, _)| m & !mask == 0).map(|(_, p)| p).collect::<BTreeSet<_>>();
            let candidates = candidates.into_iter().collect::<Vec<_>>();
            self.visit(f, mon, mask, &vec![], &[], &candidates)?;
        }
        Ok(())
    }
}

pub(super) fn extract(f: &SPoly, mon: &[Vec<u32>], log: &mut Value) -> Result<Vec<SPoly>, String> {
    let mut search = Search::default();
    let result = search.collect(f, mon, log);
    log["systems"] = json!(search.systems);
    log["trials"] = json!(search.trials);
    log["pieces"] = json!(search.pieces);
    log["rows"] = json!(search.equations.len());
    if let Err(message) = result {
        log["reason"] = json!(message);
        return Ok(vec![]);
    }
    if search.pieces == 0 {
        log["reason"] = json!("no verified Laurent family");
        return Ok(vec![]);
    }
    log["example"] = search.example;
    log["max_dimension"] = json!(search.dimension);
    let rows = search
        .equations
        .into_iter()
        .map(|sparse| {
            let mut row = vec![R::new(); mon.len()];
            for (j, c) in sparse {
                row[j] = c;
            }
            row
        })
        .collect::<Vec<_>>();
    relations(mon, &rows, log)
}
