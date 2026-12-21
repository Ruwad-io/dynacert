//! Arithmetic and row reduction in the prime field of order 2^61 - 1.
//! Entries supplied to the arithmetic primitives are canonical residues.
pub(crate) const P61: u64 = (1u64 << 61) - 1;

pub(crate) fn addm(a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= P61 {
        s - P61
    } else {
        s
    }
}
pub(crate) fn subm(a: u64, b: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + P61 - b
    }
}
pub(crate) fn mulm(a: u64, b: u64) -> u64 {
    let r = (a as u128) * (b as u128);
    addm((r as u64) & P61, (r >> 61) as u64)
}
pub(crate) fn powm(mut a: u64, mut e: u64) -> u64 {
    let mut r = 1u64;
    while e > 0 {
        if e & 1 == 1 {
            r = mulm(r, a);
        }
        a = mulm(a, a);
        e >>= 1;
    }
    r
}
pub(crate) fn invm(a: u64) -> Option<u64> {
    if a == 0 {
        None
    } else {
        Some(powm(a, P61 - 2))
    }
}

#[derive(Default)]
pub(crate) struct Basis {
    pub(crate) rows: Vec<(usize, Vec<u64>)>,
}

impl Basis {
    /// All input rows have the same size. Existing pivots remain fixed.
    pub(crate) fn insert(&mut self, mut r: Vec<u64>) -> bool {
        for (piv, bl) in &self.rows {
            let c = r[*piv];
            if c != 0 {
                for j in 0..r.len() {
                    r[j] = subm(r[j], mulm(c, bl[j]));
                }
            }
        }
        if let Some(piv) = r.iter().position(|&x| x != 0) {
            let inv = invm(r[piv]).unwrap();
            for x in r.iter_mut() {
                *x = mulm(*x, inv);
            }
            for (_, bl) in &mut self.rows {
                let c = bl[piv];
                if c != 0 {
                    for j in 0..bl.len() {
                        bl[j] = subm(bl[j], mulm(c, r[j]));
                    }
                }
            }
            self.rows.push((piv, r));
            true
        } else {
            false
        }
    }
}

/// Ranks of the first k rows, k = 1.., mod p (reduced row echelon form).
pub fn successive_ranks(rows: &[Vec<u64>]) -> Vec<usize> {
    let mut basis = Basis::default();
    let mut out = Vec::new();
    for row in rows {
        basis.insert(row.clone());
        out.push(basis.rows.len());
    }
    out
}
