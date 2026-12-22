//! Products driven by rational rotations. A cut at the first and last
//! carries reduces the denominator by the Euclidean algorithm.
//! For rounded matrices this chooses a particular binary bracketing.
use rug::Integer;

#[derive(Clone, Debug)]
pub(super) struct Stage {
    pub increment: u32,
    pub length: Integer,
}

#[derive(Clone, Debug)]
pub(super) struct Schedule {
    pub modulus: u32,
    pub start: u32,
    pub stages: Vec<Stage>,
}

impl Schedule {
    /// Counts without enumerating the letters. The complementary phase
    /// makes the carry exactly the strict test S < increment.
    pub fn counts(&self) -> ([Integer; 2], u32) {
        let q = self.modulus;
        let mut b = q - 1 - self.start;
        let mut counts = [Integer::new(), Integer::new()];
        for stage in &self.stages {
            let (k, next) = carries(&stage.length, stage.increment, b, q);
            counts[0] += &stage.length;
            counts[0] -= &k;
            counts[1] += k;
            b = next;
        }
        (counts, q - 1 - b)
    }

    pub fn run<P: Product>(&self, zero: &P, one: &P) -> P {
        let q = self.modulus;
        let mut b = q - 1 - self.start;
        let mut out = zero.unit();
        for stage in &self.stages {
            let (part, next) = segment(&stage.length, stage.increment, b, q, zero, one);
            out = out.then(&part);
            b = next;
        }
        out
    }
}

fn carries(length: &Integer, a: u32, b: u32, q: u32) -> (Integer, u32) {
    let v = Integer::from(length * a) + b;
    let next = v.mod_u(q);
    (v / q, next)
}

/// Ordered concatenation. Exact for words. For outward enclosures the
/// operations need only preserve the inclusion for both subwords.
pub(super) trait Product: Clone {
    fn unit(&self) -> Self;
    fn then(&self, rhs: &Self) -> Self;
    fn repeated(&self, n: &Integer) -> Self {
        if n == &0 {
            return self.unit();
        }
        let mut out = self.clone();
        for bit in (0..n.significant_bits() - 1).rev() {
            out = out.then(&out);
            if n.get_bit(bit) {
                out = out.then(self);
            }
        }
        out
    }
}

fn segment<P: Product>(length: &Integer, a: u32, b: u32, q: u32, zero: &P, one: &P) -> (P, u32) {
    debug_assert!(q > 0 && b < q && a <= q && length >= &0);
    let (k, next) = carries(length, a, b, q);
    if k == 0 {
        return (zero.repeated(length), next);
    }
    if &k == length {
        return (one.repeated(length), next);
    }
    // The i-th carry is at ceil((i*q-b)/a), with positions starting at 1.
    let lead = (q - b - 1) / a;
    let mut out = zero.repeated(&Integer::from(lead)).then(one);
    if k > 1 {
        let phase = (q - b - 1) % a;
        let sparse = zero.repeated(&Integer::from(q / a - 1));
        let short = sparse.then(one);
        let long = zero.then(&short);
        let (part, _) = segment(&(k - 1u32), q % a, phase, a, &short, &long);
        out = out.then(&part);
    }
    (out.then(&zero.repeated(&Integer::from(next / a))), next)
}

#[cfg(test)]
mod tests {
    use super::*;
    impl Product for Vec<u8> {
        fn unit(&self) -> Self {
            vec![]
        }
        fn then(&self, rhs: &Self) -> Self {
            [self.as_slice(), rhs.as_slice()].concat()
        }
    }

    #[test]
    fn all_small_rotations_as_literal_words() {
        for q in 1..=15 {
            for s in 0..q {
                for a in 0..=q {
                    let mut phase = s;
                    let mut expected = Vec::new();
                    for n in 0..=3 * q + 1 {
                        let (word, b) = segment(&Integer::from(n), a, q - 1 - s, q, &vec![0], &vec![1]);
                        assert_eq!(word, expected, "q={q} s={s} a={a} n={n}");
                        assert_eq!(q - 1 - b, phase);
                        expected.push(u8::from(phase < a));
                        phase = (phase + q - a) % q;
                    }
                }
            }
        }
    }
}
