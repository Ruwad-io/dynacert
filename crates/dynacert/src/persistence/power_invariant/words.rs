//! Certificates for an entire set of future controls. Each action can be
//! any point on a segment between two finite products. A single weight
//! applies to the whole matrix, not a separate choice for each row.
use super::{scalar, Matrix, Rule, Q};
use crate::persistence::{binary::fields, probability::multiply as mul};
use serde_json::{json, Value};

const ALPHABET: &[u8; 4] = b"ABXY";
const CHECK_LENGTH: usize = 32;
const WEIGHT_BYTES: usize = 8192;

pub(super) fn generators(p: &Rule) -> [Matrix; 4] {
    let zero = Q::new();
    let one = Q::from(1);
    let z = &zero;
    let u = &one;
    let row = |a: &Q, b: &Q, c: &Q| vec![a.clone(), b.clone(), c.clone(), Q::from(1) - a - b - c];
    let last = row(z, z, z);
    let y = row(z, z, &p.threshold);
    [
        vec![row(u, z, z), row(&(one.clone() - &p.v), &p.v, z), row(z, z, &p.u), last.clone()],
        vec![row(&p.w, z, z), row(z, u, z), row(z, &(one.clone() - &p.v), &p.v), last.clone()],
        vec![row(z, &(one.clone() - &p.u), &p.u), row(&p.k, &p.k, &p.k), row(&p.k, z, z), last],
        vec![y.clone(), row(&(one.clone() - &p.theta), &p.theta, z), y.clone(), y],
    ]
}

fn identity() -> Matrix {
    (0..4).map(|i| (0..4).map(|j| Q::from(i32::from(i == j))).collect()).collect()
}

fn product(m: &[Matrix; 4], word: &str) -> Result<Matrix, String> {
    if word.len() > CHECK_LENGTH {
        return Err("product too long".into());
    }
    word.bytes().try_fold(identity(), |p, c| {
        let i = ALPHABET.iter().position(|&x| x == c).ok_or("invalid letter in product")?;
        Ok(mul(&p, &m[i]))
    })
}

pub(super) struct Recipe {
    pub left: String,
    pub right: String,
    pub weight: Q,
}

impl Recipe {
    pub fn parse(v: &Value) -> Result<Self, String> {
        fields(v, &["left", "right", "weight"])?;
        let word = |name: &str| {
            v[name].as_str().filter(|s| s.len() <= CHECK_LENGTH).map(String::from).ok_or("invalid product")
        };
        let weight = scalar(&v["weight"], WEIGHT_BYTES)?;
        if !(0..=1).contains(&weight) {
            return Err("expected a convex weight".into());
        }
        Ok(Self { left: word("left")?, right: word("right")?, weight })
    }
    pub fn encode(&self) -> Value {
        json!({"left":self.left,"right":self.right,"weight":self.weight.to_string()})
    }
    pub fn verify(&self, m: &[Matrix; 4], target: &Matrix) -> Result<(), String> {
        let a = product(m, &self.left)?;
        let b = product(m, &self.right)?;
        if !matches(&a, &b, &self.weight, target) {
            return Err("product mixture does not match the projected action".into());
        }
        Ok(())
    }
}

fn matches(a: &Matrix, b: &Matrix, t: &Q, target: &Matrix) -> bool {
    a.iter()
        .flatten()
        .zip(b.iter().flatten())
        .zip(target.iter().flatten())
        .all(|((x, y), z)| x.clone() + t.clone() * (y.clone() - x) == *z)
}

fn weight(a: &Matrix, b: &Matrix, z: &Matrix) -> Option<Q> {
    let ((x, y), w) = a.iter().flatten().zip(b.iter().flatten()).zip(z.iter().flatten()).find(|((x, y), _)| x != y)?;
    let t = (w.clone() - x) / (y.clone() - x);
    (t > 0 && t < 1 && matches(a, b, &t, z) && t.to_string().len() <= WEIGHT_BYTES).then_some(t)
}

pub(super) struct Words(Vec<(String, Matrix)>);
impl Words {
    pub fn new(m: &[Matrix; 4]) -> Self {
        let mut words = vec![(String::new(), identity())];
        for (&a, p) in ALPHABET.iter().zip(m) {
            words.push((char::from(a).to_string(), p.clone()));
        }
        for (&a, p) in ALPHABET.iter().zip(m) {
            for (&b, q) in ALPHABET.iter().zip(m) {
                words.push((format!("{}{}", char::from(a), char::from(b)), mul(p, q)));
            }
        }
        Self(words)
    }
    pub fn explain(&self, m: &Matrix) -> Option<Recipe> {
        if let Some((w, _)) = self.0.iter().find(|(_, p)| p == m) {
            return Some(Recipe { left: w.clone(), right: String::new(), weight: Q::new() });
        }
        for (i, (a, p)) in self.0.iter().enumerate() {
            for (b, q) in &self.0[..i] {
                if let Some(t) = weight(p, q, m) {
                    return Some(Recipe { left: a.clone(), right: b.clone(), weight: t });
                }
            }
        }
        None
    }
}
