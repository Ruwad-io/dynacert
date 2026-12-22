//! Exact maximum of the squared relative imbalances of a prefix law.
//!
//! The labels of one binary automaton encode two nested languages.
//! Zero is outside both, one is in the first only, two in both. At each
//! prefix, compare the two numbers of accepted continuations in the first
//! language. Sum the squared normalized differences on a word in the second
//! language matching the mask. Only the search uses maximisation. Replay
//! checks a Bellman upper bound and a matching word, or proves emptiness.

use super::binary::{fields, tuple, Automaton};
use crate::api::q;
use rug::{Integer, Rational};
use serde_json::{json, Value};

type Bound = Option<Rational>;
type Table = Vec<Vec<Bound>>;

struct Problem<'a> {
    mask: &'a [u8],
    automaton: Automaton,
    threshold: Rational,
}

struct Law {
    count: Integer,
    surviving: Integer,
    // At remaining length h in state a, the left and right conditional
    // probabilities in the first language differ by beta[h][a].
    beta: Vec<Vec<Rational>>,
}

struct Proof {
    word: Option<String>,
    upper: Table,
}

fn allowed(symbol: u8, bit: usize) -> bool {
    symbol == b'?' || symbol == b'0' + bit as u8
}

impl<'a> Problem<'a> {
    fn read(value: &'a Value) -> Result<Self, String> {
        fields(value, &["mask", "automaton", "threshold", "certificate"])?;
        let mask = value["mask"].as_str().ok_or("expected a binary mask")?.as_bytes();
        if !mask.iter().all(|c| matches!(c, b'0' | b'1' | b'?')) {
            return Err("invalid binary mask".into());
        }
        let automaton = Automaton::read(&value["automaton"])?;
        if automaton.labels.iter().any(|&a| a > 2) {
            return Err("expected automaton labels in {0, 1, 2}".into());
        }
        let threshold = q(&value["threshold"])?;
        if threshold < 0 {
            return Err("expected a nonnegative energy threshold".into());
        }
        Ok(Self { mask, automaton, threshold })
    }

    fn law(&self) -> Law {
        let a = &self.automaton;
        let mut free: Vec<_> = a.labels.iter().map(|&x| Integer::from(u8::from(x != 0))).collect();
        let mut live: Vec<_> = a.labels.iter().map(|&x| Integer::from(u8::from(x == 2))).collect();
        let mut beta = vec![vec![Rational::new(); a.next.len()]];
        for &symbol in self.mask.iter().rev() {
            let mut next = Vec::with_capacity(a.next.len());
            let mut surviving = Vec::with_capacity(a.next.len());
            let mut row = Vec::with_capacity(a.next.len());
            for &[left, right] in &a.next {
                let total = Integer::from(&free[left] + &free[right]);
                row.push(if total == 0 {
                    Rational::new()
                } else {
                    Rational::from((Integer::from(&free[left] - &free[right]), total.clone()))
                });
                next.push(total);
                // The mask restricts the witness, never the prefix law.
                let mut count = Integer::new();
                if allowed(symbol, 0) {
                    count += &live[left];
                }
                if allowed(symbol, 1) {
                    count += &live[right];
                }
                surviving.push(count);
            }
            free = next;
            live = surviving;
            beta.push(row);
        }
        Law { count: free[a.initial].clone(), surviving: live[a.initial].clone(), beta }
    }

    fn search(&self, law: &Law) -> Proof {
        let a = &self.automaton;
        let mut upper: Table = vec![a.labels.iter().map(|&x| (x == 2).then(Rational::new)).collect()];
        for h in 1..=self.mask.len() {
            let symbol = self.mask[self.mask.len() - h];
            let mut row = Vec::with_capacity(a.next.len());
            for (s, children) in a.next.iter().enumerate() {
                let best = children
                    .iter()
                    .enumerate()
                    .filter(|(bit, _)| allowed(symbol, *bit))
                    .filter_map(|(_, &next)| upper[h - 1][next].as_ref())
                    .max();
                row.push(best.map(|u| law.beta[h][s].clone().square() + u));
            }
            upper.push(row);
        }
        let word = upper[self.mask.len()][a.initial].as_ref().map(|_| {
            let mut word = String::with_capacity(self.mask.len());
            let mut s = a.initial;
            for (i, &symbol) in self.mask.iter().enumerate() {
                let next = &upper[self.mask.len() - i - 1];
                let [left, right] = a.next[s];
                let bit = usize::from(symbol == b'1' || (symbol == b'?' && next[right] > next[left]));
                s = a.next[s][bit];
                word.push((b'0' + bit as u8) as char);
            }
            word
        });
        Proof { word, upper }
    }

    fn read_proof(&self, value: &Value) -> Result<Proof, String> {
        fields(value, &["word", "upper"])?;
        let word = match value.get("word") {
            Some(Value::Null) => None,
            Some(Value::String(w)) => Some(w.clone()),
            _ => return Err("expected a word or explicit null".into()),
        };
        let mut upper = Vec::new();
        for row in tuple(&value["upper"], self.mask.len() + 1)? {
            let mut bounds = Vec::new();
            for entry in tuple(row, self.automaton.next.len())? {
                bounds.push(if entry.is_null() {
                    None
                } else {
                    let r = q(entry)?;
                    if r < 0 {
                        return Err("negative prefix potential".into());
                    }
                    Some(r)
                });
            }
            upper.push(bounds);
        }
        Ok(Proof { word, upper })
    }

    // A finite entry is an upper bound. Null means no accepted completion.
    // Upper bounds need not be tight away from the attaining path.
    fn verify_upper(&self, law: &Law, proof: &Proof) -> Result<(), String> {
        let a = &self.automaton;
        for (s, &label) in a.labels.iter().enumerate() {
            if label == 2 && proof.upper[0][s].is_none() {
                return Err("a surviving leaf cannot have null potential".into());
            }
        }
        for h in 1..=self.mask.len() {
            let symbol = self.mask[self.mask.len() - h];
            for (s, children) in a.next.iter().enumerate() {
                for (bit, &next) in children.iter().enumerate() {
                    if !allowed(symbol, bit) {
                        continue;
                    }
                    if let Some(tail) = &proof.upper[h - 1][next] {
                        let head = proof.upper[h][s].as_ref().ok_or("lost a possible continuation")?;
                        if &(law.beta[h][s].clone().square() + tail) > head {
                            return Err("prefix potential does not pay for this edge".into());
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn check(&self, law: &Law, proof: &Proof) -> Result<(Bound, Bound), String> {
        self.verify_upper(law, proof)?;
        let a = &self.automaton;
        let root = &proof.upper[self.mask.len()][a.initial];
        let Some(word) = &proof.word else {
            if root.is_some() || law.surviving != 0 {
                return Err("empty claim lacks an empty root".into());
            }
            return Ok((None, None));
        };
        if word.len() != self.mask.len() {
            return Err("wrong word length".into());
        }
        let mut s = a.initial;
        let mut energy = Rational::new();
        let mut capital = Rational::from(1);
        for (i, digit) in word.bytes().enumerate() {
            if !matches!(digit, b'0' | b'1') {
                return Err("expected a binary word".into());
            }
            let bit = usize::from(digit - b'0');
            if !allowed(self.mask[i], bit) {
                return Err("word violates its mask".into());
            }
            let beta = &law.beta[self.mask.len() - i][s];
            energy += beta.clone().square();
            let gain = if bit == 0 { beta.clone() } else { -beta.clone() };
            capital *= Rational::from(1) + gain / 2;
            s = a.next[s][bit];
        }
        if a.labels[s] != 2 || root.as_ref() != Some(&energy) {
            return Err("word does not survive and attain the root bound".into());
        }
        Ok((Some(energy), Some(capital)))
    }
}

fn display(r: &Bound) -> Option<String> {
    r.as_ref().map(ToString::to_string)
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let problem = Problem::read(d)?;
    let law = problem.law();
    let proof = match d.get("certificate") {
        Some(cert) => problem.read_proof(cert)?,
        None => problem.search(&law),
    };
    let (energy, capital) = problem.check(&law, &proof)?;
    let verdict = if energy.as_ref().is_some_and(|e| e >= &problem.threshold) { "proved" } else { "false" };
    let upper: Vec<Vec<_>> = proof.upper.iter().map(|row| row.iter().map(display).collect()).collect();
    Ok(json!({
        "verdict": verdict,
        "free_count": law.count.to_string(),
        "survivor_count": law.surviving.to_string(),
        "maximum": display(&energy),
        "capital": display(&capital),
        "certificate": {"word": proof.word, "upper": upper},
    }))
}
