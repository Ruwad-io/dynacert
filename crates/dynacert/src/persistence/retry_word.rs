//! Low-probability words for finite randomized controllers.
//!
//! A controller emits one bit and updates its private state at each
//! transition. At each retry an arbitrary controller and permitted start
//! state can be selected. A successful attempt must emit the entire word.
//! All computations are over integers and rationals.
//!
//! Search uses conditional probabilities of admissible continuations and
//! an integer bound on the number of forbidden leaves. Replay instead
//! evaluates one word backwards, without the search or its suffix table.
use super::binary::{fields, index, tuple, Automaton};
use crate::api::q;
use rug::{Integer, Rational as Q};
use serde_json::{json, Value};

struct Edge {
    bit: usize,
    to: usize,
    prob: Q,
}

struct Controller {
    edges: Vec<Vec<Edge>>,
    starts: Vec<usize>,
    limit: Option<Q>,
}

struct Rules<'a> {
    mask: &'a [u8],
    language: Automaton,
    controllers: Vec<Controller>,
    count: Integer,
    limits: Vec<Q>,
}

fn array(v: &Value) -> Result<&[Value], String> {
    v.as_array().map(Vec::as_slice).ok_or_else(|| "expected an array".into())
}

fn allowed(mask: u8, bit: usize) -> bool {
    mask == b'?' || mask == b'0' + bit as u8
}

// Largest possible number of words with probability strictly above the
// limit in a set of total mass at most p. The strict boundary matters.
fn capacity(p: Q, limit: &Q) -> Integer {
    if p == 0 {
        return Integer::new();
    }
    let ratio = p / limit;
    (ratio.numer().clone() - 1) / ratio.denom()
}

impl Controller {
    fn read(v: &Value) -> Result<Self, String> {
        fields(v, &["states", "starts", "limit"])?;
        let rows = array(&v["states"])?;
        let n = rows.len();
        let mut edges = Vec::with_capacity(n);
        for row in rows {
            let mut list = Vec::new();
            let mut total = Q::new();
            for record in array(row)? {
                let e = tuple(record, 3)?;
                let bit = index(&e[0], 2)?;
                let to = index(&e[1], n)?;
                let prob = q(&e[2])?;
                if prob < 0 {
                    return Err("negative transition probability".into());
                }
                total += &prob;
                if prob != 0 {
                    list.push(Edge { bit, to, prob });
                }
            }
            if total != 1 {
                return Err("each row must sum to one".into());
            }
            edges.push(list);
        }
        let starts: Vec<usize> = if let Some(s) = v.get("starts") {
            let mut used = vec![false; n];
            let mut start = Vec::new();
            for z in array(s)? {
                let u = index(z, n)?;
                if used[u] {
                    return Err("duplicate initial state".into());
                }
                used[u] = true;
                start.push(u);
            }
            start
        } else {
            (0..n).collect()
        };
        if starts.is_empty() {
            return Err("a controller needs an initial state".into());
        }
        let limit = v.get("limit").map(q).transpose()?;
        if limit.as_ref().is_some_and(|x| x <= &0 || x > &1) {
            return Err("a limit must belong to (0,1]".into());
        }
        Ok(Self { edges, starts, limit })
    }

    fn initial(&self) -> Vec<Vec<Q>> {
        self.starts
            .iter()
            .map(|&s| {
                let mut row = vec![Q::new(); self.edges.len()];
                row[s] = Q::from(1);
                row
            })
            .collect()
    }

    // Joint law of the chosen prefix and the current hidden state,
    // for every allowed start separately. No normalization is needed.
    fn advance(&self, current: &[Vec<Q>], bit: usize) -> Vec<Vec<Q>> {
        current
            .iter()
            .map(|row| {
                let mut next = vec![Q::new(); self.edges.len()];
                for (p, edges) in row.iter().zip(&self.edges) {
                    if p != &0 {
                        for e in edges.iter().filter(|e| e.bit == bit) {
                            next[e.to] += Q::from(p * &e.prob);
                        }
                    }
                }
                next
            })
            .collect()
    }

    // Accepted suffix mass at each language state and private state.
    fn previous(&self, mask: u8, language: &Automaton, later: &[Vec<Q>]) -> Vec<Vec<Q>> {
        language
            .next
            .iter()
            .map(|dst| {
                self.edges
                    .iter()
                    .map(|row| {
                        row.iter()
                            .filter(|e| allowed(mask, e.bit))
                            .fold(Q::new(), |sum, e| sum + Q::from(&e.prob * &later[dst[e.bit]][e.to]))
                    })
                    .collect()
            })
            .collect()
    }

    // Backward evaluation of a supplied word. The end state is free.
    fn probabilities(&self, word: &[u8]) -> Vec<Q> {
        let mut p = vec![Q::from(1); self.edges.len()];
        for &b in word.iter().rev() {
            let bit = (b - b'0') as usize;
            p = self
                .edges
                .iter()
                .map(|row| {
                    row.iter().filter(|e| e.bit == bit).fold(Q::new(), |sum, e| sum + Q::from(&e.prob * &p[e.to]))
                })
                .collect();
        }
        self.starts.iter().map(|&s| p[s].clone()).collect()
    }
}

type Laws = Vec<Vec<Vec<Q>>>;
struct Layer {
    words: Vec<Integer>,
    mass: Laws,
}

fn counts(mask: u8, language: &Automaton, later: &[Integer]) -> Vec<Integer> {
    language
        .next
        .iter()
        .map(|dst| {
            let mut c = Integer::new();
            for (bit, &v) in dst.iter().enumerate() {
                if allowed(mask, bit) {
                    c += &later[v];
                }
            }
            c
        })
        .collect()
}

impl<'a> Rules<'a> {
    fn standard(v: &'a Value) -> Result<Self, String> {
        fields(v, &["pattern", "automaton", "controllers", "certificate"])?;
        let mask = v["pattern"].as_str().ok_or("pattern missing")?.as_bytes();
        if mask.is_empty() || !mask.iter().all(|b| matches!(b, b'0' | b'1' | b'?')) {
            return Err("expected a nonempty pattern over 0,1,?".into());
        }
        let language = if let Some(a) = v.get("automaton") {
            Automaton::read(a)?
        } else {
            Automaton { initial: 0, next: vec![[0, 0]], labels: vec![1] }
        };
        if language.labels.iter().any(|&a| a > 1) {
            return Err("expected binary acceptance labels".into());
        }
        let controllers = array(&v["controllers"])?.iter().map(Controller::read).collect::<Result<Vec<_>, _>>()?;
        let starts: usize = controllers.iter().map(|c| c.starts.len()).sum();
        if starts == 0 {
            return Err("at least one controller is required".into());
        }
        let mut ways: Vec<Integer> = language.labels.iter().map(|&b| Integer::from(b)).collect();
        for &b in mask.iter().rev() {
            ways = counts(b, &language, &ways);
        }
        let count = ways[language.initial].clone();
        let divisor = (count.clone() + starts - 1usize) / starts;
        let default = Q::from((1, divisor.max(Integer::from(1))));
        let limits = controllers.iter().map(|c| c.limit.clone().unwrap_or_else(|| default.clone())).collect();
        Ok(Self { mask, language, controllers, count, limits })
    }

    fn suffixes(&self) -> Vec<Layer> {
        let mut layers = Vec::with_capacity(self.mask.len() + 1);
        let language = &self.language;
        let words = language.labels.iter().map(|&b| Integer::from(b)).collect();
        let mass = self
            .controllers
            .iter()
            .map(|c| language.labels.iter().map(|&b| vec![Q::from(b); c.edges.len()]).collect())
            .collect();
        layers.push(Layer { words, mass });
        for (i, &b) in self.mask.iter().rev().enumerate() {
            let later = &layers[i];
            let words = counts(b, language, &later.words);
            let mass =
                self.controllers.iter().zip(&later.mass).map(|(c, table)| c.previous(b, language, table)).collect();
            layers.push(Layer { words, mass });
        }
        layers.reverse();
        layers
    }

    fn forbidden(&self, law: &Laws, state: usize, layer: &Layer) -> Integer {
        let mut total = Integer::new();
        for ((controller, tail), limit) in law.iter().zip(&layer.mass).zip(&self.limits) {
            for start in controller {
                let prob = start.iter().zip(&tail[state]).fold(Q::new(), |sum, (p, x)| sum + Q::from(p * x));
                total += capacity(prob, limit);
            }
        }
        total
    }

    fn search(&self) -> Result<Value, Integer> {
        if self.count == 0 {
            return Ok(json!({"word":null}));
        }
        let layers = self.suffixes();
        let mut law: Laws = self.controllers.iter().map(Controller::initial).collect();
        let mut state = self.language.initial;
        let limit = self.forbidden(&law, state, &layers[0]);
        if limit >= self.count {
            return Err(limit);
        }
        let mut word = String::with_capacity(self.mask.len());
        for (i, &mask) in self.mask.iter().enumerate() {
            let row = &layers[i + 1];
            let mut chosen = None;
            for bit in 0..2 {
                let to = self.language.next[state][bit];
                if allowed(mask, bit) && row.words[to] > 0 {
                    let next = self.controllers.iter().zip(&law).map(|(c, x)| c.advance(x, bit)).collect();
                    if self.forbidden(&next, to, row) < row.words[to] {
                        chosen = Some((bit, to, next));
                        break;
                    }
                }
            }
            let Some((bit, to, next)) = chosen else { return Err(limit) };
            state = to;
            law = next;
            word.push(if bit == 0 { '0' } else { '1' });
        }
        Ok(json!({"word":word}))
    }

    fn judge(&self, cert: &Value) -> Result<Value, String> {
        fields(cert, &["word"])?;
        if cert.get("word") == Some(&Value::Null) && self.count == 0 {
            return Ok(json!({"verdict":"false","word_count":"0","certificate":cert}));
        }
        let word = cert["word"].as_str().ok_or("expected a word")?.as_bytes();
        if word.len() != self.mask.len() {
            return Err("wrong word length".into());
        }
        let mut state = self.language.initial;
        for (&bit, &mask) in word.iter().zip(self.mask) {
            if !matches!(bit, b'0' | b'1') || (mask != b'?' && mask != bit) {
                return Err("word violates the pattern".into());
            }
            state = self.language.next[state][(bit - b'0') as usize];
        }
        if self.language.labels[state] == 0 {
            return Err("word refused by the automaton".into());
        }
        let mut max = Q::new();
        let mut reports = Vec::new();
        for (c, threshold) in self.controllers.iter().zip(&self.limits) {
            let probabilities = c.probabilities(word);
            for p in &probabilities {
                if p > threshold {
                    return Err("word exceeds a probability limit".into());
                }
                if p > &max {
                    max = p.clone();
                }
            }
            reports.push(json!({"limit":threshold.to_string(),"starts":c.starts,
                "probabilities":probabilities.iter().map(ToString::to_string).collect::<Vec<_>>()}));
        }
        let attempts = (max > 0).then(|| max.clone().recip().to_string());
        Ok(json!({"verdict":"proved","word_count":self.count.to_string(),
            "certificate":cert,"controllers":reports,"max_probability":max.to_string(),
            "expected_attempts_at_least":attempts}))
    }
}

/// A proved word meets every limit. False means that the admissible
/// language is empty at this length. Failure of the counting condition
/// gives no conclusion about existence. A bad certificate is refused.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard(d)?;
    if let Some(c) = d.get("certificate") {
        return rules.judge(c);
    }
    match rules.search() {
        Ok(cert) => rules.judge(&cert),
        Err(cap) if cap < rules.count => Err("inconsistent prefix bounds".into()),
        Err(cap) => Ok(json!({"verdict":"not_concluded","word_count":rules.count.to_string(),
            "forbidden_upper_bound":cap.to_string()})),
    }
}
