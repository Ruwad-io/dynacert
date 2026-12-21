//! Sensitivity and omitted reads in a finite family of claims.
//!
//! A claim on a binary row is active if every listed read, including
//! those on other rows, agrees with the table. The output is the final
//! label of a deterministic binary automaton (parity by default).
//!
//! A proved witness checks every active claim on this table. It may
//! select one active claim per sensitive coordinate that omits that
//! coordinate. Such a choice earns 1 / (row width + distinct outside
//! reads). Search maximizes the sum. Replay accepts smaller valid sums.
//! All indices are zero-based. The score is a rational number, not an
//! empirical estimate of the probability of the supplied table.
use rug::{Integer, Rational};
use serde_json::{json, Value};
use std::collections::BTreeMap;

struct Automaton {
    initial: usize,
    next: Vec<[usize; 2]>,
    labels: Vec<u64>,
}

struct Row<'a> {
    bits: &'a [u8],
    label: u64,
    sensitive: Vec<bool>,
}

struct Claim {
    target: usize,
    value: u64,
    reads: BTreeMap<(usize, usize), u8>,
    outside: usize,
}

struct Rules<'a> {
    rows: Vec<Row<'a>>,
    claims: Vec<Claim>,
}

type Choices = Vec<Vec<Option<usize>>>;

fn fields(v: &Value, allowed: &[&str]) -> Result<(), String> {
    let m = v.as_object().ok_or("expected an object for query_exposure")?;
    if m.keys().any(|k| !allowed.contains(&k.as_str())) {
        return Err("unexpected field for query_exposure".into());
    }
    Ok(())
}

fn label(v: &Value) -> Result<u64, String> {
    v.as_u64().ok_or("expected an unsigned automaton label".into())
}

fn index(v: &Value, bound: usize) -> Result<usize, String> {
    v.as_u64().and_then(|x| usize::try_from(x).ok()).filter(|&x| x < bound).ok_or("invalid query_exposure index".into())
}

fn tuple(v: &Value, n: usize) -> Result<&[Value], String> {
    v.as_array().filter(|a| a.len() == n).map(Vec::as_slice).ok_or("wrong query_exposure tuple length".into())
}

impl Automaton {
    fn read(value: Option<&Value>) -> Result<Self, String> {
        let Some(v) = value else { return Ok(Self { initial: 0, next: vec![[0, 1], [1, 0]], labels: vec![0, 1] }) };
        fields(v, &["initial", "next", "labels"])?;
        let labels = v["labels"]
            .as_array()
            .ok_or("expected automaton labels")?
            .iter()
            .map(label)
            .collect::<Result<Vec<_>, _>>()?;
        let n = labels.len();
        let initial = index(&v["initial"], n)?;
        let mut next = Vec::new();
        for pair in tuple(&v["next"], n)? {
            let pair = tuple(pair, 2)?;
            next.push([index(&pair[0], n)?, index(&pair[1], n)?]);
        }
        Ok(Self { initial, next, labels })
    }

    fn inspect<'a>(&self, word: &'a Value) -> Result<Row<'a>, String> {
        let bits = word.as_str().ok_or("expected a binary row")?.as_bytes();
        if bits.is_empty() || bits.iter().any(|&b| b != b'0' && b != b'1') {
            return Err("expected a nonempty binary row".into());
        }
        let mut prefix = Vec::with_capacity(bits.len());
        let mut state = self.initial;
        for &b in bits {
            prefix.push(state);
            state = self.next[state][usize::from(b - b'0')];
        }
        let label = self.labels[state];
        // suffix[s] is the output from state s just after the current bit.
        let mut suffix = self.labels.clone();
        let mut prev = suffix.clone();
        let mut sensitive = vec![false; bits.len()];
        for j in (0..bits.len()).rev() {
            let bit = usize::from(bits[j] - b'0');
            sensitive[j] = suffix[self.next[prefix[j]][1 - bit]] != label;
            for (p, step) in prev.iter_mut().zip(&self.next) {
                *p = suffix[step[bit]];
            }
            std::mem::swap(&mut suffix, &mut prev);
        }
        Ok(Row { bits, label, sensitive })
    }
}

impl Claim {
    fn read(v: &Value, rows: &[Row<'_>]) -> Result<Self, String> {
        fields(v, &["row", "value", "reads"])?;
        let target = index(&v["row"], rows.len())?;
        let value = label(&v["value"])?;
        let mut reads = BTreeMap::new();
        for obs in v["reads"].as_array().ok_or("expected query_exposure reads")? {
            let obs = tuple(obs, 3)?;
            let i = index(&obs[0], rows.len())?;
            let j = index(&obs[1], rows[i].bits.len())?;
            let b = index(&obs[2], 2)? as u8 + b'0';
            if reads.insert((i, j), b).is_some_and(|c| c != b) {
                return Err("conflicting repeated read".into());
            }
        }
        let outside = reads.keys().filter(|&&(i, _)| i != target).count();
        Ok(Self { target, value, reads, outside })
    }

    fn active(&self, rows: &[Row<'_>]) -> bool {
        self.reads.iter().all(|(&(i, j), &b)| rows[i].bits[j] == b)
    }
}

impl<'a> Rules<'a> {
    fn standard(v: &'a Value) -> Result<Self, String> {
        fields(v, &["table", "claims", "automaton", "certificate"])?;
        let automaton = Automaton::read(v.get("automaton"))?;
        let rows = v["table"]
            .as_array()
            .filter(|r| !r.is_empty())
            .ok_or("expected a nonempty query table")?
            .iter()
            .map(|r| automaton.inspect(r))
            .collect::<Result<Vec<_>, _>>()?;
        let claims = v["claims"]
            .as_array()
            .ok_or("expected query_exposure claims")?
            .iter()
            .map(|c| Claim::read(c, &rows))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self { rows, claims })
    }

    fn read_choices(&self, cert: &Value) -> Result<Choices, String> {
        fields(cert, &["choices"])?;
        let mut choices = Vec::new();
        for (row, data) in self.rows.iter().zip(tuple(&cert["choices"], self.rows.len())?) {
            let mut ids = Vec::new();
            for id in tuple(data, row.bits.len())? {
                ids.push(if id.is_null() { None } else { Some(index(id, self.claims.len())?) });
            }
            choices.push(ids);
        }
        Ok(choices)
    }

    fn search(&self) -> Choices {
        let mut pending: Vec<Vec<_>> =
            self.rows.iter().map(|r| (0..r.bits.len()).filter(|&j| r.sensitive[j]).collect()).collect();
        let mut choices: Choices = self.rows.iter().map(|r| vec![None; r.bits.len()]).collect();
        let mut order: Vec<_> = self
            .claims
            .iter()
            .enumerate()
            .filter(|(_, c)| c.active(&self.rows))
            .map(|(id, c)| (c.outside, id))
            .collect();
        order.sort_unstable();
        for (_, id) in order {
            let claim = &self.claims[id];
            let i = claim.target;
            // Each visit to a pending coordinate either removes it or
            // charges a distinct listed read of this claim.
            pending[i].retain(|&j| {
                if claim.reads.contains_key(&(i, j)) {
                    true
                } else {
                    choices[i][j] = Some(id);
                    false
                }
            });
        }
        choices
    }

    fn judge(&self, choices: &Choices) -> Value {
        let cert = json!({"choices":choices});
        let mut active = Vec::with_capacity(self.claims.len());
        for (id, claim) in self.claims.iter().enumerate() {
            let ok = claim.active(&self.rows);
            active.push(ok);
            let actual = self.rows[claim.target].label;
            if ok && actual != claim.value {
                return json!({"verdict":"false","certificate":cert,
                    "counterexample":{"reason":"wrong_output","claim":id,"row":claim.target,
                    "actual":actual,"claimed":claim.value}});
            }
        }
        let mut score = Rational::new();
        let mut report = Vec::new();
        for (i, (row, selected)) in self.rows.iter().zip(choices).enumerate() {
            let mut subtotal = Rational::new();
            let mut count = 0;
            for (j, &id) in selected.iter().enumerate() {
                let Some(id) = id else { continue };
                let c = &self.claims[id];
                let reason = if !active[id] {
                    "inactive"
                } else if c.target != i {
                    "wrong_row"
                } else if !row.sensitive[j] {
                    "insensitive"
                } else if c.reads.contains_key(&(i, j)) {
                    "read_coordinate"
                } else {
                    let denominator = Integer::from(row.bits.len()) + c.outside;
                    subtotal += Rational::from((Integer::from(1), denominator));
                    count += 1usize;
                    continue;
                };
                return json!({"verdict":"false","certificate":cert,
                    "counterexample":{"reason":reason,"claim":id,"row":i,"column":j}});
            }
            score += &subtotal;
            report.push(json!({"label":row.label,"sensitive":row.sensitive.iter().filter(|&&b| b).count(),
                "selected":count,"exposure":subtotal.to_string()}));
        }
        json!({"verdict":"proved","certificate":cert,"rows":report,
            "active":active.iter().filter(|&&b| b).count(),"exposure":score.to_string()})
    }
}

/// Soundness refers only to the listed family and the supplied table.
/// A wrong active output invalidates the whole family even if unselected.
pub fn call_json(v: &Value) -> Result<Value, String> {
    let rules = Rules::standard(v)?;
    let choices = if let Some(c) = v.get("certificate") { rules.read_choices(c)? } else { rules.search() };
    Ok(rules.judge(&choices))
}
