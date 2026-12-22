//! Affine descriptions of deterministic Boolean circuits.
//! A negative witness needs at most one gate per parameter and one
//! conflict. The checker only uses the listed gates and their parents.
//! All bit masks are nonnegative GMP integers.

use super::binary::{fields, index, label};
use rug::Integer;
use serde_json::{json, Value};
use std::collections::BTreeMap;

pub mod audit;
pub mod support;

fn digits(v: &Value) -> Result<&str, String> {
    v.as_str()
        .filter(|s| s.bytes().all(|b| matches!(b, b'0' | b'1')) && u32::try_from(s.len()).is_ok())
        .ok_or("expected a bit string".into())
}

fn mask(s: &str) -> Result<Integer, String> {
    if s.is_empty() {
        return Ok(Integer::new());
    }
    Integer::from_str_radix(s, 2).map_err(|_| "invalid mask".into())
}

fn display(value: &Integer, width: usize) -> String {
    if width == 0 {
        String::new()
    } else {
        format!("{value:0width$b}")
    }
}

#[derive(Clone)]
struct Form {
    bits: Integer,
    c: bool,
}

impl Form {
    fn value(&self, x: &Integer) -> bool {
        let overlap = Integer::from(&self.bits & x);
        self.c ^ (overlap.count_ones().expect("nonnegative mask") & 1 == 1)
    }
}

struct Gate<F = Form> {
    parents: Vec<usize>,
    table: Vec<bool>,
    form: F,
}

impl<F> Gate<F> {
    fn read_rule(g: &Value, i: usize, form: F) -> Result<Self, String> {
        let parents = g["parents"]
            .as_array()
            .filter(|p| p.len() <= 2)
            .ok_or("expected at most two parents")?
            .iter()
            .map(|j| index(j, i))
            .collect::<Result<Vec<_>, _>>()?;
        let table = digits(&g["table"])?;
        if table.len() != 1usize << parents.len() {
            return Err("wrong truth table length".into());
        }
        Ok(Self { parents, table: table.bytes().map(|c| c == b'1').collect(), form })
    }

    fn apply(&self, mut value: impl FnMut(usize) -> Result<bool, String>) -> Result<bool, String> {
        let mut i = 0;
        for &p in &self.parents {
            i = 2 * i + usize::from(value(p)?);
        }
        Ok(self.table[i])
    }
}

struct Problem {
    gates: Vec<Gate>,
    width: usize,
}

enum Proof {
    Coefficients(Integer),
    Conflict(Vec<usize>),
}

// Each pivot stores an equation c + bits · x = 0 over F2.
// The highest nonzero bit is its pivot. The first missing pivot
// is enough to detect that a value is still undetermined.
#[derive(Default)]
struct Basis(BTreeMap<u32, Form>);

enum Change {
    Free,
    Redundant,
    Conflict,
}

impl Basis {
    fn reduce(&self, input: &Form) -> Form {
        let mut row = input.clone();
        while let Some(p) = row.bits.significant_bits().checked_sub(1) {
            let Some(other) = self.0.get(&p) else { break };
            row.bits ^= &other.bits;
            row.c ^= other.c;
        }
        row
    }

    fn forced(&self, input: &Form) -> Result<bool, String> {
        let row = self.reduce(input);
        if row.bits != 0 {
            return Err("a parent is not forced by earlier gates".into());
        }
        Ok(row.c)
    }

    fn constrain(&mut self, input: &Form, value: bool) -> Change {
        let mut row = self.reduce(input);
        row.c ^= value;
        if let Some(p) = row.bits.significant_bits().checked_sub(1) {
            self.0.insert(p, row);
            Change::Free
        } else if row.c {
            Change::Conflict
        } else {
            Change::Redundant
        }
    }

    fn solution(&self) -> Integer {
        let mut x = Integer::new();
        for (&p, row) in &self.0 {
            let v = row.value(&x);
            x.set_bit(p, v);
        }
        x
    }
}

impl Problem {
    fn read(data: &Value) -> Result<Self, String> {
        fields(data, &["gates", "target", "certificate"])?;
        let rows = data["gates"].as_array().filter(|a| !a.is_empty()).ok_or("need a nonempty gate list")?;
        let width = digits(&rows[0]["form"])?.len().checked_sub(1).ok_or("need an affine constant")?;
        let mut gates = Vec::with_capacity(rows.len());
        for (i, g) in rows.iter().enumerate() {
            fields(g, &["parents", "table", "form"])?;
            let form = digits(&g["form"])?;
            if form.len() != width + 1 {
                return Err("wrong affine form length".into());
            }
            gates.push(Gate::read_rule(g, i, Form { bits: mask(&form[1..])?, c: form.starts_with('1') })?);
        }
        if let Some(t) = data.get("target") {
            fields(t, &["gate", "bit"])?;
            let out = index(&t["gate"], rows.len())?;
            let bit = label(&t["bit"])?;
            if bit > 1 {
                return Err("target must be one bit".into());
            }
            // A final identity gate with a prescribed constant form.
            gates.push(Gate {
                parents: vec![out],
                table: vec![false, true],
                form: Form { bits: Integer::new(), c: bit == 1 },
            });
        }
        Ok(Self { gates, width })
    }

    fn proof(&self, v: &Value) -> Result<Proof, String> {
        if let Some(c) = v.get("coefficients") {
            fields(v, &["coefficients"])?;
            let x = digits(c)?;
            if x.len() != self.width {
                return Err("wrong coefficient count".into());
            }
            return Ok(Proof::Coefficients(mask(x)?));
        }
        fields(v, &["conflict"])?;
        let ids = v["conflict"]
            .as_array()
            .filter(|s| !s.is_empty() && s.len() <= self.width + 1)
            .ok_or("conflict length must be between 1 and parameter count plus 1")?;
        Ok(Proof::Conflict(ids.iter().map(|j| index(j, self.gates.len())).collect::<Result<_, _>>()?))
    }

    // Only search evaluates the original circuit in topological order.
    fn search(&self) -> Result<Proof, String> {
        let mut basis = Basis::default();
        let mut kept = Vec::new();
        let mut truth = Vec::with_capacity(self.gates.len());
        for (i, g) in self.gates.iter().enumerate() {
            let v = g.apply(|j| Ok(truth[j]))?;
            truth.push(v);
            match basis.constrain(&g.form, v) {
                Change::Free => kept.push(i),
                Change::Redundant => (),
                Change::Conflict => {
                    kept.push(i);
                    return Ok(Proof::Conflict(kept));
                }
            }
        }
        Ok(Proof::Coefficients(basis.solution()))
    }

    fn check(&self, proof: &Proof) -> Result<Value, String> {
        match proof {
            Proof::Coefficients(x) => {
                if x < &0 || x.significant_bits() as usize > self.width {
                    return Err("coefficient overflow".into());
                }
                let values = self.gates.iter().map(|g| g.form.value(x)).collect::<Vec<_>>();
                for (i, g) in self.gates.iter().enumerate() {
                    if g.apply(|j| Ok(values[j]))? != values[i] {
                        return Err("coefficients violate a gate equation".into());
                    }
                }
                Ok(
                    json!({"verdict":"proved","parameters":self.width,"certificate":{"coefficients":display(x,self.width)}}),
                )
            }
            Proof::Conflict(ids) => {
                if ids.is_empty() || ids.len() > self.width + 1 || ids.windows(2).any(|p| p[0] >= p[1]) {
                    return Err("need a short strictly increasing conflict".into());
                }
                let mut basis = Basis::default();
                for (i, &j) in ids.iter().enumerate() {
                    let g = self.gates.get(j).ok_or("invalid gate")?;
                    let rule = g.apply(|p| basis.forced(&self.gates[p].form))?;
                    match basis.constrain(&g.form, rule) {
                        Change::Free => (),
                        Change::Redundant => return Err("redundant gate in conflict".into()),
                        Change::Conflict if i + 1 == ids.len() => {
                            return Ok(json!({"verdict":"false","parameters":self.width,
                            "certificate":{"conflict":ids},"forced_bit":u8::from(!rule),"rule_bit":u8::from(rule)}))
                        }
                        Change::Conflict => return Err("conflict must end at the first discrepancy".into()),
                    }
                }
                Err("last gate is still consistent".into())
            }
        }
    }
}

pub fn call_json(data: &Value) -> Result<Value, String> {
    let p = Problem::read(data)?;
    let cert = match data.get("certificate") {
        Some(v) => p.proof(v)?,
        None => p.search()?,
    };
    p.check(&cert)
}
