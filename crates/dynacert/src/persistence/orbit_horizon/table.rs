//! A table entry is a straight-line program for a word. Its matrix is
//! reconstructed from the pointers, never taken from the certificate.
use super::{fields, index, json, multiply, plan::Step, tuple, Input, Integer, Matrix, Plan, Value, Q};
use std::collections::BTreeSet;

pub(super) struct Entry {
    pub matrix: Matrix,
    pub length: Integer,
}

pub(super) struct Block {
    pub size: Integer,
    pub entries: Vec<Entry>,
}

pub(super) struct Verified {
    pub root: Block,
    pub products: usize,
    pub closed: bool,
    pub rounded: bool,
}

enum Source<'a> {
    Leaves(&'a [Matrix]),
    Product(&'a Block, &'a Block),
}

type Pair = (usize, usize);

impl<'a> Source<'a> {
    fn new(input: &'a Input, blocks: &'a [Block], step: &Step) -> Self {
        match step.parents {
            None if step.size == 0 => Self::Leaves(&[]),
            None => Self::Leaves(&input.letters),
            Some((i, j)) => Self::Product(&blocks[i], &blocks[j]),
        }
    }

    fn shape(&self) -> Pair {
        match self {
            Self::Leaves(a) => (a.len() + 1, 1),
            Self::Product(l, r) => (l.entries.len(), r.entries.len()),
        }
    }

    fn pairs(&self) -> impl Iterator<Item = Pair> {
        let (n, m) = self.shape();
        (0..n).flat_map(move |i| (0..m).map(move |j| (i, j)))
    }

    fn cost(&self) -> usize {
        let (n, m) = self.shape();
        if matches!(self, Self::Leaves(_)) {
            0
        } else {
            n.saturating_mul(m)
        }
    }

    fn read(&self, v: &Value) -> Result<Pair, String> {
        let (n, m) = self.shape();
        match self {
            Self::Leaves(_) => Ok((index(v, n)?, 0)),
            Self::Product(..) => {
                let p = tuple(v, 2)?;
                Ok((index(&p[0], n)?, index(&p[1], m)?))
            }
        }
    }

    fn pointer(&self, (i, j): Pair) -> Value {
        if matches!(self, Self::Leaves(_)) {
            json!(i)
        } else {
            json!([i, j])
        }
    }

    fn build(&self, (i, j): Pair, plan: &Plan, rounded: &mut bool) -> Entry {
        let (mut matrix, length) = match self {
            Self::Leaves(_) if i == 0 => {
                let identity = (0..3).map(|a| (0..3).map(|b| Q::from(u32::from(a == b))).collect()).collect();
                (identity, Integer::from(0))
            }
            Self::Leaves(a) => (a[i - 1].clone(), Integer::from(1)),
            Self::Product(l, r) => {
                let x = &l.entries[i];
                let y = &r.entries[j];
                (multiply(&x.matrix, &y.matrix), Integer::from(&x.length + &y.length))
            }
        };
        *rounded |= plan.round(&mut matrix);
        Entry { matrix, length }
    }
}

// A fixed point of squaring with all leaves present covers every further
// concatenation. An unchanged cardinality alone would not prove this.
fn closed(step: &Step, blocks: &[Block], entries: &[Entry]) -> bool {
    let Some((i, j)) = step.parents else {
        return false;
    };
    if i != j || blocks[i].entries.len() != entries.len() {
        return false;
    }
    let table = entries.iter().map(|x| &x.matrix).collect::<BTreeSet<_>>();
    blocks[i].entries.iter().chain(&blocks[0].entries).all(|x| table.contains(&x.matrix))
}

pub(super) fn discover(input: &Input, plan: &Plan) -> (Value, usize) {
    let mut products = 0;
    let mut blocks = Vec::new();
    let mut proof = vec![];
    let mut rounded = false;
    for step in &plan.steps {
        let source = Source::new(input, &blocks, step);
        if source.cost() > plan.budget - products {
            break;
        }
        products += source.cost();
        let mut seen = BTreeSet::new();
        let mut entries = vec![];
        let mut choices = vec![];
        for pair in source.pairs() {
            let item = source.build(pair, plan, &mut rounded);
            if seen.insert(item.matrix.clone()) {
                entries.push(item);
                choices.push(source.pointer(pair));
            }
        }
        proof.push(json!({"length":step.size.to_string(),"parents":step.parents,"choices":choices}));
        if closed(step, &blocks, &entries) {
            break;
        }
        blocks.push(Block { size: step.size.clone(), entries });
    }
    (json!({"blocks":proof}), products)
}

// Any realizing pair may be supplied. First establish realizability, then
// check coverage of all other pairs, including those with a rounded output
// equal to a selected entry. Every pair is multiplied exactly once.
fn replay(source: &Source<'_>, plan: &Plan, rounded: &mut bool, choices: &Value) -> Result<Vec<Entry>, String> {
    let (n, m) = source.shape();
    let choices = choices
        .as_array()
        .filter(|v| !v.is_empty() && v.len() <= n.saturating_mul(m))
        .ok_or("invalid number of choices")?;
    let mut entries = Vec::with_capacity(choices.len());
    let mut used = BTreeSet::new();
    for choice in choices {
        let pair = source.read(choice)?;
        if !used.insert(pair) {
            return Err("repeated word pointer".into());
        }
        entries.push(source.build(pair, plan, rounded));
    }
    let table = entries.iter().map(|x| &x.matrix).collect::<BTreeSet<_>>();
    if table.len() != entries.len() {
        return Err("duplicate matrix".into());
    }
    for pair in source.pairs() {
        if !used.contains(&pair) && !table.contains(&source.build(pair, plan, rounded).matrix) {
            return Err("uncovered matrix".into());
        }
    }
    Ok(entries)
}

pub(super) fn verify(input: &Input, plan: &Plan, certificate: &Value) -> Result<Verified, String> {
    fields(certificate, &["blocks"])?;
    let proof = certificate["blocks"]
        .as_array()
        .filter(|v| !v.is_empty() && v.len() <= plan.steps.len())
        .ok_or("invalid number of blocks")?;
    let mut products = 0;
    let mut blocks = Vec::new();
    let mut rounded = false;
    let mut fixed = false;
    for step in &plan.steps {
        let source = Source::new(input, &blocks, step);
        if source.cost() > plan.budget - products {
            break;
        }
        products += source.cost();
        let record = proof.get(blocks.len()).ok_or("missing block")?;
        fields(record, &["length", "parents", "choices"])?;
        if record.get("parents") != Some(&json!(step.parents)) || record["length"] != step.size.to_string() {
            return Err("wrong block schedule".into());
        }
        let entries = replay(&source, plan, &mut rounded, &record["choices"])?;
        fixed = closed(step, &blocks, &entries);
        blocks.push(Block { size: step.size.clone(), entries });
        if fixed {
            break;
        }
    }
    if blocks.len() != proof.len() {
        return Err("unexpected block".into());
    }
    Ok(Verified { root: blocks.pop().ok_or("missing leaves")?, products, closed: fixed, rounded })
}
