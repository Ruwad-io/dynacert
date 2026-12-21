//! Compressed stack prefixes. A concatenation and a cut keep the previous
//! word definitions. Equality of a batch of equal-length pairs is checked
//! by recompression, without hashing, modular tests, or full expansion.
use rug::Integer;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

pub(super) type Word = usize;
pub(super) const EMPTY: Word = 0;

#[derive(Clone, Copy)]
pub(super) enum Node {
    Empty,
    Letter(usize),
    Join(Word, Word),
}

pub(super) struct Words {
    nodes: Vec<Node>,
    sizes: Vec<Integer>,
    known: BTreeMap<(Word, Word), Word>,
    tests: BTreeSet<(Word, Word)>,
    alphabet: usize,
}

impl Words {
    pub(super) fn new(alphabet: usize) -> Self {
        let mut nodes = vec![Node::Empty];
        nodes.extend((0..alphabet).map(Node::Letter));
        let mut sizes = vec![Integer::from(1); nodes.len()];
        sizes[EMPTY] = Integer::new();
        Self { nodes, sizes, known: BTreeMap::new(), tests: BTreeSet::new(), alphabet }
    }

    pub(super) fn size(&self, u: Word) -> &Integer {
        &self.sizes[u]
    }

    pub(super) fn node(&self, w: Word) -> Node {
        self.nodes[w]
    }

    pub(super) fn join(&mut self, a: Word, b: Word) -> Word {
        if a == EMPTY {
            return b;
        }
        if b == EMPTY {
            return a;
        }
        if let Some(&v) = self.known.get(&(a, b)) {
            return v;
        }
        let v = self.nodes.len();
        self.nodes.push(Node::Join(a, b));
        self.sizes.push(Integer::from(&self.sizes[a] + &self.sizes[b]));
        self.known.insert((a, b), v);
        v
    }

    pub(super) fn literal(&mut self, symbols: &[usize]) -> Word {
        let mut level: Vec<_> = symbols.iter().map(|&s| s + 1).collect();
        while level.len() > 1 {
            level = level.chunks(2).map(|p| self.join(p[0], p.get(1).copied().unwrap_or(EMPTY))).collect();
        }
        level.first().copied().unwrap_or(EMPTY)
    }

    // Rebuild the two truncated trees along a single descent. Neither
    // result has greater depth than the original. No recursive call stack.
    pub(super) fn split(&mut self, mut u: Word, mut k: Integer) -> (Word, Word) {
        let mut left = Vec::new();
        let mut right = Vec::new();
        while k != 0 && k != self.sizes[u] {
            let Node::Join(a, b) = self.nodes[u] else { unreachable!("cut inside a letter") };
            if k < self.sizes[a] {
                right.push(b);
                u = a;
            } else {
                left.push(a);
                k -= &self.sizes[a];
                u = b;
            }
        }
        if k == 0 {
            right.push(u);
        } else {
            left.push(u);
        }
        let a = left.into_iter().rev().fold(EMPTY, |w, v| self.join(v, w));
        let b = right.into_iter().rev().fold(EMPTY, |w, v| self.join(w, v));
        (a, b)
    }

    // Require that short is a prefix of long. Equality obligations will
    // all be checked before returning any result to the user.
    fn remove(&mut self, long: Word, short: Word) -> Word {
        if long == short {
            return EMPTY;
        }
        if short == EMPTY {
            return long;
        }
        let (prefix, rest) = self.split(long, self.sizes[short].clone());
        if prefix != short {
            self.tests.insert((prefix.min(short), prefix.max(short)));
        }
        rest
    }

    /// Compose two partial actions (needed, written), top first.
    pub(super) fn compose(&mut self, (a, b): (Word, Word), (c, d): (Word, Word)) -> (Word, Word) {
        if self.sizes[b] >= self.sizes[c] {
            let rest = self.remove(b, c);
            (a, self.join(d, rest))
        } else {
            let rest = self.remove(c, b);
            (self.join(a, rest), d)
        }
    }

    pub(super) fn check(&self) -> Result<(), String> {
        if self.agree(&self.tests)? {
            Ok(())
        } else {
            Err("stack trace reads a different symbol than the one present".into())
        }
    }

    pub(super) fn equal(&self, u: Word, v: Word) -> Result<bool, String> {
        if u == v {
            return Ok(true);
        }
        if self.size(u) != self.size(v) {
            return Ok(false);
        }
        self.agree(&BTreeSet::from([(u, v)]))
    }

    fn agree(&self, pairs: &BTreeSet<(Word, Word)>) -> Result<bool, String> {
        if pairs.is_empty() {
            return Ok(true);
        }
        // The two concatenations have the very same cut positions. A
        // mismatch inside any pair must be visible in the whole words.
        let mut used = vec![false; self.nodes.len()];
        for &(u, v) in pairs {
            used[u] = true;
            used[v] = true;
        }
        for (i, node) in self.nodes.iter().enumerate().rev() {
            if used[i] {
                if let Node::Join(a, b) = *node {
                    used[a] = true;
                    used[b] = true;
                }
            }
        }
        let mut rows = vec![Vec::new(); self.nodes.len()];
        for (i, node) in self.nodes.iter().enumerate() {
            if used[i] {
                rows[i] = match *node {
                    Node::Empty => Vec::new(),
                    Node::Letter(a) => vec![Letter(a)],
                    Node::Join(a, b) => vec![Ref(a), Ref(b)],
                };
            }
        }
        rows.push(pairs.iter().map(|&(u, _)| Ref(u)).collect());
        rows.push(pairs.iter().map(|&(_, v)| Ref(v)).collect());
        Grammar { rows, next: self.alphabet }.equal()
    }
}

#[derive(Clone, Copy)]
enum Token {
    Letter(usize),
    Ref(usize),
}
use Token::{Letter, Ref};

#[derive(Clone)]
enum Part {
    Run(usize, Integer),
    Body(usize),
}

struct Border {
    first: Option<Part>,
    last: Option<Part>,
    body: bool,
}

#[derive(PartialEq, Eq, PartialOrd, Ord)]
enum Code {
    Block(usize, Integer),
    Pair(usize, usize),
}

enum Phase<'a> {
    Blocks,
    Pairs(&'a BTreeSet<usize>),
}

impl Phase<'_> {
    fn append(&self, q: &mut VecDeque<Part>, p: Part) {
        if matches!(self, Self::Blocks) {
            if let (Some(Part::Run(a, n)), Part::Run(b, m)) = (q.back_mut(), &p) {
                if a == b {
                    *n += m;
                    return;
                }
            }
        }
        q.push_back(p);
    }

    fn expose(&self, row: &[Token], borders: &[Border]) -> VecDeque<Part> {
        let mut q = VecDeque::new();
        for &token in row {
            match token {
                Letter(a) => self.append(&mut q, Part::Run(a, Integer::from(1))),
                Ref(i) => {
                    let b = &borders[i];
                    if let Some(ref a) = b.first {
                        self.append(&mut q, a.clone());
                    }
                    if b.body {
                        q.push_back(Part::Body(i));
                    }
                    if let Some(ref a) = b.last {
                        self.append(&mut q, a.clone());
                    }
                }
            }
        }
        q
    }

    // For blocks, remove both outer runs. For pairs L -> R, remove
    // a first letter in R and a last letter in L. No selected block or
    // pair can then cross the remaining body of any reference.
    fn pop(&self, q: &mut VecDeque<Part>) -> Border {
        let first = match (self, q.front()) {
            (Self::Blocks, Some(Part::Run(..))) => q.pop_front(),
            (Self::Pairs(left), Some(Part::Run(a, _))) if !left.contains(a) => q.pop_front(),
            _ => None,
        };
        let last = match (self, q.back()) {
            (Self::Blocks, Some(Part::Run(..))) => q.pop_back(),
            (Self::Pairs(left), Some(Part::Run(a, _))) if left.contains(a) => q.pop_back(),
            _ => None,
        };
        Border { first, last, body: !q.is_empty() }
    }
}

struct Grammar {
    // Last two entries are start words. They are never used as references.
    rows: Vec<Vec<Token>>,
    next: usize,
}

impl Grammar {
    fn compress(&mut self, phase: Phase<'_>) -> Result<(), String> {
        let mut table = BTreeMap::new();
        let mut borders = Vec::new();
        let roots = self.rows.len() - 2;
        for (i, row) in self.rows.iter_mut().enumerate() {
            let mut q = phase.expose(row, &borders);
            if i < roots {
                borders.push(phase.pop(&mut q));
            }
            row.clear();
            while let Some(p) = q.pop_front() {
                let (a, n) = match p {
                    Part::Body(j) => {
                        row.push(Ref(j));
                        continue;
                    }
                    Part::Run(a, n) => (a, n),
                };
                let code = match (&phase, q.front()) {
                    (Phase::Blocks, _) if n > 1 => Code::Block(a, n),
                    (Phase::Pairs(left), Some(Part::Run(b, _))) if left.contains(&a) && !left.contains(b) => {
                        let code = Code::Pair(a, *b);
                        q.pop_front();
                        code
                    }
                    _ => {
                        row.push(Letter(a));
                        continue;
                    }
                };
                let id = match table.get(&code) {
                    Some(&id) => id,
                    None => {
                        let id = self.next;
                        self.next = id.checked_add(1).ok_or("compressed alphabet overflow")?;
                        table.insert(code, id);
                        id
                    }
                };
                row.push(Letter(id));
            }
        }
        Ok(())
    }

    // Track first/last and length without expanding a row. Every referenced
    // variable is nonempty after the border pass.
    fn spans(&self) -> Vec<Span> {
        let mut spans: Vec<Span> = Vec::with_capacity(self.rows.len());
        for row in &self.rows {
            let mut value = Span::default();
            for &tok in row {
                let first_token = value.length == 0;
                let (first, last) = match tok {
                    Letter(a) => {
                        value.length += 1;
                        (a, a)
                    }
                    Ref(i) => {
                        value.length += &spans[i].length;
                        (spans[i].first, spans[i].last)
                    }
                };
                if first_token {
                    value.first = first;
                }
                value.last = last;
            }
            spans.push(value);
        }
        spans
    }

    // Each adjacency in a start word belongs to exactly one expanded row.
    // A greedy undirected cut captures at least half the total weight,
    // then its heavier orientation captures at least a quarter.
    fn left_side(&self, spans: &[Span]) -> BTreeSet<usize> {
        let n = self.rows.len();
        let mut count = vec![Integer::new(); n];
        count[n - 2] = Integer::from(1);
        count[n - 1] = Integer::from(1);
        let mut incoming = BTreeMap::<usize, Vec<(usize, usize)>>::new();
        let mut edges = Vec::new();
        for i in (0..n).rev() {
            if count[i] == 0 {
                continue;
            }
            let mut prev = None;
            for &tok in &self.rows[i] {
                let (a, b) = match tok {
                    Letter(x) => (x, x),
                    Ref(j) => {
                        let copies = count[i].clone();
                        count[j] += copies;
                        (spans[j].first, spans[j].last)
                    }
                };
                if let Some(u) = prev {
                    if u != a {
                        let small = usize::min(u, a);
                        let large = usize::max(u, a);
                        incoming.entry(small).or_default();
                        incoming.entry(large).or_default().push((small, i));
                        edges.push((u, a, i));
                    }
                }
                prev = Some(b);
            }
        }
        let mut left = BTreeSet::new();
        for (v, earlier) in incoming {
            let mut diff = Integer::new();
            for (p, i) in earlier {
                if left.contains(&p) {
                    diff -= &count[i];
                } else {
                    diff += &count[i];
                }
            }
            if diff >= 0 {
                left.insert(v);
            }
        }
        let mut direction = Integer::new();
        for &(a, b, i) in &edges {
            match (left.contains(&a), left.contains(&b)) {
                (true, false) => direction += &count[i],
                (false, true) => direction -= &count[i],
                _ => (),
            }
        }
        if direction >= 0 {
            left
        } else {
            edges.iter().flat_map(|&(a, b, _)| [a, b]).filter(|x| !left.contains(x)).collect()
        }
    }

    fn equal(&mut self) -> Result<bool, String> {
        let n = self.rows.len();
        let mut previous: Option<Integer> = None;
        loop {
            self.compress(Phase::Blocks)?;
            let span = self.spans();
            let (a, b) = (&span[n - 2], &span[n - 1]);
            if a.length != b.length || a.first != b.first || a.last != b.last {
                return Ok(false);
            }
            if a.length <= 1 {
                return Ok(true);
            }
            if previous.as_ref().is_some_and(|p| a.length >= *p) {
                return Err("compressed comparison made no progress".into());
            }
            previous = Some(a.length.clone());
            let left = self.left_side(&span);
            self.compress(Phase::Pairs(&left))?;
        }
    }
}

#[derive(Default)]
struct Span {
    first: usize,
    last: usize,
    length: Integer,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bits(n: usize, v: usize) -> Vec<usize> {
        (0..n).map(|i| (v >> i) & 1).collect()
    }

    #[test]
    fn binary_pairs_at_different_cuts() {
        for n in 1..=6 {
            for a in 0..1 << n {
                for b in 0..1 << n {
                    let mut w = Words::new(2);
                    let u = w.literal(&bits(n, a));
                    let v = bits(n, b).into_iter().fold(0, |p, i| w.join(p, i + 1));
                    assert_eq!(w.remove(u, v), EMPTY);
                    assert_eq!(w.check().is_ok(), a == b, "{n} {a} {b}");
                }
            }
        }
    }

    #[test]
    fn all_single_changes_and_rotated_splits() {
        for n in [19, 41, 97, 181] {
            let a: Vec<_> = (0..n).map(|i| (i * i + i / 5 + i / 17) % 7).collect();
            for i in 0..n {
                let mut w = Words::new(7);
                let u = w.literal(&a);
                let (l, r) = w.split(u, Integer::from(i));
                let rotating = w.join(r, l);
                let mut different = a.clone();
                different.rotate_left(i);
                let reference = w.literal(&different);
                w.remove(rotating, reference);
                w.check().unwrap();
                different[i] = (different[i] + 1) % 7;
                let changed = w.literal(&different);
                w.remove(rotating, changed);
                assert!(w.check().is_err());
            }
        }
    }

    #[test]
    fn long_runs_join_through_references() {
        let mut w = Words::new(2);
        let mut v = 1;
        for _ in 0..300 {
            v = w.join(v, v);
        }
        let l = w.join(2, v);
        let r = w.join(v, 2);
        let a = w.join(l, r);
        let double = w.join(v, v);
        let middle = w.join(double, 2);
        let b = w.join(2, middle);
        w.remove(a, b);
        w.check().unwrap();
        let (prefix, suffix) = w.split(double, Integer::from(1) << 300);
        assert_eq!(prefix, v);
        assert_eq!(suffix, v);
    }
}
