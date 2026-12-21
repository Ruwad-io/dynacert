//! Recover the next piece of a unique word from compressed prefix tests.
//! Keep the starts of a length-m pattern covering each grammar cut in
//! two half-windows. Within a half-window all starts form one arithmetic
//! progression. Doubling m needs just a path down the grammar per window.
use super::words::{Node, Word, Words, EMPTY};
use rug::Integer;
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug)]
struct Starts {
    first: Integer,
    last: Integer,
    step: Integer,
}

impl Starts {
    fn one(i: Integer) -> Self {
        Self { first: i.clone(), last: i, step: Integer::from(1) }
    }

    fn contains(&self, x: &Integer) -> bool {
        &self.first <= x && x <= &self.last && Integer::from(x - &self.first) % &self.step == 0
    }

    fn translated_clip(&self, offset: &Integer, lo: &Integer, hi: &Integer) -> Option<Self> {
        let mut first = Integer::from(&self.first + offset);
        let last = Integer::from(&self.last + offset);
        if first > *hi || last < *lo {
            return None;
        }
        if first < *lo {
            let jumps = (Integer::from(lo - &first) + &self.step - 1u32) / &self.step;
            first += jumps * &self.step;
        }
        if first > *hi {
            return None;
        }
        let last = if last <= *hi { last } else { Integer::from(hi - &first) / &self.step * &self.step + &first };
        Some(Self { first, last, step: self.step.clone() })
    }

    // Used only on a complete union of matches in a half-window.
    // If d is the smallest gap, two consecutive matches farther
    // apart would overlap by >= d letters and force a match in between.
    fn union(runs: &[Self]) -> Option<Self> {
        let first = runs.iter().map(|r| &r.first).min()?.clone();
        let last = runs.iter().map(|r| &r.last).max()?.clone();
        let second = runs
            .iter()
            .filter(|r| r.last > first)
            .map(|r| if r.first > first { r.first.clone() } else { Integer::from(&first + &r.step) })
            .min();
        let step = second.map_or_else(|| Integer::from(1), |s| s - &first);
        Some(Self { first, last, step })
    }
}

type Table = BTreeMap<Word, Vec<Starts>>;

struct Finder<F> {
    words: Words,
    test: F,
    known: Word,
}

impl<F: FnMut(&[Value]) -> bool> Finder<F> {
    // Temporary query nodes never enter a certificate unless reachable
    // from its root. Original creation order is a topological ordering.
    fn live(&self, root: Word) -> BTreeSet<Word> {
        let mut todo = vec![root];
        let mut seen = BTreeSet::new();
        while let Some(w) = todo.pop() {
            if w != EMPTY && seen.insert(w) {
                if let Node::Join(a, b) = self.words.node(w) {
                    todo.extend([a, b]);
                }
            }
        }
        seen
    }

    fn export(&self, root: Word) -> Vec<Value> {
        let mut out = Vec::new();
        let mut ids = BTreeMap::new();
        for w in self.live(root) {
            let row = match self.words.node(w) {
                Node::Empty => unreachable!("empty definitions are removed"),
                Node::Letter(a) => json!(a),
                Node::Join(a, b) => json!([ids[&a], ids[&b]]),
            };
            ids.insert(w, out.len());
            out.push(row);
        }
        out
    }

    fn ask(&mut self, u: Word) -> bool {
        let w = self.words.join(self.known, u);
        let trial = self.export(w);
        (self.test)(&trial)
    }

    fn part(&mut self, w: Word, start: &Integer, len: &Integer) -> Word {
        let rest = self.words.split(w, start.clone()).1;
        self.words.split(rest, len.clone()).0
    }

    fn repeat_to(&mut self, mut block: Word, len: &Integer) -> Word {
        debug_assert_ne!(block, EMPTY);
        while self.words.size(block) < len {
            block = self.words.join(block, block);
        }
        self.words.split(block, len.clone()).0
    }

    // Compare with either the unknown continuation or a given word.
    fn common(&mut self, u: Word, other: Option<Word>, n: &Integer) -> Result<Integer, String> {
        let mut low = Integer::new();
        let mut high = n.clone();
        let mut k = high.clone();
        while low < high {
            let a = self.words.split(u, k.clone()).0;
            let same = if let Some(w) = other {
                let b = self.words.split(w, k.clone()).0;
                self.words.equal(a, b)?
            } else {
                self.ask(a)
            };
            if same {
                low = k;
            } else {
                high = k - 1u32;
            }
            k = (Integer::from(&low + &high) + 1u32) >> 1;
        }
        Ok(low)
    }

    // All starts in [lo, hi] share the character at hi because the
    // interval contains at most m positions. Every match is recorded at
    // a cut on the path to this character, or at the leaf for m=1.
    fn sources(&self, mut w: Word, lo: &Integer, hi: &Integer, table: &Table) -> Vec<Starts> {
        let mut offset = Integer::new();
        let mut result = Vec::new();
        loop {
            if let Some(runs) = table.get(&w) {
                result.extend(runs.iter().filter_map(|r| r.translated_clip(&offset, lo, hi)));
            }
            let Node::Join(a, b) = self.words.node(w) else { break };
            let boundary = Integer::from(&offset + self.words.size(a));
            if hi < &boundary {
                w = a;
            } else {
                w = b;
                offset = boundary;
            }
        }
        result
    }

    fn extend(&mut self, w: Word, r: Starts, len: &Integer) -> Result<Option<Starts>, String> {
        if r.first == r.last {
            let candidate = self.part(w, &r.first, len);
            return Ok(self.ask(candidate).then_some(r));
        }
        let block = self.part(w, &r.first, &r.step);
        let span = Integer::from(&r.last - &r.first) + len;
        let periodic = self.repeat_to(block, &span);
        let text = self.part(w, &r.first, &span);
        let known = self.common(periodic, Some(text), &span)?;
        let next = self.common(periodic, None, len)?;
        if next == *len {
            let stop = Integer::from(&r.first + &known) - len;
            return Ok(r.translated_clip(&Integer::new(), &r.first, &stop));
        }
        // A full match must have its first discrepancy at exactly
        // the same point in both words. At most one start can align it.
        let pos = Integer::from(&r.first + &known) - next;
        if r.contains(&pos) {
            let candidate = self.part(w, &pos, len);
            if self.ask(candidate) {
                return Ok(Some(Starts::one(pos)));
            }
        }
        Ok(None)
    }

    fn double(&mut self, live: &BTreeSet<Word>, previous: &Table, len: &Integer) -> Result<Table, String> {
        let m = Integer::from(len >> 1);
        let mut table = Table::new();
        for &w in live {
            let Node::Join(a, _) = self.words.node(w) else { continue };
            if self.words.size(w) < len {
                continue;
            }
            // Use the last letter of the left child as anchor.
            let cut = self.words.size(a);
            let mut first = Integer::from(cut - len).max(Integer::new());
            let last = (cut.clone() - 1u32).min(Integer::from(self.words.size(w) - len));
            while first <= last {
                let stop = (Integer::from(&first + &m) - 1u32).min(last.clone());
                let mut found = Vec::new();
                for r in self.sources(w, &first, &stop, previous) {
                    if let Some(run) = self.extend(w, r, len)? {
                        found.push(run);
                    }
                }
                if let Some(all) = Starts::union(&found) {
                    table.entry(w).or_default().push(all);
                }
                first = stop + 1u32;
            }
        }
        Ok(table)
    }

    fn piece(&mut self, letter: Word, remaining: &Integer) -> Result<Word, String> {
        let live = self.live(self.known);
        let mut previous = Table::new();
        if live.contains(&letter) {
            previous.insert(letter, vec![Starts::one(Integer::new())]);
        }
        let mut len = Integer::from(2);
        let mut best = letter;
        while !previous.is_empty() && len <= *remaining && &len <= self.words.size(self.known) {
            let table = self.double(&live, &previous, &len)?;
            let Some((&w, runs)) = table.first_key_value() else { break };
            best = self.part(w, &runs[0].first, &len);
            previous = table;
            len <<= 1;
        }
        // A periodic extension can only increase the copied length.
        let repeated = self.repeat_to(best, remaining);
        let actual = self.common(repeated, None, remaining)?;
        if actual < *self.words.size(best) {
            return Err("inconsistent prefix answers in stack search".into());
        }
        Ok(self.words.split(repeated, actual).0)
    }
}

/// A test accepts exactly the prefixes of a single (possibly shorter)
/// word of length at most n. The grammar uses numeric letters and pairs.
pub(super) fn find(
    alphabet: usize,
    n: &Integer,
    limit: usize,
    test: impl FnMut(&[Value]) -> bool,
) -> Result<(Vec<Value>, usize), String> {
    let mut f = Finder { words: Words::new(alphabet), test, known: EMPTY };
    let mut used = 0;
    while used < limit && f.words.size(f.known) < n {
        let Some(letter) = (1..=alphabet).find(|&letter| f.ask(letter)) else { break };
        let remaining = Integer::from(n - f.words.size(f.known));
        let piece = f.piece(letter, &remaining)?;
        f.known = f.words.join(f.known, piece);
        used += 1;
    }
    Ok((f.export(f.known), used))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn expanded(rows: &[Value]) -> Vec<usize> {
        let mut contents: Vec<Vec<usize>> = Vec::new();
        for row in rows {
            let w = if let Some(i) = row.as_u64() {
                vec![i as usize]
            } else {
                let i = row[0].as_u64().unwrap() as usize;
                let j = row[1].as_u64().unwrap() as usize;
                [contents[i].as_slice(), &contents[j]].concat()
            };
            contents.push(w);
        }
        contents.pop().unwrap_or_default()
    }

    fn pieces(text: &[usize]) -> Vec<usize> {
        let mut cuts = Vec::new();
        let mut i = 0;
        while i < text.len() {
            let mut size = 1;
            while i + 2 * size <= text.len() && text[..i].windows(2 * size).any(|w| w == &text[i..i + 2 * size]) {
                size *= 2;
            }
            i += size;
            while i < text.len() && text[i] == text[i - size] {
                i += 1;
            }
            cuts.push(i);
        }
        cuts
    }

    fn check(text: &[usize], n: usize, alphabet: usize) {
        let predicted = pieces(text);
        let (rows, used) = find(alphabet, &Integer::from(n), n, |rows| text.starts_with(&expanded(rows))).unwrap();
        assert_eq!(expanded(&rows), text);
        assert_eq!(used, predicted.len(), "{text:?}");
    }

    #[test]
    fn match_by_enumeration_at_all_binary_words_through_ten() {
        for n in 0..=10 {
            for value in 0..1usize << n {
                let bits: Vec<_> = (0..n).map(|i| (value >> i) & 1).collect();
                check(&bits, n + 2, 2);
            }
        }
    }

    #[test]
    fn all_doubling_tables_against_literal_positions() {
        for text in [
            (0..66).map(|i| i % 2).collect::<Vec<_>>(),
            (0..66).map(|i| usize::from(i == 48)).collect(),
            (0..66).map(|i| (i / 6 + i % 2) % 3).collect(),
            (0..66usize).map(|i| (i.count_ones() % 2) as usize).collect(),
        ] {
            for start in [0, 1, 3, 5, 9, 17, 26, 31] {
                let mut target = text.clone();
                target.extend(&text[start..]);
                let mut words = Words::new(3);
                let known = words.literal(&text);
                let mut f = Finder { words, known, test: |rows: &[Value]| target.starts_with(&expanded(rows)) };
                let live = f.live(known);
                let mut table = Table::from([(text[start] + 1, vec![Starts::one(Integer::new())])]);
                for n in [2, 4, 8, 16, 32, 64] {
                    table = f.double(&live, &table, &Integer::from(n)).unwrap();
                    for j in 0..=text.len() - n {
                        let r = Integer::from(j);
                        let hits = f.sources(known, &r, &r, &table);
                        let expected = text[start..].starts_with(&text[j..j + n]);
                        assert_eq!(!hits.is_empty(), expected, "offset {start} n={n} j={j} {text:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn shifted_overlaps_and_period_breaks() {
        let mut a = vec![0, 1];
        let mut b = vec![0];
        for _ in 0..8 {
            let c = [a.as_slice(), &b].concat();
            b = a;
            a = c;
        }
        check(&a, a.len(), 2);
        for i in [31, 32, 33, 39, 47, 48, 56, 64] {
            let mut shifted: Vec<_> = (0..96).map(|j| j % 3).collect();
            shifted[i] = 3;
            shifted.extend_from_within(5..70);
            check(&shifted, shifted.len(), 4);
        }
    }
}
