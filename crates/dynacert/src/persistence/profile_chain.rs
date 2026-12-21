//! Ordered profiles observed in rounds. Each chosen group must agree
//! with a final point up to and including the group's coordinate.
//!
//! Rows are words or known prefixes of words, in arrival order. The
//! sharp guaranteed population is 1 + sum_i take[i] * product_{j<=i}
//! colors[j]. A query for an unknown digit includes the current history.
//! Replay is about the supplied words. When a caller generates digits
//! adaptively, the transcript does not constrain other histories.
use super::binary::{fields, label, tuple};
use rug::Integer;
use serde_json::{json, Value};
use std::collections::BTreeMap;

struct Level {
    colors: u64,
    take: u64,
}

struct Rules {
    levels: Vec<Level>,
    rows: Vec<Vec<u64>>,
    threshold: Integer,
}

fn index(x: &Value) -> Result<usize, String> {
    usize::try_from(label(x)?).map_err(|_| "point or level outside machine range".into())
}

impl Rules {
    fn standard(d: &Value) -> Result<Self, String> {
        fields(d, &["levels", "rows", "certificate"])?;
        let mut levels = Vec::new();
        for v in d["levels"].as_array().filter(|a| !a.is_empty()).ok_or("expected nonempty levels")? {
            let pair = tuple(v, 2)?;
            let colors = label(&pair[0])?;
            let take = label(&pair[1])?;
            if colors == 0 || take == 0 {
                return Err("positive palette size and group size required".into());
            }
            levels.push(Level { colors, take });
        }
        let mut threshold = Integer::new();
        for l in levels.iter().rev() {
            threshold += l.take;
            threshold *= l.colors;
        }
        threshold += 1;
        let mut rows = Vec::new();
        for v in d["rows"].as_array().ok_or("expected ordered color rows")? {
            let row = v.as_array().filter(|r| r.len() <= levels.len()).ok_or("invalid color prefix length")?;
            let mut out = Vec::with_capacity(row.len());
            for (r, t) in row.iter().zip(&levels) {
                let x = label(r)?;
                if x >= t.colors {
                    return Err("color outside the declared palette".into());
                }
                out.push(x);
            }
            rows.push(out);
        }
        Ok(Self { levels, rows, threshold })
    }

    // One comparison per point and per already requested digit.
    // No dependence on how the proposed chain was selected.
    fn check_groups(&self, v: &Value) -> Result<(), String> {
        fields(v, &["groups", "terminal"])?;
        let terminal = index(&v["terminal"])?;
        let last = self.rows.get(terminal).filter(|r| r.len() == self.levels.len()).ok_or("missing terminal digits")?;
        let mut prev = None;
        for (i, g) in tuple(&v["groups"], self.levels.len())?.iter().enumerate() {
            let group = g.as_array().filter(|a| a.len() as u64 == self.levels[i].take).ok_or("wrong group size")?;
            for p in group {
                let j = index(p)?;
                if j >= terminal || prev.is_some_and(|k| k >= j) {
                    return Err("expected strictly increasing points before the terminal".into());
                }
                if self.rows[j].get(..=i) != Some(&last[..=i]) {
                    return Err("missing or inconsistent digits for the selected point".into());
                }
                prev = Some(j);
            }
        }
        Ok(())
    }

    // A row charged at depth i rules out a strict descendant already
    // charged earlier, and each node takes at most its group size.
    // In a hypothetical chain, all points after group i would therefore
    // have to be charged strictly deeper than i. Applied to the last
    // group this gives an impossible depth for the terminal.
    fn check_cuts(&self, v: &Value) -> Result<(), String> {
        fields(v, &["cuts"])?;
        let mut nodes = BTreeMap::<&[u64], (u64, bool)>::new();
        for (row, t) in self.rows.iter().zip(tuple(&v["cuts"], self.rows.len())?) {
            let cut = index(t)?;
            let key = row.get(..=cut).ok_or("cut requires an observed prefix")?;
            for end in 1..=cut {
                nodes.entry(&row[..end]).or_default().1 = true;
            }
            let (used, descendant) = nodes.entry(key).or_default();
            if *descendant || *used == self.levels[cut].take {
                return Err("earlier descendant or exhausted prefix capacity".into());
            }
            *used += 1;
        }
        Ok(())
    }

    fn prove(&self, v: &Value) -> Result<Value, String> {
        let verdict = if v.get("terminal").is_some() {
            self.check_groups(v)?;
            "proved"
        } else {
            self.check_cuts(v)?;
            "false"
        };
        Ok(json!({"verdict":verdict,"threshold":self.threshold.to_string(),"certificate":v}))
    }

    fn find(&self) -> Result<Value, String> {
        // Sparse trie: the palette and the population threshold need
        // never be expanded, even when they exceed addressable memory.
        let mut child = BTreeMap::<(usize, u64), usize>::new();
        let mut groups = vec![Vec::<usize>::new()];
        let mut cuts = Vec::new();
        let mut path = Vec::new();
        for (j, row) in self.rows.iter().enumerate() {
            path.clear();
            let mut node = 0;
            for (i, level) in self.levels.iter().enumerate() {
                let Some(&digit) = row.get(i) else {
                    return Ok(json!({"verdict":"not concluded","threshold":self.threshold.to_string(),
                        "certificate":null,"next":{"point":j,"level":i,"groups":path.iter().map(|&u| &groups[u]).collect::<Vec<_>>()}}));
                };
                node = *child.entry((node, digit)).or_insert_with(|| {
                    groups.push(Vec::new());
                    groups.len() - 1
                });
                if (groups[node].len() as u64) < level.take {
                    groups[node].push(j);
                    cuts.push(i);
                    break;
                }
                path.push(node);
            }
            if path.len() == self.levels.len() {
                return self
                    .prove(&json!({"groups":path.iter().map(|&u| &groups[u]).collect::<Vec<_>>(),"terminal":j}));
            }
        }
        self.prove(&json!({"cuts":cuts}))
    }
}

/// Input: levels of [palette size, group size] and one observed word
/// prefix per point. All indices are zero-based. The threshold is a
/// decimal string. Supply a certificate to bypass search entirely.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let rules = Rules::standard(d)?;
    match d.get("certificate") {
        Some(c) => rules.prove(c),
        None => rules.find(),
    }
}
