//! An inner hull made only of replayable words. Propagating the vertices
//! suffices, because every letter acts linearly on distributions.
use super::{dot, index, list, Matrix, Model, Row, Rules, ORDERS, Q};
use serde_json::Value;

#[derive(Clone, PartialEq, Eq)]
pub(super) struct Point {
    pub law: Row,
    pub word: Vec<usize>,
}
impl Point {
    fn start(m: &Model) -> Self {
        Self { law: m.prior.clone(), word: Vec::new() }
    }
    fn next(&self, m: &Matrix, i: usize) -> Self {
        let mut law = vec![Q::new(); 3];
        for (x, r) in self.law.iter().zip(m) {
            for (p, w) in law.iter_mut().zip(r) {
                *p += x.clone() * w;
            }
        }
        let mut word = self.word.clone();
        word.push(i);
        Self { law, word }
    }
    fn turn(a: &Self, b: &Self, c: &Self) -> Q {
        let x = |p: &Self| p.law[0].clone() - &a.law[0];
        let y = |p: &Self| p.law[1].clone() - &a.law[1];
        x(b) * y(c) - x(c) * y(b)
    }
}

// Andrew's monotone chain on the first two coordinates. The last is
// determined by mass conservation. Duplicates keep their shortest word.
fn vertices(mut points: Vec<Point>) -> Vec<Point> {
    points.sort_by(|a, b| {
        a.law.cmp(&b.law).then_with(|| a.word.len().cmp(&b.word.len())).then_with(|| a.word.cmp(&b.word))
    });
    points.dedup_by(|a, b| a.law == b.law);
    if points.len() < 3 {
        return points;
    }
    let mut ids = Vec::new();
    for reverse in [false, true] {
        let start = ids.len();
        for j in 0..points.len() {
            let i = if reverse { points.len() - 1 - j } else { j };
            while ids.len() >= start + 2
                && Point::turn(&points[ids[ids.len() - 2]], &points[ids[ids.len() - 1]], &points[i]) <= 0
            {
                ids.pop();
            }
            ids.push(i)
        }
        ids.pop();
    }
    ids.into_iter().map(|j| points[j].clone()).collect()
}

pub(super) fn replay(m: &Model, v: &Value) -> Result<Vec<Point>, String> {
    let mut points = Vec::new();
    for w in list(v, Rules::WORDS)? {
        let mut p = Point::start(m);
        for letter in list(w, Rules::DEPTH)? {
            let i = index(letter, m.letters.len())?;
            p = p.next(&m.letters[i], i);
        }
        points.push(p)
    }
    if points.is_empty() {
        return Err("at least one lower word required".into());
    }
    Ok(points)
}

pub(super) fn explore(m: &Model) -> (Vec<Point>, usize) {
    let mut cloud = vec![Point::start(m)];
    let mut visits = 0;
    for _ in 0..Rules::DEPTH {
        let mut next = cloud.clone();
        if visits + cloud.len() * m.letters.len() > Rules::FORWARD {
            break;
        }
        for p in &cloud {
            for (i, letter) in m.letters.iter().enumerate() {
                next.push(p.next(letter, i));
                visits += 1;
            }
        }
        let new = vertices(next);
        if new.len() > Rules::WORDS || new == cloud {
            break;
        }
        cloud = new;
    }
    (cloud, visits)
}

#[derive(Clone)]
struct Segment {
    start: Q,
    index: usize,
    base: Q,
    slope: Q,
}

pub(super) struct Envelope {
    pieces: Vec<Segment>,
}

impl Envelope {
    pub fn from(points: &[Point], side: usize) -> Self {
        let [_, mid, hi] = ORDERS[side];
        let mut lines = points
            .iter()
            .enumerate()
            .map(|(index, p)| Segment { start: Q::new(), index, base: p.law[hi].clone(), slope: p.law[mid].clone() })
            .collect::<Vec<_>>();
        lines.sort_by(|a, b| a.slope.cmp(&b.slope).then(b.base.cmp(&a.base)));
        lines.dedup_by(|a, b| a.slope == b.slope);
        let mut pieces: Vec<Segment> = Vec::new();
        for mut line in lines {
            while let Some(last) = pieces.last() {
                let at = (last.base.clone() - &line.base) / (line.slope.clone() - &last.slope);
                if at > last.start {
                    line.start = at;
                    break;
                }
                pieces.pop();
            }
            // Keep even the start beyond one until all later slopes have
            // been considered. A line with a larger slope can replace it.
            pieces.push(line);
        }
        pieces.retain(|p| p.start <= 1);
        Self { pieces }
    }
    pub fn knots(&self) -> impl Iterator<Item = &Q> {
        self.pieces.iter().skip(1).map(|p| &p.start)
    }
    pub fn lower(&self, t: &Q) -> (usize, Q) {
        let at = self.pieces.partition_point(|p| p.start <= *t) - 1;
        let s = &self.pieces[at];
        (s.index, s.base.clone() + t.clone() * &s.slope)
    }
}

pub(super) fn best(points: &[Point], f: &Row) -> (usize, Q) {
    points.iter().enumerate().map(|(i, p)| (i, dot(&p.law, f))).max_by(|a, b| a.1.cmp(&b.1)).unwrap()
}
