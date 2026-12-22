//! A finite family of normal directions modulo constants and positive
//! scale. Each side varies only the middle coordinate. Endpoints are shared.
use super::{dot, inner::Envelope, list, rational, Model, Row, Rules, ORDERS, Q};
use serde_json::{json, Value};

pub(super) struct Edge {
    pub left: usize,
    pub right: usize,
    pub a: Q,
    pub b: Q,
    pub floor: Q,
}

impl Edge {
    pub fn evaluate(&self, heights: &[Q]) -> Q {
        self.floor.clone() + self.a.clone() * &heights[self.left] + self.b.clone() * &heights[self.right]
    }
}

// One Bellman inequality: height[source] >= edge.evaluate(heights).
pub(super) struct Constraint {
    pub source: usize,
    pub edge: Edge,
}

pub(super) struct Grid {
    pub knots: Row,
}

pub(super) fn normal(side: usize, t: &Q) -> Row {
    let [_, mid, hi] = ORDERS[side];
    let mut v = vec![Q::new(); 3];
    v[mid] = t.clone();
    v[hi] = Q::from(1);
    v
}

impl Grid {
    pub fn read(v: &Value) -> Result<Self, String> {
        let knots = list(v, Rules::KNOTS)?.iter().map(rational).collect::<Result<Row, _>>()?;
        if knots.len() < 2 || knots[0] != 0 || *knots.last().unwrap() != 1 || knots.windows(2).any(|p| p[0] >= p[1]) {
            return Err("grid must increase strictly from zero to one".into());
        }
        Ok(Self { knots })
    }

    pub fn dim(&self) -> usize {
        6 * (self.knots.len() - 1)
    }
    pub fn id(&self, side: usize, k: usize) -> usize {
        let [lo, _, hi] = ORDERS[side];
        if k == 0 {
            hi
        } else if k + 1 == self.knots.len() {
            3 + lo
        } else {
            6 + side * (self.knots.len() - 2) + k - 1
        }
    }

    pub fn on_side(&self, side: usize, t: &Q) -> Edge {
        match self.knots.binary_search(t) {
            Ok(k) => {
                let id = self.id(side, k);
                Edge { left: id, right: id, a: Q::from(1), b: Q::new(), floor: Q::new() }
            }
            Err(k) => {
                let s = &self.knots[k - 1];
                let b = (t.clone() - s) / (self.knots[k].clone() - s);
                Edge { left: self.id(side, k - 1), right: self.id(side, k), a: Q::from(1) - &b, b, floor: Q::new() }
            }
        }
    }

    pub fn readout(&self, v: &Row) -> Edge {
        let mut order = [0usize, 1, 2];
        order.sort_by(|&i, &j| v[i].cmp(&v[j]));
        let [i, j, k] = order;
        let r = v[k].clone() - &v[i];
        if r == 0 {
            return Edge { left: 0, right: 0, a: Q::new(), b: Q::new(), floor: v[i].clone() };
        }
        let side = ORDERS.iter().position(|&s| s == order).unwrap();
        let mut edge = self.on_side(side, &((v[j].clone() - &v[i]) / &r));
        edge.a *= &r;
        edge.b *= r;
        edge.floor = v[i].clone();
        edge
    }

    pub fn directions(&self) -> Vec<Row> {
        let mut dirs = vec![Row::new(); self.dim()];
        for side in 0..6 {
            for (k, t) in self.knots.iter().enumerate() {
                dirs[self.id(side, k)] = normal(side, t)
            }
        }
        dirs
    }

    // Includes the prior as a zero-oscillation constraint at every node.
    pub fn inequalities(&self, m: &Model) -> Vec<Constraint> {
        let mut rows = Vec::new();
        for (i, v) in self.directions().iter().enumerate() {
            let init = Edge { left: 0, right: 0, a: Q::new(), b: Q::new(), floor: dot(&m.prior, v) };
            rows.push(Constraint { source: i, edge: init });
            for mat in &m.letters {
                let image = mat.iter().map(|p| dot(p, v)).collect();
                let edge = self.readout(&image);
                rows.push(Constraint { source: i, edge });
            }
        }
        rows
    }

    pub fn check(&self, m: &Model, heights: &Row) -> Result<(), String> {
        if heights.len() != self.dim() || heights.iter().any(|x| !(0..=1).contains(x)) {
            return Err("expected normalized heights".into());
        }
        // Check directly by applying each matrix to each readout, without
        // constructing or evaluating a floating-point constraint matrix.
        for (i, v) in self.directions().iter().enumerate() {
            if dot(&m.prior, v) > heights[i] {
                return Err(format!("prior violates direction {i}"));
            }
            for (j, mat) in m.letters.iter().enumerate() {
                let image = mat.iter().map(|p| dot(p, v)).collect();
                if self.readout(&image).evaluate(heights) > heights[i] {
                    return Err(format!("letter {j} violates direction {i}"));
                }
            }
        }
        Ok(())
    }

    pub fn gap(&self, lower: &[Envelope], h: &Row) -> (Q, Value) {
        let mut largest = Q::new();
        let mut witness = Value::Null;
        for (side, l) in lower.iter().enumerate() {
            for t in self.knots.iter().chain(l.knots()) {
                let upper = self.on_side(side, t).evaluate(h);
                let (i, value) = l.lower(t);
                let d = upper.clone() - &value;
                if witness.is_null() || d > largest {
                    largest = d;
                    witness = json!({"order":ORDERS[side],"middle":t.to_string(),"word_index":i,
                       "lower":value.to_string(),"upper":upper.to_string()});
                }
            }
        }
        (largest, witness)
    }
}
