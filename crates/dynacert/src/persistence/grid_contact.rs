//! Exact equality of observation laws on a product grid.
//!
//! The local terms on each coordinate line are independent uniform
//! coefficients, with degrees strictly less than the axis's local_terms.
//! A message is a polynomial with individual degrees below terms, evaluated
//! on the initial core box and zero outside it. All arithmetic is in F_p.
//!
//! Only the listed observations are expanded. Replay uses selected rows
//! and their linear combinations, then checks spanning and pivot identities
//! by multiplication, without repeating the elimination used in search.
use super::binary::{fields, label, tuple};
use crate::arith::fp61::{addm, mulm, powm, subm, Basis, P61};
use rug::{Integer, Rational};
use serde_json::{json, Value};
use std::collections::BTreeMap;

type Row = Vec<u64>;

struct Span {
    rows: Vec<Row>,
    pivots: Vec<usize>,
}

// Select independent input rows, then perform row operations on their
// augmentation by the identity. Its right block gives replay coefficients.
fn discover(width: usize, rows: impl Iterator<Item = Row>) -> (Value, Vec<Row>) {
    let mut basis = Basis::default();
    let mut indices = Vec::new();
    let mut selected = Vec::new();
    for (i, row) in rows.enumerate() {
        if basis.insert(row.clone()) {
            indices.push(i);
            selected.push(row);
        }
        if selected.len() == width {
            break;
        }
    }
    let count = selected.len();
    let mut augmented = Basis::default();
    for (i, mut row) in selected.into_iter().enumerate() {
        row.resize(width + count, 0);
        row[width + i] = 1;
        augmented.insert(row);
    }
    augmented.rows.sort_by_key(|(p, _)| *p);
    let transform: Vec<_> = augmented.rows.iter_mut().map(|(_, row)| row.split_off(width)).collect();
    let reduced = augmented.rows.into_iter().map(|(_, row)| row).collect();
    (json!({"indices":indices,"transform":transform}), reduced)
}

fn subtract(row: &mut Row, factor: u64, other: &Row) {
    if factor != 0 {
        for (x, y) in row.iter_mut().zip(other) {
            *x = subm(*x, mulm(factor, *y));
        }
    }
}

fn certify<I: Iterator<Item = Row>>(width: usize, generate: impl Fn() -> I, proof: &Value) -> Result<Span, String> {
    fields(proof, &["indices", "transform"])?;
    let indices = proof["indices"].as_array().ok_or("expected row indices")?;
    let rank = indices.len();
    if rank > width {
        return Err("too many pivots".into());
    }
    let mut selected = Vec::with_capacity(rank);
    let mut stream = generate().enumerate();
    for index in indices {
        let j = usize::try_from(label(index)?).map_err(|_| "invalid row index")?;
        let (_, row) = stream.find(|(i, _)| *i == j).ok_or("nonincreasing or missing generator index")?;
        selected.push(row);
    }
    let mut rows = Vec::with_capacity(rank);
    let mut pivots = Vec::with_capacity(rank);
    for weights in tuple(&proof["transform"], rank)? {
        let mut row = vec![0; width];
        for (w, other) in tuple(weights, rank)?.iter().zip(&selected) {
            let w = label(w)?;
            if w >= P61 {
                return Err("noncanonical field coefficient".into());
            }
            if w != 0 {
                for (x, y) in row.iter_mut().zip(other) {
                    *x = addm(*x, mulm(w, *y));
                }
            }
        }
        let p = row.iter().position(|&x| x != 0).ok_or("zero basis vector")?;
        if pivots.last().is_some_and(|&prev| p <= prev) {
            return Err("unordered pivots".into());
        }
        pivots.push(p);
        rows.push(row);
    }
    for (i, row) in rows.iter().enumerate() {
        if pivots.iter().enumerate().any(|(j, &p)| row[p] != u64::from(i == j)) {
            return Err("incorrect pivot matrix".into());
        }
    }
    if rank < width {
        for mut g in generate() {
            for (&p, row) in pivots.iter().zip(&rows) {
                let w = g[p];
                subtract(&mut g, w, row);
            }
            if g.iter().any(|&a| a != 0) {
                return Err("omitted independent generator".into());
            }
        }
    }
    Ok(Span { rows, pivots })
}

struct Axis {
    size: u64,
    local_terms: u64,
    core: u64,
    terms: u64,
}

impl Axis {
    fn read(value: &Value) -> Result<Self, String> {
        fields(value, &["size", "local_terms", "core", "terms"])?;
        let size = label(&value["size"])?;
        let local_terms = label(&value["local_terms"])?;
        let core = label(&value["core"])?;
        let terms = label(&value["terms"])?;
        if size > P61
            || local_terms == 0
            || local_terms >= size
            || core > size
            || terms == 0
            || terms > core
            || 2 * core + local_terms > size + 1
        {
            return Err("invalid axis or insufficient room for the distance bound".into());
        }
        Ok(Self { size, local_terms, core, terms })
    }
}

struct Grid {
    axes: Vec<Axis>,
    points: Vec<Row>,
}

fn array(v: &Value) -> Result<&[Value], String> {
    v.as_array().map(Vec::as_slice).ok_or_else(|| "expected a grid array".into())
}

impl Grid {
    fn read(d: &Value) -> Result<Self, String> {
        fields(d, &["axes", "points", "certificate"])?;
        let axes: Vec<_> = array(&d["axes"])?.iter().map(Axis::read).collect::<Result<_, _>>()?;
        if axes.is_empty() {
            return Err("expected at least one axis".into());
        }
        let mut points = Vec::new();
        for v in array(&d["points"])? {
            let mut point = Vec::new();
            for (p, axis) in tuple(v, axes.len())?.iter().zip(&axes) {
                let x = label(p)?;
                if x >= axis.size {
                    return Err("point outside grid".into());
                }
                point.push(x);
            }
            points.push(point);
        }
        Ok(Self { axes, points })
    }

    // One group per touched line. Higher powers add nothing once every
    // observed coordinate on that line can be interpolated.
    fn local(&self) -> impl Iterator<Item = Row> + '_ {
        self.axes.iter().enumerate().flat_map(move |(j, a)| {
            let mut lines: BTreeMap<Row, Vec<usize>> = BTreeMap::new();
            for (i, point) in self.points.iter().enumerate() {
                let mut key = point.clone();
                key[j] = 0;
                lines.entry(key).or_default().push(i);
            }
            lines.into_values().flat_map(move |line| {
                (0..a.local_terms.min(line.len() as u64)).map(move |power| {
                    let mut row = vec![0; self.points.len()];
                    for &i in &line {
                        row[i] = powm(self.points[i][j], power);
                    }
                    row
                })
            })
        })
    }

    fn core(&self) -> Row {
        self.points.iter().map(|p| u64::from(p.iter().zip(&self.axes).all(|(&x, a)| x < a.core))).collect()
    }

    // Multiply the current spanning rows by the powers of just one
    // coordinate, so even a very large product of degrees fits.
    fn extend<'a>(&'a self, rows: &'a [Row], j: usize) -> impl Iterator<Item = Row> + 'a {
        let count = self.axes[j].terms.min(self.points.len() as u64);
        rows.iter().flat_map(move |r| {
            (0..count).map(move |power| self.points.iter().zip(r).map(|(p, &x)| mulm(x, powm(p[j], power))).collect())
        })
    }

    fn search(&self) -> Value {
        let width = self.points.len();
        let (local, background) = discover(width, self.local());
        let mut rows = vec![self.core()];
        let mut products = Vec::new();
        for j in 0..self.axes.len() {
            let (proof, next) = discover(width, self.extend(&rows, j));
            rows = next;
            products.push(proof);
        }
        let (joint, _) = discover(width, background.iter().chain(&rows).cloned());
        json!({"local":local,"products":products,"joint":joint})
    }

    fn verify(&self, proof: &Value) -> Result<Value, String> {
        fields(proof, &["local", "products", "joint"])?;
        let width = self.points.len();
        let local = certify(width, || self.local(), &proof["local"])?;
        let mut rows = vec![self.core()];
        for (j, c) in tuple(&proof["products"], self.axes.len())?.iter().enumerate() {
            rows = certify(width, || self.extend(&rows, j), c)?.rows;
        }
        let joint = certify(width, || local.rows.iter().chain(&rows).cloned(), &proof["joint"])?;
        let mut prefix = Vec::new();
        let mut exposed = 0;
        let mut contrast = None;
        for i in 0..width {
            let base = local.pivots.binary_search(&i).is_ok();
            let both = joint.pivots.binary_search(&i).is_ok();
            if base && !both {
                return Err("inconsistent nested spans".into());
            }
            if both && !base {
                exposed += 1;
                if contrast.is_none() {
                    let mut linear = vec![0; width];
                    linear[i] = 1;
                    for (&p, row) in local.pivots.iter().zip(&local.rows) {
                        linear[p] = subm(0, row[i]);
                    }
                    contrast = Some(json!({"read_count":i+1,"weights":linear}));
                }
            }
            prefix.push(exposed);
        }
        let product = |f: fn(&Axis) -> u64| self.axes.iter().fold(Integer::from(1), |p, a| p * f(a));
        let cells = product(|a| a.size);
        let distance = product(|a| a.core - a.terms + 1);
        let first = product(|a| a.local_terms + 1);
        let full = product(|a| a.local_terms + a.terms);
        let symbols = product(|a| a.terms);
        if (exposed > 0 && first > width) || symbols < exposed {
            return Err("inconsistent observation bound".into());
        }
        let factor = Rational::from((cells.clone(), distance.clone()));
        let verdict = if exposed == 0 { "proved" } else { "false" };
        Ok(json!({"verdict":verdict,"field_order":P61,"cells":cells.to_string(),
            "message_symbols":symbols.to_string(),"minimum_distance":distance.to_string(),
            "repair_factor":factor.to_string(),"first_possible_read_count":first.to_string(),
            "sufficient_full_read_count":full.to_string(),"local_rank":local.rows.len(),
            "joint_rank":joint.rows.len(),"prefix_information":prefix,
            "contrast":contrast,"certificate":proof}))
    }
}

/// Prove or disprove identical joint observation laws for all messages at
/// the given points. A negative result separates some pair of messages.
/// Repetitions in the point list are permitted and add no information.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let grid = Grid::read(d)?;
    match d.get("certificate") {
        Some(cert) => grid.verify(cert),
        None => grid.verify(&grid.search()),
    }
}
