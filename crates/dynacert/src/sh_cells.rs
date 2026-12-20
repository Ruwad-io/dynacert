//! Cell cover of the maximal invariant set of a polynomial flow in R³ (THEORIE-SH §2 bis, Lemma SH-N).
//!
//! Cells are boxes of a uniform grid (origin `lo`, width `h`), kept unless a constraint g_m > 0 is proved on them
//! (U = {g_m ≤ 0 for all m}). Graph: edge i → j for touching cells, removed when an axis plane separates them and
//! o_k X_k < 0 is proved on the contact (o = offset from i to j, strict inequality, any separating axis). Loop at i,
//! removed when some X_k has a proved constant sign on C_i (exit certificate ℓ = ±x_k). N = cells reachable from a
//! cycle and reaching a cycle. Lemma SH-N: Inv(U) ⊂ ∪N. Refinement: the children of N are the cells of the next
//! level. All sign tests are interval Bernstein tests (they never validate wrongly).
use crate::algebra::{self as al, P};
use crate::arith::Iv;
use crate::bernstein::Prepare;
use crate::poly::BoxDomain;
use crate::verdict::{positive, Issue};
use rayon::prelude::*;
use rug::Rational;
use serde_json::{json, Value};
use std::collections::HashMap;

/// Fixed internal settings (REGLES-CODE §2); the report returns them.
#[derive(Clone, Debug)]
pub struct Rules {
    /// interval subdivision depth of each sign test
    pub depth: usize,
}

impl Rules {
    pub fn standard() -> Self {
        Rules { depth: 3 }
    }
}

pub type Mono3 = Vec<(Vec<usize>, Rational)>;
pub type Cell = [i64; 3];

/// Polynomial in 3 variables from a list of monomials.
pub fn poly3(mon: &[(Vec<usize>, Rational)]) -> P {
    let mut r = al::constant(3, Rational::new());
    for (e, c) in mon {
        let mut m = al::constant(3, c.clone());
        for (i, &k) in e.iter().enumerate() {
            for _ in 0..k {
                m = al::product_(&m, &al::variable(3, i));
            }
        }
        r = al::sum_(&r, &m);
    }
    al::compact(&r)
}

/// Uniform grid: cell c is ∏ [lo_k + h c_k, lo_k + h (c_k + 1)].
#[derive(Clone, Debug)]
pub struct Grid {
    pub lo: [Rational; 3],
    pub h: Rational,
}

impl Grid {
    pub fn cell_box(&self, c: &Cell) -> BoxDomain {
        (0..3)
            .map(|k| {
                let a = &self.lo[k] + Rational::from(&self.h * c[k]);
                let b = Rational::from(&a + &self.h);
                (a, b)
            })
            .collect()
    }
    /// Contact of cell c with its neighbour at offset o (a face, an edge or a vertex).
    fn contact(&self, c: &Cell, o: &[i64; 3]) -> BoxDomain {
        let b = self.cell_box(c);
        (0..3)
            .map(|k| match o[k] {
                0 => b[k].clone(),
                1 => (b[k].1.clone(), b[k].1.clone()),
                _ => (b[k].0.clone(), b[k].0.clone()),
            })
            .collect()
    }
}

/// The signed field components ±X_k, prepared once for interval Bernstein tests.
pub struct Tests {
    plus: Vec<Prepare<Iv>>,
    minus: Vec<Prepare<Iv>>,
    constraints: Vec<Prepare<Iv>>,
    depth: usize,
}

impl Tests {
    pub fn new(field: &[P], constraints: &[P], r: &Rules) -> Self {
        let neg = |p: &P| al::scale(p, &Rational::from(-1));
        Tests {
            plus: field.iter().map(Prepare::new).collect(),
            minus: field.iter().map(|p| Prepare::new(&neg(p))).collect(),
            constraints: constraints.iter().map(Prepare::new).collect(),
            depth: r.depth,
        }
    }
    fn pos(&self, p: &Prepare<Iv>, b: &BoxDomain) -> bool {
        positive(p, b, self.depth).outcome == Issue::Proved
    }
    /// Some constraint g_m > 0 on the whole cell: the cell is outside U.
    pub fn outside(&self, b: &BoxDomain) -> bool {
        self.constraints.iter().any(|g| self.pos(g, b))
    }
    /// Loop removed: some X_k of constant sign on the cell.
    pub fn exits(&self, b: &BoxDomain) -> bool {
        (0..3).any(|k| self.pos(&self.plus[k], b) || self.pos(&self.minus[k], b))
    }
    /// Edge c → c + o removed: an axis k with o_k ≠ 0 and o_k X_k < 0 on the contact.
    pub fn edge_removed(&self, contact: &BoxDomain, o: &[i64; 3]) -> bool {
        (0..3).any(|k| match o[k] {
            1 => self.pos(&self.minus[k], contact),
            -1 => self.pos(&self.plus[k], contact),
            _ => false,
        })
    }
}

fn offsets() -> Vec<[i64; 3]> {
    let mut v = vec![];
    for a in -1..=1 {
        for b in -1..=1 {
            for c in -1..=1 {
                if (a, b, c) != (0, 0, 0) {
                    v.push([a, b, c]);
                }
            }
        }
    }
    v
}

/// Graph on a list of cells: successor lists and loop flags.
/// Nodes 0..cells.len() are cells; a last extra node, if any, is the hub of failed enclosures.
pub struct CellGraph {
    pub cells: Vec<Cell>,
    pub succ: Vec<Vec<usize>>,
    pub has_loop: Vec<bool>,
}

pub fn build_graph(grid: &Grid, cells: Vec<Cell>, t: &Tests) -> CellGraph {
    let index: HashMap<Cell, usize> = cells.iter().enumerate().map(|(i, c)| (*c, i)).collect();
    let offs = offsets();
    let rows: Vec<(Vec<usize>, bool)> = cells
        .par_iter()
        .map(|c| {
            let b = grid.cell_box(c);
            let has_loop = !t.exits(&b);
            let mut s = vec![];
            for o in &offs {
                let d = [c[0] + o[0], c[1] + o[1], c[2] + o[2]];
                if let Some(&j) = index.get(&d) {
                    if !t.edge_removed(&grid.contact(c, o), o) {
                        s.push(j);
                    }
                }
            }
            (s, has_loop)
        })
        .collect();
    let (succ, has_loop) = rows.into_iter().unzip();
    CellGraph { cells, succ, has_loop }
}

/// Polynomial field with exact coefficients → interval field of `flow` (coefficients enclosed).
pub fn field_iv(field: &[P]) -> crate::flow::Field {
    use crate::arith::Num;
    let num = field
        .iter()
        .map(|p| crate::poly::Poly { deg: p.deg.clone(), c: p.c.iter().map(Iv::from_q).collect() })
        .collect();
    crate::flow::Field { n: field.len(), num, den: vec![None; field.len()] }
}

/// Field from JSON: three lists of [exponents, rational] monomials.
pub fn parse_field(v: &Value) -> Result<Vec<P>, String> {
    v.as_array().ok_or("field missing")?.iter().map(|c| monomials(c).map(|m| poly3(&m))).collect()
}

/// Floating-point inverse of a 3×3 matrix (adjugate); None if nearly singular. Only a preconditioner.
fn approx_inverse3(b: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let c = |i: usize, j: usize| {
        let (i1, i2, j1, j2) = ((i + 1) % 3, (i + 2) % 3, (j + 1) % 3, (j + 2) % 3);
        b[i1][j1] * b[i2][j2] - b[i1][j2] * b[i2][j1]
    };
    let det: f64 = (0..3).map(|j| b[0][j] * c(0, j)).sum();
    if !det.is_finite() || det.abs() < 1e-300 {
        return None;
    }
    Some((0..3).map(|i| (0..3).map(|j| c(j, i) / det).collect()).collect())
}

/// Time-τ graph (Lemma SH-N′): edge i → j when the validated enclosure of φ_τ(C_i) meets C_j (cells assigned by the
/// floor convention, ranges widened by 1e-9 of a cell). A cell whose enclosure fails gets an edge to every cell
/// (conservative) and is counted. Loop when the enclosure meets C_i itself.
pub fn build_graph_tau(grid: &Grid, cells: Vec<Cell>, field: &[P], tau: &Rational) -> (CellGraph, usize) {
    use crate::arith::Num;
    use crate::flow::{integrate_, Issue as FIssue, Set};
    let f = field_iv(field);
    let dur = Iv::from_q(tau);
    let index: HashMap<Cell, usize> = cells.iter().enumerate().map(|(i, c)| (*c, i)).collect();
    let g0: Vec<f64> = grid.lo.iter().map(|q| q.to_f64()).collect();
    let h = grid.h.to_f64();
    // enclosure of φ_τ(box) as a range of cell indices; one split into 8 if the whole box fails
    // image = hull ranges of cell indices, and the Lohner set (c, B⁻¹, r) to test each candidate cell
    type Sheet = (Vec<Iv>, Vec<Vec<Iv>>, Vec<Iv>);
    let range = |x0: Vec<Iv>| -> Option<(Vec<(i64, i64)>, Option<Sheet>)> {
        // Lohner set c + I·r (wrapping control of flow::lohner)
        let center: Vec<Iv> = x0.iter().map(|v| Iv { lo: 0.5 * (v.lo + v.hi), hi: 0.5 * (v.lo + v.hi) }).collect();
        let rad: Vec<Iv> = x0.iter().zip(&center).map(|(v, c)| v.sub(c)).collect();
        let eye: Vec<Vec<f64>> = (0..3).map(|i| (0..3).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect();
        match integrate_(&f, &Set::Doubleton { center, b: eye, r: rad }, &dur, false) {
            FIssue::Proved(e) => {
                let (u, sheet): (Vec<Iv>, Option<Sheet>) = match e.end_ {
                    Set::BoxDomain(u) => (u, None),
                    Set::Doubleton { center, b, r } => {
                        let u = (0..3)
                            .map(|k| {
                                (0..3).fold(center[k], |acc, j| acc.add(&Iv { lo: b[k][j], hi: b[k][j] }.mul(&r[j])))
                            })
                            .collect();
                        // M ≈ B⁻¹ in floating point; rigorous test with any M: M(p − c) ∈ M(C_j − c) ∩ (MB)r
                        let sheet = approx_inverse3(&b).map(|m| {
                            let mi: Vec<Vec<Iv>> =
                                m.iter().map(|row| row.iter().map(|&v| Iv { lo: v, hi: v }).collect()).collect();
                            let mbr: Vec<Iv> = (0..3)
                                .map(|k| {
                                    let row: Vec<Iv> = (0..3)
                                        .map(|j| {
                                            (0..3).fold(Iv { lo: 0.0, hi: 0.0 }, |acc, l| {
                                                acc.add(&mi[k][l].mul(&Iv { lo: b[l][j], hi: b[l][j] }))
                                            })
                                        })
                                        .collect();
                                    (0..3).fold(Iv { lo: 0.0, hi: 0.0 }, |acc, j| acc.add(&row[j].mul(&r[j])))
                                })
                                .collect();
                            (center, mi, mbr)
                        });
                        (u, sheet)
                    }
                };
                Some((
                    (0..3)
                        .map(|k| {
                            (
                                ((u[k].lo - g0[k]) / h - 1e-9).floor() as i64,
                                ((u[k].hi - g0[k]) / h + 1e-9).floor() as i64,
                            )
                        })
                        .collect(),
                    sheet,
                ))
            }
            FIssue::NotConcluded(_) => None,
        }
    };
    let rows: Vec<Option<Vec<usize>>> = cells
        .par_iter()
        .map(|c| {
            let b = grid.cell_box(c);
            let x0: Vec<Iv> = b.iter().map(|(a, z)| Iv { lo: Iv::from_q(a).lo, hi: Iv::from_q(z).hi }).collect();
            let ranges = match range(x0.clone()) {
                Some(r) => vec![r],
                None => {
                    let mut v = vec![];
                    for m in 0..8 {
                        let piece: Vec<Iv> = (0..3)
                            .map(|k| {
                                let mid = 0.5 * (x0[k].lo + x0[k].hi);
                                if (m >> k) & 1 == 0 {
                                    Iv { lo: x0[k].lo, hi: mid.next_up() }
                                } else {
                                    Iv { lo: mid.next_down(), hi: x0[k].hi }
                                }
                            })
                            .collect();
                        v.push(range(piece)?);
                    }
                    v
                }
            };
            let mut s = vec![];
            // C_j meets c + B·r ⇒ M(C_j − c) ∩ (MB)r ≠ ∅ (interval test, M ≈ B⁻¹)
            let meets = |cell: &Cell, sheet: &Option<Sheet>| -> bool {
                let Some((c, bi, r)) = sheet else { return true };
                let d: Vec<Iv> = (0..3)
                    .map(|k| {
                        let lo = g0[k] + h * cell[k] as f64;
                        let hi = g0[k] + h * (cell[k] + 1) as f64;
                        let w = 1e-12 * (1.0 + lo.abs().max(hi.abs()));
                        Iv { lo: lo - w, hi: hi + w }.sub(&c[k])
                    })
                    .collect();
                (0..3).all(|k| {
                    let y = (1..3).fold(bi[k][0].mul(&d[0]), |acc, j| acc.add(&bi[k][j].mul(&d[j])));
                    y.lo <= r[k].hi && r[k].lo <= y.hi
                })
            };
            for (r, sheet) in ranges {
                for i in r[0].0..=r[0].1 {
                    for j in r[1].0..=r[1].1 {
                        for k in r[2].0..=r[2].1 {
                            if let Some(&t) = index.get(&[i, j, k]) {
                                if meets(&[i, j, k], &sheet) {
                                    s.push(t);
                                }
                            }
                        }
                    }
                }
            }
            s.sort_unstable();
            s.dedup();
            Some(s)
        })
        .collect();
    // a failed cell points to a hub node (index n) that points to every cell: conservative, linear memory
    let n = cells.len();
    let mut failed = 0;
    let mut succ = vec![];
    let mut has_loop = vec![];
    for (i, row) in rows.into_iter().enumerate() {
        match row {
            Some(s) => {
                has_loop.push(s.contains(&i));
                succ.push(s.into_iter().filter(|&j| j != i).collect());
            }
            None => {
                failed += 1;
                has_loop.push(true);
                succ.push(vec![n]);
            }
        }
    }
    if failed > 0 {
        succ.push((0..n).collect());
        has_loop.push(false);
    }
    (CellGraph { cells, succ, has_loop }, failed)
}

/// Strongly connected components (iterative Tarjan); returns the component id of each node.
fn scc(succ: &[Vec<usize>]) -> (Vec<usize>, Vec<usize>) {
    let n = succ.len();
    let (mut index, mut low, mut comp) = (vec![usize::MAX; n], vec![0; n], vec![usize::MAX; n]);
    let (mut on, mut stack, mut sizes) = (vec![false; n], vec![], vec![]);
    let mut next = 0;
    for root in 0..n {
        if index[root] != usize::MAX {
            continue;
        }
        let mut work: Vec<(usize, usize)> = vec![(root, 0)];
        index[root] = next;
        low[root] = next;
        next += 1;
        stack.push(root);
        on[root] = true;
        while let Some(&(v, k)) = work.last() {
            if k < succ[v].len() {
                let w = succ[v][k];
                work.last_mut().unwrap().1 += 1;
                if index[w] == usize::MAX {
                    index[w] = next;
                    low[w] = next;
                    next += 1;
                    stack.push(w);
                    on[w] = true;
                    work.push((w, 0));
                } else if on[w] {
                    low[v] = low[v].min(index[w]);
                }
            } else {
                work.pop();
                if let Some(&(u, _)) = work.last() {
                    low[u] = low[u].min(low[v]);
                }
                if low[v] == index[v] {
                    let id = sizes.len();
                    let mut size = 0;
                    loop {
                        let w = stack.pop().unwrap();
                        on[w] = false;
                        comp[w] = id;
                        size += 1;
                        if w == v {
                            break;
                        }
                    }
                    sizes.push(size);
                }
            }
        }
    }
    (comp, sizes)
}

fn reach(starts: &[usize], adj: &[Vec<usize>]) -> Vec<bool> {
    let mut seen = vec![false; adj.len()];
    let mut queue: Vec<usize> = starts.to_vec();
    for &s in starts {
        seen[s] = true;
    }
    while let Some(v) = queue.pop() {
        for &w in &adj[v] {
            if !seen[w] {
                seen[w] = true;
                queue.push(w);
            }
        }
    }
    seen
}

/// Indices of the cells of N: reachable from a cycle and reaching a cycle (Lemma SH-N).
pub fn invariant_part(g: &CellGraph) -> Vec<usize> {
    let (comp, sizes) = scc(&g.succ);
    let on_cycle: Vec<usize> = (0..g.succ.len()).filter(|&i| sizes[comp[i]] > 1 || g.has_loop[i]).collect();
    let mut pred = vec![vec![]; g.succ.len()];
    for (i, s) in g.succ.iter().enumerate() {
        for &j in s {
            pred[j].push(i);
        }
    }
    let fwd = reach(&on_cycle, &g.succ);
    let bwd = reach(&on_cycle, &pred);
    (0..g.cells.len()).filter(|&i| fwd[i] && bwd[i]).collect()
}

/// {g ≤ 0} ⊂ interior of the box: some constraint is proved positive on every tile of side h of the six faces.
/// Needed so that U = box ∩ {g ≤ 0} equals {g ≤ 0} (the set that contains the attractor).
pub fn constraint_set_inside_box(t: &Tests, bbox: &BoxDomain, h: &Rational) -> bool {
    let tiles = |k: usize| -> Vec<(Rational, Rational)> {
        let n = Rational::from(&bbox[k].1 - &bbox[k].0) / h;
        let n = n.ceil().numer().to_i64().unwrap_or(0).max(1);
        (0..n)
            .map(|i| {
                let a = &bbox[k].0 + Rational::from(h * i);
                let b = (&bbox[k].0 + Rational::from(h * (i + 1))).min(bbox[k].1.clone());
                (a, b)
            })
            .collect()
    };
    let mut faces = vec![];
    for k in 0..3 {
        let (u, v) = ((k + 1) % 3, (k + 2) % 3);
        for side in [&bbox[k].0, &bbox[k].1] {
            for tu in tiles(u) {
                for tv in tiles(v) {
                    let mut b: BoxDomain = vec![(Rational::new(), Rational::new()); 3];
                    b[k] = (side.clone(), side.clone());
                    b[u] = tu.clone();
                    b[v] = tv;
                    faces.push(b);
                }
            }
        }
    }
    faces.par_iter().all(|b| t.outside(b))
}

/// Initial cells of a box (multiple of h), minus the cells proved outside U.
pub fn initial_cells(grid: &Grid, bbox: &BoxDomain, t: &Tests) -> Vec<Cell> {
    let n: Vec<(i64, i64)> = (0..3)
        .map(|k| {
            let a = Rational::from(&bbox[k].0 - &grid.lo[k]) / &grid.h;
            let b = Rational::from(&bbox[k].1 - &grid.lo[k]) / &grid.h;
            (a.floor().numer().to_i64().unwrap(), b.ceil().numer().to_i64().unwrap())
        })
        .collect();
    let mut all = vec![];
    for i in n[0].0..n[0].1 {
        for j in n[1].0..n[1].1 {
            for k in n[2].0..n[2].1 {
                all.push([i, j, k]);
            }
        }
    }
    all.into_par_iter().filter(|c| !t.outside(&grid.cell_box(c))).collect()
}

fn children(cells: &[Cell]) -> Vec<Cell> {
    let mut v = Vec::with_capacity(cells.len() * 8);
    for c in cells {
        for a in 0..2 {
            for b in 0..2 {
                for d in 0..2 {
                    v.push([2 * c[0] + a, 2 * c[1] + b, 2 * c[2] + d]);
                }
            }
        }
    }
    v
}

/// Levels of refinement; returns the grid and N at the last level, and per-level counts.
pub fn cover(
    field: &[P],
    constraints: &[P],
    bbox: &BoxDomain,
    h0: &Rational,
    levels: usize,
    tau: Option<&Rational>,
    r: &Rules,
) -> (Grid, Vec<Cell>, Vec<Value>) {
    let t = Tests::new(field, constraints, r);
    let mut grid = Grid { lo: [bbox[0].0.clone(), bbox[1].0.clone(), bbox[2].0.clone()], h: h0.clone() };
    let mut cells = initial_cells(&grid, bbox, &t);
    let mut log = vec![];
    for level in 0..=levels {
        if level > 0 {
            grid.h = Rational::from(&grid.h / 2u32);
            cells = children(&cells).into_par_iter().filter(|c| !t.outside(&grid.cell_box(c))).collect();
        }
        let t0 = std::time::Instant::now();
        let candidates = cells.len();
        let (g, failed) = match tau {
            Some(tau) => build_graph_tau(&grid, cells, field, tau),
            None => (build_graph(&grid, cells, &t), 0),
        };
        let keep = invariant_part(&g);
        let (comp, sizes) = scc(&g.succ);
        let largest = sizes.iter().max().copied().unwrap_or(0);
        let mut indeg = vec![0usize; g.succ.len()];
        g.succ.iter().flatten().for_each(|&j| indeg[j] += 1);
        let sources = indeg.iter().filter(|&&d| d == 0).count();
        let edges: usize = g.succ.iter().map(|v| v.len()).sum();
        let _ = comp;
        let loops = keep.iter().filter(|&&i| g.has_loop[i]).count();
        cells = keep.iter().map(|&i| g.cells[i]).collect();
        log.push(json!({"level": level, "h": grid.h.to_string(), "candidates": candidates, "kept": cells.len(),
                        "kept_with_loop": loops, "failed_enclosures": failed,
                        "largest_scc": largest, "sources": sources, "edges": edges, "seconds": t0.elapsed().as_secs_f64()}));
    }
    (grid, cells, log)
}

/// Lemma SH-A: if Ẇ < 0 on every cell of U (cells not proved outside U) that is not proved inside {W < m}, then
/// Inv(U) ⊂ {W < m}. Returns (cells tested, cells where Ẇ < 0 was not proved).
pub fn absorbing(
    field: &[P],
    constraints: &[P],
    w: &P,
    m: &Rational,
    bbox: &BoxDomain,
    h: &Rational,
    r: &Rules,
) -> (usize, usize) {
    let t = Tests::new(field, constraints, r);
    let grid = Grid { lo: [bbox[0].0.clone(), bbox[1].0.clone(), bbox[2].0.clone()], h: h.clone() };
    let cells = initial_cells(&grid, bbox, &t);
    let inside = Prepare::<Iv>::new(&al::difference(&al::constant(3, m.clone()), w));
    let wdot = (0..3).fold(al::constant(3, Rational::new()), |acc, k| {
        al::sum_(&acc, &al::product_(&al::derivative(w, k), &field[k]))
    });
    let minus_wdot = Prepare::<Iv>::new(&al::scale(&wdot, &Rational::from(-1)));
    let tested: Vec<bool> = cells
        .par_iter()
        .filter_map(|c| {
            let b = grid.cell_box(c);
            if t.pos(&inside, &b) {
                None
            } else {
                Some(t.pos(&minus_wdot, &b))
            }
        })
        .collect();
    (tested.len(), tested.iter().filter(|&&ok| !ok).count())
}

fn rational(v: &Value) -> Result<Rational, String> {
    match v {
        Value::String(s) => s.parse::<Rational>().map_err(|_| format!("unreadable rational: {s}")),
        Value::Number(n) => n.as_f64().and_then(Rational::from_f64).ok_or_else(|| format!("unreadable number: {n}")),
        _ => Err("number or rational string expected".into()),
    }
}

fn monomials(v: &Value) -> Result<Mono3, String> {
    v.as_array()
        .ok_or("monomial list expected")?
        .iter()
        .map(|t| {
            let e: Vec<usize> = t[0]
                .as_array()
                .ok_or("exponents expected")?
                .iter()
                .map(|x| x.as_u64().map(|y| y as usize).ok_or("exponent"))
                .collect::<Result<_, _>>()?;
            if e.len() != 3 {
                return Err("three exponents expected".to_string());
            }
            Ok((e, rational(&t[1])?))
        })
        .collect()
}

/// JSON entry: {"field": [monomials ×3], "constraints": [monomials, …] (U = {g ≤ 0}), "box": [[lo, hi] ×3],
/// "h0": "q", "levels": n}. Returns per-level counts and the cells of N at the last level.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let r = Rules::standard();
    let field: Vec<P> = d["field"]
        .as_array()
        .ok_or("field missing")?
        .iter()
        .map(|c| monomials(c).map(|m| poly3(&m)))
        .collect::<Result<_, _>>()?;
    if field.len() != 3 {
        return Err("three components expected".into());
    }
    let constraints: Vec<P> = d["constraints"]
        .as_array()
        .map(|a| a.iter().map(|c| monomials(c).map(|m| poly3(&m))).collect::<Result<Vec<_>, _>>())
        .unwrap_or(Ok(vec![]))?;
    let bbox: BoxDomain = d["box"]
        .as_array()
        .ok_or("box missing")?
        .iter()
        .map(|iv| Ok((rational(&iv[0])?, rational(&iv[1])?)))
        .collect::<Result<_, String>>()?;
    if bbox.len() != 3 || bbox.iter().any(|(a, b)| a >= b) {
        return Err("box of dimension 3 with lo < hi expected".into());
    }
    let h0 = rational(&d["h0"])?;
    if h0 <= 0 {
        return Err("h0 must be positive".into());
    }
    if !constraints.is_empty() && !constraint_set_inside_box(&Tests::new(&field, &constraints, &r), &bbox, &h0) {
        return Err("the constraint set {g ≤ 0} is not proved inside the box".into());
    }
    if let Some(a) = d.get("absorbing") {
        // {"w": monomials, "m": q, "h": q}: check Lemma SH-A, then add W − m ≤ 0 to the constraints if it holds
        let w = poly3(&monomials(&a["w"])?);
        let m = rational(&a["m"])?;
        let ha = rational(&a["h"])?;
        let (n, bad) = absorbing(&field, &constraints, &w, &m, &bbox, &ha, &r);
        if bad > 0 {
            return Ok(json!({"absorbing": {"cells": n, "not_proved": bad}, "verdict": "absorbing set not proved"}));
        }
        let mut constraints = constraints;
        constraints.push(al::difference(&w, &al::constant(3, m)));
        let levels = d["levels"].as_u64().unwrap_or(0) as usize;
        let tau = match d.get("tau") {
            Some(v) if !v.is_null() => Some(rational(v)?),
            _ => None,
        };
        let (grid, cells, log) = cover(&field, &constraints, &bbox, &h0, levels, tau.as_ref(), &r);
        return Ok(json!({"absorbing": {"cells": n, "not_proved": 0}, "levels": log,
                         "grid": {"lo": grid.lo.iter().map(|q| q.to_string()).collect::<Vec<_>>(), "h": grid.h.to_string()},
                         "cells": cells, "rules": {"depth": r.depth}}));
    }
    let levels = d["levels"].as_u64().unwrap_or(0) as usize;
    let tau = match d.get("tau") {
        Some(v) if !v.is_null() => Some(rational(v)?),
        _ => None,
    };
    let (grid, cells, log) = cover(&field, &constraints, &bbox, &h0, levels, tau.as_ref(), &r);
    Ok(
        json!({"levels": log, "grid": {"lo": grid.lo.iter().map(|q| q.to_string()).collect::<Vec<_>>(), "h": grid.h.to_string()},
              "cells": cells, "rules": {"depth": r.depth}}),
    )
}
