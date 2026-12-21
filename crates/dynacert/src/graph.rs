//! Tube graph of the G theory (THEORIE-G §5–6, contract §8, tests 7 to 13). Everything is exact (GMP rationals).
//!
//! - Gluing (test 7): g(Φ_v(1, z)) = Φ_w(0, A z) for every z, with A affine, computed then checked exactly.
//! - (J1) (test 9): exact extrema of A(z)_1 on the faces z_1 = ±1 of the cube (affine function: sums of |c_j|).
//! - (J2) (test 10): inclusion of {z ∈ cube : |A(z)_1| ≤ 1} in {|A(z)_j| ≤ 1}, by exact vertex enumeration.
//! - (Disj) (test 11): K_ε pairwise disjoint, by exact enumeration of the vertices of K_ε ∩ K_ε′ (empty ⇔ none).
//! - Symmetry (test 8): Dg · V = V∘g, exact polynomial identity; group (test 12): det ≠ 0 and finite closure;
//!   orientation (test 13): sign(det DA_ε) = sign(det Dg_ε).
//! Vertex enumeration costs C(number of constraints, m) m × m systems: intended for m ≤ 6 or so.
use crate::algebra::{self as al, P};
use crate::slice::{PolyT, Slice};
use rug::Rational;
use std::cmp::Ordering;
use std::collections::HashMap;

pub type Mat = Vec<Vec<Rational>>;
pub type VecQ = Vec<Rational>;

/// Strongly connected components (iterative Tarjan); sink components come first.
/// Returns the component ID of each vertex and the component sizes.
pub(crate) fn scc(succ: &[Vec<usize>]) -> (Vec<usize>, Vec<usize>) {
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

fn z() -> Rational {
    Rational::new()
}

fn ev(p: &PolyT, t: &Rational) -> Rational {
    p.iter().rev().fold(z(), |a, c| a * t + c)
}

/// End face of a slice: Φ(t_end, z) = point + matrix · z (n × m matrix = E(t) diag(a(t))).
pub fn end(tr: &Slice, t: &Rational) -> (VecQ, Mat) {
    let p = tr.gamma.iter().map(|g| ev(g, t)).collect();
    let m = tr.e.iter().map(|r| r.iter().zip(&tr.a).map(|(e, a)| ev(e, t) * ev(a, t)).collect()).collect();
    (p, m)
}

pub fn matmul(a: &Mat, b: &Mat) -> Mat {
    (0..a.len())
        .map(|i| {
            (0..b[0].len()).map(|j| (0..b.len()).fold(z(), |s, k| s + Rational::from(&a[i][k] * &b[k][j]))).collect()
        })
        .collect()
}

fn matvec(a: &Mat, v: &VecQ) -> VecQ {
    a.iter().map(|r| r.iter().zip(v).fold(z(), |s, (x, y)| s + Rational::from(x * y))).collect()
}

fn transpose(a: &Mat) -> Mat {
    (0..a[0].len()).map(|j| a.iter().map(|r| r[j].clone()).collect()).collect()
}

/// Solve A x = b (A square) exactly; None if A is singular.
pub fn solves(a: &Mat, b: &Mat) -> Option<Mat> {
    let n = a.len();
    let k = b[0].len();
    let mut m: Mat = a.iter().zip(b).map(|(r, s)| r.iter().chain(s.iter()).cloned().collect()).collect();
    for c in 0..n {
        let p = (c..n).find(|&r| m[r][c].cmp0() != Ordering::Equal)?;
        m.swap(c, p);
        let piv = m[c][c].clone();
        for x in m[c].iter_mut() {
            *x /= &piv;
        }
        let row = m[c].clone();
        for r in 0..n {
            if r != c && m[r][c].cmp0() != Ordering::Equal {
                let f = m[r][c].clone();
                for (x, y) in m[r].iter_mut().zip(&row) {
                    *x -= Rational::from(&f * y);
                }
            }
        }
    }
    Some(m.into_iter().map(|r| r[n..n + k].to_vec()).collect())
}

pub fn det(a: &Mat) -> Rational {
    let n = a.len();
    let mut m = a.clone();
    let mut d = Rational::from(1);
    for c in 0..n {
        let Some(p) = (c..n).find(|&r| m[r][c].cmp0() != Ordering::Equal) else { return z() };
        if p != c {
            m.swap(p, c);
            d = -d;
        }
        let piv = m[c][c].clone();
        d *= &piv;
        for r in c + 1..n {
            let f = Rational::from(&m[r][c] / &piv);
            for k in c..n {
                let t = Rational::from(&f * &m[c][k]);
                m[r][k] -= t;
            }
        }
    }
    d
}

/// Affine symmetry g(x) = M x + b.
#[derive(Clone, Debug, PartialEq)]
pub struct Affine {
    pub m: Mat,
    pub b: VecQ,
}

impl Affine {
    pub fn identity(n: usize) -> Self {
        Affine {
            m: (0..n).map(|i| (0..n).map(|j| Rational::from((i == j) as i32)).collect()).collect(),
            b: vec![z(); n],
        }
    }
    pub fn compound(&self, o: &Affine) -> Affine {
        // self ∘ o
        let b = matvec(&self.m, &o.b).into_iter().zip(&self.b).map(|(x, y)| x + y).collect();
        Affine { m: matmul(&self.m, &o.m), b }
    }
}

/// Change of coordinates A (z ↦ lin z + cst) such that g(p_v + M_v z) = p_w + M_w A(z) for every z.
/// None if the two faces are not in the same hyperplane (wrong gluing) or if M_w does not have rank m.
pub fn gluing(g: &Affine, (pv, mv): &(VecQ, Mat), (pw, mw): &(VecQ, Mat)) -> Option<(Mat, VecQ)> {
    let gmv = matmul(&g.m, mv);
    let d: VecQ = matvec(&g.m, pv).into_iter().zip(&g.b).zip(pw).map(|((x, y), w)| x + y - w).collect();
    let mwt = transpose(mw);
    let nm = matmul(&mwt, mw);
    let mut rhs = matmul(&mwt, &gmv);
    let dd = matvec(&mwt, &d);
    for (r, x) in rhs.iter_mut().zip(dd) {
        r.push(x);
    }
    let sol = solves(&nm, &rhs)?;
    let m = mv[0].len();
    let lin: Mat = sol.iter().map(|r| r[..m].to_vec()).collect();
    let cst: VecQ = sol.iter().map(|r| r[m].clone()).collect();
    // exact check (the columns must lie in the image of M_w)
    if matmul(mw, &lin) != gmv || matvec(mw, &cst) != d {
        return None;
    }
    Some((lin, cst))
}

/// (J1) with its orientation: Some(+1) if A(z)_1 ≤ −1 on {z_1 = −1} and ≥ 1 on {z_1 = 1} (direct), Some(−1) if
/// reversed, None if (J1) is false. The sign s_ε feeds the matrix M± (THEORIE-G §13).
pub fn j1_sign(lin: &Mat, cst: &VecQ) -> Option<i32> {
    let c1 = &lin[0][0];
    let remainder = lin[0][1..].iter().fold(z(), |s, c| s + c.clone().abs());
    let un = Rational::from(1);
    let max_minus = (cst[0].clone() - c1) + &remainder;
    let min_minus = (cst[0].clone() - c1) - &remainder;
    let max_plus = (cst[0].clone() + c1) + &remainder;
    let min_plus = (cst[0].clone() + c1) - &remainder;
    if max_minus <= -un.clone() && min_plus >= un {
        Some(1)
    } else if min_minus >= un && max_plus <= -un.clone() {
        Some(-1)
    } else {
        None
    }
}

/// (J1): true if A(z)_1 ≤ −1 on {z_1 = −1} and ≥ 1 on {z_1 = 1}, or the reverse.
pub fn j1(lin: &Mat, cst: &VecQ) -> bool {
    j1_sign(lin, cst).is_some()
}

/// Constraints a·z ≤ b.
type Constraints = Vec<(VecQ, Rational)>;

fn cube(m: usize) -> Constraints {
    let mut c = vec![];
    for j in 0..m {
        for s in [1i32, -1] {
            let mut a = vec![z(); m];
            a[j] = Rational::from(s);
            c.push((a, Rational::from(1)));
        }
    }
    c
}

/// |A(z)_i| ≤ 1 for the rows i in `rows`
fn in_cube(lin: &Mat, cst: &VecQ, rows: &[usize]) -> Constraints {
    let mut c = vec![];
    for &i in rows {
        for s in [1i32, -1] {
            let a: VecQ = lin[i].iter().map(|x| Rational::from(x * s)).collect();
            c.push((a, (1 - Rational::from(&cst[i] * s))));
        }
    }
    c
}

/// Exact vertices of the polytope {a·z ≤ b} (assumed bounded): enumeration of the m × m systems.
pub fn vertices(c: &Constraints, m: usize) -> Vec<VecQ> {
    let k = c.len();
    let mut out: Vec<VecQ> = vec![];
    let mut idx: Vec<usize> = (0..m).collect();
    if k < m {
        return out;
    }
    loop {
        let a: Mat = idx.iter().map(|&i| c[i].0.clone()).collect();
        let b: Mat = idx.iter().map(|&i| vec![c[i].1.clone()]).collect();
        if let Some(x) = solves(&a, &b) {
            let x: VecQ = x.into_iter().map(|r| r[0].clone()).collect();
            if c.iter().all(|(a, b)| a.iter().zip(&x).fold(z(), |s, (p, q)| s + Rational::from(p * q)) <= *b)
                && !out.contains(&x)
            {
                out.push(x);
            }
        }
        // next combination
        let mut i = m;
        loop {
            if i == 0 {
                return out;
            }
            i -= 1;
            if idx[i] < k - m + i {
                idx[i] += 1;
                for j in i + 1..m {
                    idx[j] = idx[j - 1] + 1;
                }
                break;
            }
        }
    }
}

/// (J2): on {z ∈ cube : |A(z)_1| ≤ 1}, |A(z)_j| ≤ 1 for j ≥ 2. The maximum of an affine form on a bounded polytope
/// is attained at a vertex; if the polytope is empty, (J2) holds.
pub fn j2(lin: &Mat, cst: &VecQ) -> bool {
    let m = lin.len();
    let mut c = cube(m);
    c.extend(in_cube(lin, cst, &[0]));
    let un = Rational::from(1);
    vertices(&c, m).iter().all(|x| {
        let ax = matvec(lin, x).into_iter().zip(cst).map(|(a, b)| a + b).collect::<VecQ>();
        ax[1..].iter().all(|v| v.clone().abs() <= un)
    })
}

/// (Disj): the compact sets K_ε = {z ∈ cube : A_ε(z) ∈ cube} are pairwise disjoint.
pub fn disjoint(a: &[(Mat, VecQ)]) -> bool {
    let m = a.first().map_or(0, |x| x.0.len());
    let all_axes: Vec<usize> = (0..m).collect();
    for i in 0..a.len() {
        for j in i + 1..a.len() {
            let mut c = cube(m);
            c.extend(in_cube(&a[i].0, &a[i].1, &all_axes));
            c.extend(in_cube(&a[j].0, &a[j].1, &all_axes));
            if !vertices(&c, m).is_empty() {
                return false;
            }
        }
    }
    true
}

/// Test 8: Dg · V = V∘g (exact polynomial identity), V given by components of monomials.
pub fn field_symmetry(g: &Affine, field: &[Vec<(Vec<usize>, Rational)>]) -> bool {
    let n = field.len();
    let x: Vec<P> = (0..n).map(|i| al::variable(n, i)).collect();
    let gx: Vec<P> = (0..n)
        .map(|i| {
            let mut s = al::constant(n, g.b[i].clone());
            for j in 0..n {
                s = al::sum_(&s, &al::scale(&x[j], &g.m[i][j]));
            }
            s
        })
        .collect();
    let mut c1 = HashMap::new();
    let mut c2 = HashMap::new();
    let v: Vec<P> = field.iter().map(|c| al::compound(c, &x, &mut c1)).collect();
    let vg: Vec<P> = field.iter().map(|c| al::compound(c, &gx, &mut c2)).collect();
    (0..n).all(|i| {
        let mut s = al::constant(n, z());
        for j in 0..n {
            s = al::sum_(&s, &al::scale(&v[j], &g.m[i][j]));
        }
        al::compact(&al::difference(&s, &vg[i])).c.iter().all(|c| c.cmp0() == Ordering::Equal)
    })
}

/// Test 12: det ≠ 0 for each generator and finite closure of the generated group (at most `limit` elements).
pub fn finite_group(gen: &[Affine], limit: usize) -> Option<usize> {
    if gen.iter().any(|g| det(&g.m).cmp0() == Ordering::Equal) {
        return None;
    }
    let n = gen.first().map_or(0, |g| g.b.len());
    let mut elts = vec![Affine::identity(n)];
    let mut i = 0;
    while i < elts.len() {
        for g in gen {
            let h = g.compound(&elts[i]);
            if !elts.contains(&h) {
                elts.push(h);
                if elts.len() > limit {
                    return None;
                }
            }
        }
        i += 1;
    }
    Some(elts.len())
}

/// Full tube graph: vertices = tubes (sequences of slices), edges (v, w, g).
pub struct Graph {
    pub vertices: Vec<Vec<Slice>>,
    pub edges: Vec<(usize, usize, Affine)>,
}

#[derive(Debug, Default)]
pub struct Report {
    /// (vertex, slice, test name, outcome) for the tests 1–4 and 6 that are not proved
    pub failing_slices: Vec<(usize, usize, String, String)>,
    pub slices_tested: usize,
    /// internal junction defects (vertex, k, reason)
    pub failing_junctions: Vec<(usize, usize, String)>,
    /// edge defects (index, reason)
    pub failing_edges: Vec<(usize, String)>,
    pub failing_disj: Vec<usize>,
    pub group_order: Option<usize>,
    pub adjacency: Vec<Vec<usize>>,
    /// M±: (M±)_{wv} = Σ_{ε : v → w} s_ε (checked edges only)
    pub signed: Vec<Vec<i64>>,
}

impl Report {
    pub fn ok(&self) -> bool {
        self.failing_slices.is_empty()
            && self.failing_junctions.is_empty()
            && self.failing_edges.is_empty()
            && self.failing_disj.is_empty()
            && self.group_order.is_some()
    }
}

fn junction(g: &Affine, output: &Slice, input: &Slice) -> Result<(Mat, VecQ, i32), String> {
    let (lin, cst) =
        gluing(g, &end(output, &Rational::from(1)), &end(input, &Rational::new())).ok_or("gluing (test 7)")?;
    let sign = j1_sign(&lin, &cst).ok_or("J1 (test 9)")?;
    if !j2(&lin, &cst) {
        return Err("J2 (test 10)".into());
    }
    let sg = det(&g.m).cmp0();
    if det(&lin).cmp0() != sg {
        return Err("orientation (test 13)".into());
    }
    Ok((lin, cst, sign))
}

/// Check the whole contract §8 (tests 1–4, 6, 7–13; not the integrals, test 5, nor the extensions 14–19).
pub fn verify_graph(gr: &Graph, depth: usize, exact_depth: usize) -> Report {
    use rayon::prelude::*;
    let mut r = Report::default();
    let all_of: Vec<(usize, usize, &Slice)> =
        gr.vertices.iter().enumerate().flat_map(|(v, ts)| ts.iter().enumerate().map(move |(k, t)| (v, k, t))).collect();
    r.slices_tested = all_of.len();
    let res: Vec<_> =
        all_of.par_iter().map(|(v, k, t)| (*v, *k, crate::slice::verify(t, depth, exact_depth))).collect();
    for (v, k, rs) in res {
        for x in rs {
            if x.outcome != crate::verdict::Issue::Proved {
                r.failing_slices.push((v, k, x.name, format!("{:?}", x.outcome)));
            }
        }
    }
    let n = gr.vertices.iter().flatten().next().map_or(0, |t| t.n);
    // internal sign of tube v: product of the signs of the internal junctions (a reversed internal junction, allowed by
    // test 9, reverses the orientation of z_1 along the tube). s_ε = s(A_ε) · ∏ s(internal junctions of the source tube)
    // (defect found on 2026-12-19: the internal sign used to be dropped).
    let mut internal_sign = vec![1i64; gr.vertices.len()];
    for (v, ts) in gr.vertices.iter().enumerate() {
        for k in 0..ts.len().saturating_sub(1) {
            match junction(&Affine::identity(n), &ts[k], &ts[k + 1]) {
                Ok((_, _, s)) => internal_sign[v] *= s as i64,
                Err(e) => r.failing_junctions.push((v, k, e)),
            }
        }
    }
    let mut per_vertex: Vec<Vec<(Mat, VecQ)>> = vec![vec![]; gr.vertices.len()];
    r.adjacency = vec![vec![0; gr.vertices.len()]; gr.vertices.len()];
    r.signed = vec![vec![0; gr.vertices.len()]; gr.vertices.len()];
    let field = &gr.vertices.iter().flatten().next().expect("empty graph").field;
    for (i, (v, w, g)) in gr.edges.iter().enumerate() {
        if !field_symmetry(g, field) {
            r.failing_edges.push((i, "g is not a symmetry of the field (test 8)".into()));
            continue;
        }
        match junction(g, gr.vertices[*v].last().unwrap(), &gr.vertices[*w][0]) {
            Ok((lin, cst, sign)) => {
                per_vertex[*v].push((lin, cst));
                r.adjacency[*v][*w] += 1;
                r.signed[*w][*v] += sign as i64 * internal_sign[*v];
            }
            Err(e) => r.failing_edges.push((i, e)),
        }
    }
    for (v, a) in per_vertex.iter().enumerate() {
        if !disjoint(a) {
            r.failing_disj.push(v);
        }
    }
    let gens: Vec<Affine> = gr.edges.iter().map(|e| e.2.clone()).collect();
    r.group_order = finite_group(&gens, 10_000);
    r
}

/// JSON report (dynacert-graph binary and Python module).
pub fn report_json(r: &Report) -> serde_json::Value {
    serde_json::json!({"ok": r.ok(), "slices_tested": r.slices_tested, "failing_slices": r.failing_slices,
        "failing_junctions": r.failing_junctions, "failing_edges": r.failing_edges, "failing_disj": r.failing_disj,
        "group_order": r.group_order, "adjacency": r.adjacency, "Mpm": r.signed,
        "analysis": crate::analysis::analyze(&r.adjacency, &r.signed, 8).json()})
}
