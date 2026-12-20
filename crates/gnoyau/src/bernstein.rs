//! Tensor Bernstein coefficients of a polynomial on a box.
//!
//! Property used (convex hull): on the box, min p ≥ min of the Bernstein coefficients; the vertex coefficients
//! (k_i ∈ {0, d_i}) are exactly the values of p at the vertices.
use crate::arith::Num;
use crate::poly::{matrice_bernstein, substitue_affine, Boite, Poly};
use rug::Rational;
use std::collections::BTreeMap;

/// Polynomial ready to be tested on boxes: coefficients and Bernstein matrices converted once into `N`.
pub struct Prepare<N> {
    pub p: Poly<N>,
    mats: BTreeMap<usize, Vec<Vec<N>>>,
}

impl<N: Num> Prepare<N> {
    pub fn new(p: &Poly<Rational>) -> Self {
        let pn = Poly { deg: p.deg.clone(), c: p.c.iter().map(N::from_q).collect() };
        let mut mats = BTreeMap::new();
        for &d in &p.deg {
            mats.entry(d)
                .or_insert_with(|| matrice_bernstein(d).iter().map(|r| r.iter().map(N::from_q).collect()).collect());
        }
        Prepare { p: pn, mats }
    }

    /// Bernstein coefficients of p on box b (same storage as `Poly`).
    pub fn coefficients(&self, b: &Boite) -> Poly<N> {
        assert_eq!(b.len(), self.p.nvars(), "dimension de la boîte");
        let mut q = self.p.clone();
        for (axe, (lo, hi)) in b.iter().enumerate() {
            let lo_n = N::from_q(lo);
            let w_n = N::from_q(&Rational::from(hi - lo));
            q.par_axe(axe, &|a| substitue_affine(a, &lo_n, &w_n));
            let m = &self.mats[&q.deg[axe]];
            q.par_axe(axe, &|a| {
                (0..a.len())
                    .map(|k| {
                        let mut s = N::zero();
                        for j in 0..=k {
                            s = s.add(&m[k][j].mul(&a[j]));
                        }
                        s
                    })
                    .collect()
            });
        }
        q
    }
}

/// Indices (in `Poly::c`) of the vertex coefficients, with the matching vertex (0 = lo, 1 = hi per axis).
pub fn sommets(deg: &[usize]) -> Vec<(usize, Vec<bool>)> {
    let m = deg.len();
    (0..(1usize << m))
        .map(|mask| {
            let choix: Vec<bool> = (0..m).map(|i| mask >> (m - 1 - i) & 1 == 1).collect();
            let mut idx = 0;
            for i in 0..m {
                idx = idx * (deg[i] + 1) + if choix[i] { deg[i] } else { 0 };
            }
            (idx, choix)
        })
        .collect()
}

/// Exact minimum of the subdivided Bernstein bound of p on the 2D box b (theorem box, stage 0).
/// Rule: split into 4 while prof > 0 and the min of the coefficients is below the min of the corners
/// (otherwise the bound is already attained at a corner). The returned value is ≤ min p on b.
pub fn min_subdivise(p: &Prepare<Rational>, b: &Boite, prof: u32, coins: &[usize]) -> Rational {
    let c = p.coefficients(b);
    let mn = c.c.iter().min().unwrap().clone();
    let mc = coins.iter().map(|&i| &c.c[i]).min().unwrap().clone();
    if prof == 0 || mn >= mc || b.len() != 2 {
        return mn;
    }
    let (x0, x1) = (&b[0].0, &b[0].1);
    let (y0, y1) = (&b[1].0, &b[1].1);
    let mx = Rational::from(x0 + x1) / 2u32;
    let my = Rational::from(y0 + y1) / 2u32;
    let enfants = [
        vec![(x0.clone(), mx.clone()), (y0.clone(), my.clone())],
        vec![(mx.clone(), x1.clone()), (y0.clone(), my.clone())],
        vec![(x0.clone(), mx.clone()), (my.clone(), y1.clone())],
        vec![(mx.clone(), x1.clone()), (my.clone(), y1.clone())],
    ];
    enfants.iter().map(|e| min_subdivise(p, e, prof - 1, coins)).min().unwrap()
}

/// JSON input: {"polys": [{"deg": [D, D], "monomes": [[[i, j], "p/q"], …]}, …],
/// "cellules": [[["a", "b"], ["c", "d"]], …], "prof": 3, "paires": [[i_poly, i_cellule], …] (optional)}.
/// Without "paires": all pairs. Output: {"min": "p/q"} or {"min": null} if there is no pair.
pub fn min_json(v: &serde_json::Value) -> Result<serde_json::Value, String> {
    use rayon::prelude::*;
    let q = |s: &serde_json::Value| -> Result<Rational, String> {
        let s = s.as_str().ok_or("rationnel attendu en chaîne")?;
        Rational::parse(s).map(Rational::from).map_err(|e| format!("rationnel illisible {s} : {e}"))
    };
    let prof = v["prof"].as_u64().unwrap_or(3) as u32;
    let mut polys = Vec::new();
    for p in v["polys"].as_array().ok_or("polys manquant")? {
        let deg: Vec<usize> =
            p["deg"].as_array().ok_or("deg manquant")?.iter().map(|d| d.as_u64().unwrap_or(0) as usize).collect();
        let mut mon = Vec::new();
        for m in p["monomes"].as_array().ok_or("monomes manquant")? {
            let e: Vec<usize> =
                m[0].as_array().ok_or("exposants")?.iter().map(|k| k.as_u64().unwrap_or(0) as usize).collect();
            if e.len() != deg.len() || e.iter().zip(&deg).any(|(k, d)| k > d) {
                return Err("exposant hors du degré déclaré".into());
            }
            mon.push((e, q(&m[1])?));
        }
        polys.push(Prepare::<Rational>::new(&Poly::depuis_monomes(deg, &mon)));
    }
    let mut cellules: Vec<Boite> = Vec::new();
    for c in v["cellules"].as_array().ok_or("cellules manquant")? {
        let mut b = Vec::new();
        for iv in c.as_array().ok_or("cellule")? {
            b.push((q(&iv[0])?, q(&iv[1])?));
        }
        cellules.push(b);
    }
    let paires: Vec<(usize, usize)> = match v["paires"].as_array() {
        Some(a) => {
            a.iter().map(|x| (x[0].as_u64().unwrap_or(0) as usize, x[1].as_u64().unwrap_or(0) as usize)).collect()
        }
        None => (0..polys.len()).flat_map(|i| (0..cellules.len()).map(move |j| (i, j))).collect(),
    };
    for &(i, j) in &paires {
        if i >= polys.len() || j >= cellules.len() || cellules[j].len() != polys[i].p.nvars() {
            return Err("paire hors limites ou dimension".into());
        }
    }
    let m = paires
        .par_iter()
        .map(|&(i, j)| {
            let coins: Vec<usize> = sommets(&polys[i].p.deg).into_iter().map(|(k, _)| k).collect();
            min_subdivise(&polys[i], &cellules[j], prof, &coins)
        })
        .min();
    Ok(serde_json::json!({ "min": m.map(|r| r.to_string()) }))
}

/// Exact lower bound of p on a box of any dimension: min of the Bernstein coefficients, the box being
/// split (rule `verdict::coupe`) while `prof` > 0 and this min is below the min of the vertices (otherwise it is
/// attained). Generalises `min_subdivise` (2D); added on 2026-12-20 for gnoyau::echelle (relative certificates).
pub fn borne_inf(p: &Prepare<Rational>, b: &Boite, prof: usize) -> Rational {
    let c = p.coefficients(b);
    let mn = c.c.iter().min().unwrap().clone();
    let mc = sommets(&c.deg).into_iter().map(|(i, _)| c.c[i].clone()).min().unwrap();
    if prof == 0 || mn >= mc {
        return mn;
    }
    let (g, d) = crate::verdict::coupe(b, &p.p.deg);
    let (a, z) = rayon::join(|| borne_inf(p, &g, prof - 1), || borne_inf(p, &d, prof - 1));
    if a < z {
        a
    } else {
        z
    }
}
