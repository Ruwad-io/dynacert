//! Cone criterion (converse KAM) for twist maps of the cylinder of the form
//!   F(x, y) = (x + y', y'),  y' = y + g(x),  g(x) = (1/2π) Σ_{m ≥ 1} (a_m cos 2πmx + b_m sin 2πmx),
//! a_m, b_m rational. Statement and proof: THEORIE-CONSERVATIF §5 (proposition C-K).
//! The judge certifies that no rotational invariant circle crosses the segment {x0} × [y_lo, y_hi].
//!
//! Method (§5 and §7.1 of the source): dyadic subdivision of the segment; for each box, enclosures of the forward
//! and backward orbits in centred form (mean value, intersected with the naive enclosure); propagation of a lower bound λ of
//! the forward slope and an upper bound μ of the backward slope (one-sided bounds: m⁻¹ is increasing); success if
//! λ > μ or if a constraint becomes empty. A floating-point proposer (outside the proof) picks the depth.
//! Arithmetic: f64 intervals with directed rounding (one ulp per operation); sin and cos by interval Taylor at the
//! midpoint, bounded remainder, then second-order widening. A box finer than `Regles::larg_min` that fails is
//! returned as "hard": doubles no longer have enough digits; it needs an MPFR-precision judge
//! (an external `cones_mp` binary, until multiple precision lands in gnoyau).
//!
//! Created on 2026-12-20; same algorithm as the earlier `cones_rs` (compared in
//! tests/cones_torsion.rs: same verdicts on the standard map at k = 6/5, 11/10, 21/20, 1).
use rayon::prelude::*;
use serde_json::{json, Value};

/// Fixed rules of the module (zero-settings rule).
pub struct Regles {
    /// width below which a failing box is declared hard (doubles insufficient): 2^−30, chosen on
    /// the standard map at k = 63/64 (depth ≈ 44 near y ≈ 0.4055).
    pub larg_min: f64,
    /// depths tried around the floating-point proposal n0: [n0 − 1, n0 + margin]
    pub marge: usize,
    /// number of starting pieces (power of 2)
    pub morceaux: usize,
}
impl Regles {
    pub fn defaut() -> Regles {
        Regles { larg_min: 2f64.powi(-30), marge: 4, morceaux: 256 }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct I {
    pub lo: f64,
    pub hi: f64,
}
fn iv(lo: f64, hi: f64) -> I {
    assert!(lo.is_finite() && hi.is_finite() && lo <= hi, "intervalle non fini");
    I { lo, hi }
}
fn pt(a: f64) -> I {
    iv(a, a)
}
impl I {
    fn add(self, o: I) -> I {
        iv((self.lo + o.lo).next_down(), (self.hi + o.hi).next_up())
    }
    fn sub(self, o: I) -> I {
        iv((self.lo - o.hi).next_down(), (self.hi - o.lo).next_up())
    }
    fn mul(self, o: I) -> I {
        let p = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi];
        iv(
            p.iter().cloned().fold(f64::INFINITY, f64::min).next_down(),
            p.iter().cloned().fold(f64::NEG_INFINITY, f64::max).next_up(),
        )
    }
    fn div(self, o: I) -> I {
        assert!(o.lo > 0.0 || o.hi < 0.0, "division par un intervalle qui contient 0");
        let p = [self.lo / o.lo, self.lo / o.hi, self.hi / o.lo, self.hi / o.hi];
        iv(
            p.iter().cloned().fold(f64::INFINITY, f64::min).next_down(),
            p.iter().cloned().fold(f64::NEG_INFINITY, f64::max).next_up(),
        )
    }
    fn neg(self) -> I {
        iv(-self.hi, -self.lo)
    }
    fn mid(self) -> f64 {
        0.5 * self.lo + 0.5 * self.hi
    }
    fn absmax(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    fn inter(self, o: I) -> I {
        iv(self.lo.max(o.lo), self.hi.min(o.hi))
    }
}
fn pi() -> I {
    let p = std::f64::consts::PI;
    iv(p.next_down(), p.next_up())
}
/// rational p/q, enclosed
fn rat(p: i64, q: i64) -> I {
    pt(p as f64).div(pt(q as f64))
}

/// cos θ, sin θ for small θ, |θ| ≤ 3.2: Taylor at degrees 30 and 31, remainder < 1e−18.
fn cos_sin_point(t: I) -> (I, I) {
    assert!(t.absmax() <= 3.2);
    let t2 = t.mul(t);
    let (mut c, mut term) = (pt(1.0), pt(1.0));
    for j in 1..=15 {
        term = term.mul(t2).div(pt(((2 * j - 1) * (2 * j)) as f64)).neg();
        c = c.add(term);
    }
    let (mut s, mut term) = (t, t);
    for j in 1..=15 {
        term = term.mul(t2).div(pt(((2 * j) * (2 * j + 1)) as f64)).neg();
        s = s.add(term);
    }
    let r = iv(-1e-18, 1e-18);
    (c.add(r), s.add(r))
}
/// (cos 2πX, sin 2πX): reduction X − n, midpoint θm, |cos θ − cos θm| ≤ |sin θm| ρ + ρ²/2 (same for sin).
fn cs2pi(x: I) -> (I, I) {
    let n = x.mid().round();
    let th = pt(2.0).mul(pi()).mul(x.sub(pt(n)));
    let m = th.mid();
    let rho = ((th.hi - m).max(m - th.lo)).next_up();
    let (c, s) = cos_sin_point(pt(m));
    let r2 = pt(rho).mul(pt(rho)).div(pt(2.0));
    let ec = pt(s.absmax()).mul(pt(rho)).add(r2).hi;
    let es = pt(c.absmax()).mul(pt(rho)).add(r2).hi;
    let un = iv(-1.0, 1.0);
    (c.add(iv(-ec, ec)).inter(un), s.add(iv(-es, es)).inter(un))
}

/// g(x) = (1/2π) Σ (a_m cos 2πmx + b_m sin 2πmx) and g'(x) = Σ m (−a_m sin 2πmx + b_m cos 2πmx).
#[derive(Clone)]
pub struct Torsion {
    pub a: Vec<(i64, i64)>,
    pub b: Vec<(i64, i64)>,
}
impl Torsion {
    fn g_gp(&self, x: I) -> (I, I) {
        let (mut g, mut gp) = (pt(0.0), pt(0.0));
        for m in 1..=self.a.len().max(self.b.len()) {
            let (c, s) = cs2pi(pt(m as f64).mul(x));
            let am = self.a.get(m - 1).map_or(pt(0.0), |&(p, q)| rat(p, q));
            let bm = self.b.get(m - 1).map_or(pt(0.0), |&(p, q)| rat(p, q));
            g = g.add(am.mul(c)).add(bm.mul(s));
            gp = gp.add(pt(m as f64).mul(bm.mul(c).sub(am.mul(s))));
        }
        (g.div(pt(2.0).mul(pi())), gp)
    }
    fn g_gp_f(&self, x: f64) -> (f64, f64) {
        let tp = 2.0 * std::f64::consts::PI;
        let (mut g, mut gp) = (0.0, 0.0);
        for m in 1..=self.a.len().max(self.b.len()) {
            let (c, s) = ((tp * m as f64 * x).cos(), (tp * m as f64 * x).sin());
            let am = self.a.get(m - 1).map_or(0.0, |&(p, q)| p as f64 / q as f64);
            let bm = self.b.get(m - 1).map_or(0.0, |&(p, q)| p as f64 / q as f64);
            g += am * c + bm * s;
            gp += m as f64 * (bm * c - am * s);
        }
        (g / tp, gp)
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Sens {
    Avant,
    Arriere,
}

/// One step (naive enclosure) and κ = −g' at the point that sets the Jacobian of this step.
fn pas(f: &Torsion, x: I, y: I, s: Sens) -> (I, I) {
    match s {
        Sens::Avant => {
            let yp = y.add(f.g_gp(x).0);
            (x.add(yp), yp)
        }
        Sens::Arriere => {
            let xp = x.sub(y);
            (xp, y.sub(f.g_gp(xp).0))
        }
    }
}
fn kappa(f: &Torsion, x: I) -> I {
    f.g_gp(x).1.neg()
}

/// Orbit of {x0} × Y in centred form. Also returns κ_j for the bound: forward, κ at p_j; backward, κ at p_{j+1}.
fn orbite(f: &Torsion, x0: f64, y: I, n: usize, s: Sens) -> Vec<(I, I)> {
    let yc = pt(y.mid());
    let r = y.sub(yc);
    let (mut c, mut nai) = ((pt(x0), yc), (pt(x0), y));
    let mut j = [[pt(1.0), pt(0.0)], [pt(0.0), pt(1.0)]];
    let mut pts = vec![(pt(x0), y)];
    for _ in 0..n {
        let (xb, yb) = *pts.last().unwrap();
        let a = match s {
            Sens::Avant => {
                let k = kappa(f, xb);
                [[pt(1.0).sub(k), pt(1.0)], [k.neg(), pt(1.0)]]
            }
            Sens::Arriere => {
                let k = kappa(f, xb.sub(yb));
                [[pt(1.0), pt(-1.0)], [k, pt(1.0).sub(k)]]
            }
        };
        j = [
            [a[0][0].mul(j[0][0]).add(a[0][1].mul(j[1][0])), a[0][0].mul(j[0][1]).add(a[0][1].mul(j[1][1]))],
            [a[1][0].mul(j[0][0]).add(a[1][1].mul(j[1][0])), a[1][0].mul(j[0][1]).add(a[1][1].mul(j[1][1]))],
        ];
        c = pas(f, c.0, c.1, s);
        nai = pas(f, nai.0, nai.1, s);
        pts.push((c.0.add(j[0][1].mul(r)).inter(nai.0), c.1.add(j[1][1].mul(r)).inter(nai.1)));
    }
    pts
}

enum B {
    Vide,
    Val(f64),
    Indecis,
}

fn borne_basse(f: &Torsion, pts: &[(I, I)], n: usize) -> B {
    let mut lam: Option<f64> = None;
    for j in (0..n).rev() {
        let k = kappa(f, pts[j].0);
        let base = k.sub(pt(1.0)).lo;
        lam = Some(match lam {
            None => base,
            Some(l) => {
                if l >= 1.0 {
                    return B::Vide;
                }
                let lv = pt(l);
                k.neg().sub(pt(1.0).sub(k).mul(lv)).div(lv.sub(pt(1.0))).lo.max(base)
            }
        });
    }
    B::Val(lam.unwrap())
}

fn borne_haute(f: &Torsion, pts: &[(I, I)], n: usize) -> B {
    let mut mu: Option<f64> = None;
    for j in (0..n).rev() {
        let k = kappa(f, pts[j + 1].0);
        mu = Some(match mu {
            None => 1.0,
            Some(m) => {
                let km1 = k.sub(pt(1.0));
                if m <= km1.lo {
                    return B::Vide;
                }
                if m <= km1.hi {
                    return B::Indecis;
                }
                let mv = pt(m);
                k.sub(mv).div(km1.sub(mv)).hi.min(1.0)
            }
        });
    }
    B::Val(mu.unwrap())
}

/// Floating-point proposer (outside the proof): smallest depth where l > u at the point (x0, y).
fn prof_flottante(f: &Torsion, x0: f64, y: f64, nmax: usize) -> usize {
    let (mut av, mut ar) = (vec![(x0, y)], vec![(x0, y)]);
    for _ in 0..nmax {
        let (x, yy) = *av.last().unwrap();
        let yp = yy + f.g_gp_f(x).0;
        av.push((x + yp, yp));
        let (x, yy) = *ar.last().unwrap();
        let xp = x - yy;
        ar.push((xp, yy - f.g_gp_f(xp).0));
    }
    for n in 1..=nmax {
        let mut l = f64::NAN;
        for j in (0..n).rev() {
            let k = -f.g_gp_f(av[j].0).1;
            l = if j == n - 1 {
                k - 1.0
            } else if l >= 1.0 {
                f64::INFINITY
            } else {
                ((-k - (1.0 - k) * l) / (l - 1.0)).max(k - 1.0)
            };
        }
        let mut u = f64::NAN;
        for j in (0..n).rev() {
            let k = -f.g_gp_f(ar[j + 1].0).1;
            u = if j == n - 1 {
                1.0
            } else if u <= k - 1.0 {
                f64::NEG_INFINITY
            } else {
                ((k - u) / (k - 1.0 - u)).min(1.0)
            };
        }
        if l > u {
            return n;
        }
    }
    nmax
}

fn boite_ok(f: &Torsion, x0: f64, lo: f64, hi: f64, nmax: usize, r: &Regles) -> Option<usize> {
    let n0 = prof_flottante(f, x0, lo, nmax).max(prof_flottante(f, x0, hi, nmax));
    let nh = nmax.min(n0 + r.marge);
    let y = iv(lo, hi);
    let pa = orbite(f, x0, y, nh, Sens::Avant);
    let pr = orbite(f, x0, y, nh, Sens::Arriere);
    for n in 2.max(n0.saturating_sub(1))..=nh {
        match (borne_basse(f, &pa, n), borne_haute(f, &pr, n)) {
            (B::Vide, _) | (_, B::Vide) => return Some(n),
            (_, B::Indecis) | (B::Indecis, _) => continue,
            (B::Val(a), B::Val(b)) => {
                if a > b {
                    return Some(n);
                }
            }
        }
    }
    None
}

/// Result: certified boxes (lo, hi, depth) and hard boxes (doubles insufficient).
pub struct Certificat {
    pub boites: Vec<(f64, f64, usize)>,
    pub dures: Vec<(f64, f64)>,
}

/// Judge: segment {x0} × [y_lo, y_hi] (dyadic bounds recommended), depth at most nmax.
pub fn certifier(f: &Torsion, x0: f64, y_lo: f64, y_hi: f64, nmax: usize, r: &Regles) -> Certificat {
    assert!(r.morceaux.is_power_of_two() && y_lo < y_hi);
    let w = (y_hi - y_lo) / r.morceaux as f64;
    let res: Vec<(Vec<(f64, f64, usize)>, Vec<(f64, f64)>)> = (0..r.morceaux)
        .into_par_iter()
        .map(|i| {
            let a = if i == 0 { y_lo } else { y_lo + i as f64 * w };
            let b = if i + 1 == r.morceaux { y_hi } else { y_lo + (i + 1) as f64 * w };
            let (mut pile, mut ok, mut dures) = (vec![(a, b)], vec![], vec![]);
            while let Some((lo, hi)) = pile.pop() {
                match boite_ok(f, x0, lo, hi, nmax, r) {
                    Some(n) => ok.push((lo, hi, n)),
                    None if hi - lo < r.larg_min => dures.push((lo, hi)),
                    None => {
                        let m = 0.5 * (lo + hi);
                        pile.push((lo, m));
                        pile.push((m, hi));
                    }
                }
            }
            (ok, dures)
        })
        .collect();
    let (mut boites, mut dures) = (vec![], vec![]);
    for (o, d) in res {
        boites.extend(o);
        dures.extend(d);
    }
    // exact covering of the segment by the certified and hard boxes
    let mut tout: Vec<(f64, f64)> = boites.iter().map(|b| (b.0, b.1)).chain(dures.iter().cloned()).collect();
    tout.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    assert!(tout[0].0 == y_lo && tout.last().unwrap().1 == y_hi, "recouvrement : bords");
    for w in tout.windows(2) {
        assert!(w[0].1 == w[1].0, "recouvrement : trou");
    }
    boites.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    dures.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    Certificat { boites, dures }
}

fn lire_rats(v: &Value) -> Result<Vec<(i64, i64)>, String> {
    match v.as_array() {
        None => Ok(vec![]),
        Some(t) => t
            .iter()
            .map(|e| {
                let p = e[0].as_i64().ok_or("coefficient : [num, den] entiers attendus")?;
                let q = e[1].as_i64().ok_or("coefficient : [num, den] entiers attendus")?;
                if q <= 0 {
                    return Err("dénominateur ≤ 0".to_string());
                }
                Ok((p, q))
            })
            .collect(),
    }
}

/// JSON input: {"a": [[num, den], ...], "b": [[num, den], ...], "x0": f64, "y": [lo, hi], "nmax": integer}.
/// a_m, b_m for m = 1, 2, …; standard map with parameter k = p/q: "b": [[-p, q]].
/// Output: {"verdict": "certifié" | "dures", "boites", "profondeur_max", "dures": [[lo, hi], ...]}.
pub fn appeler_json(d: &Value) -> Result<Value, String> {
    let f = Torsion { a: lire_rats(&d["a"])?, b: lire_rats(&d["b"])? };
    let x0 = d["x0"].as_f64().unwrap_or(0.0);
    let y = d["y"].as_array().ok_or("champ « y » : [lo, hi] attendu")?;
    let (lo, hi) = (y[0].as_f64().ok_or("y")?, y[1].as_f64().ok_or("y")?);
    let nmax = d["nmax"].as_u64().unwrap_or(80) as usize;
    let c = certifier(&f, x0, lo, hi, nmax, &Regles::defaut());
    Ok(json!({
        "verdict": if c.dures.is_empty() { "certifié" } else { "dures" },
        "boites": c.boites.len(),
        "profondeur_max": c.boites.iter().map(|b| b.2).max().unwrap_or(0),
        "dures": c.dures.iter().map(|d| json!([d.0, d.1])).collect::<Vec<_>>(),
        "regles": {"larg_min": Regles::defaut().larg_min, "marge": Regles::defaut().marge, "morceaux": Regles::defaut().morceaux},
    }))
}
