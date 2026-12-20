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
//! midpoint, bounded remainder, then second-order widening. A box finer than `Rules::min_width` that fails is
//! returned as "hard": doubles no longer have enough digits; it needs an MPFR-precision judge
//! (an external `cones_mp` binary, until multiple precision lands in dynacert).
//!
//! Created on 2026-12-20; same algorithm as the earlier `cones_rs` (compared in
//! tests/twist_cones.rs: same verdicts on the standard map at k = 6/5, 11/10, 21/20, 1).
use rayon::prelude::*;
use serde_json::{json, Value};

/// Fixed rules of the module (zero-settings rule).
pub struct Rules {
    /// width below which a failing box is declared hard (doubles insufficient): 2^−30, chosen on
    /// the standard map at k = 63/64 (depth ≈ 44 near y ≈ 0.4055).
    pub min_width: f64,
    /// depths tried around the floating-point proposal n0: [n0 − 1, n0 + margin]
    pub margin: usize,
    /// number of starting pieces (power of 2)
    pub pieces: usize,
}
impl Rules {
    pub fn standard() -> Rules {
        Rules { min_width: 2f64.powi(-30), margin: 4, pieces: 256 }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct I {
    pub lo: f64,
    pub hi: f64,
}
fn iv(lo: f64, hi: f64) -> I {
    assert!(lo.is_finite() && hi.is_finite() && lo <= hi, "non-finite interval");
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
        assert!(o.lo > 0.0 || o.hi < 0.0, "division by an interval containing 0");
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
pub struct Twist {
    pub a: Vec<(i64, i64)>,
    pub b: Vec<(i64, i64)>,
}
impl Twist {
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
enum Sense {
    Forward,
    Backward,
}

/// One step (naive enclosure) and κ = −g' at the point that sets the Jacobian of this step.
fn step(f: &Twist, x: I, y: I, s: Sense) -> (I, I) {
    match s {
        Sense::Forward => {
            let yp = y.add(f.g_gp(x).0);
            (x.add(yp), yp)
        }
        Sense::Backward => {
            let xp = x.sub(y);
            (xp, y.sub(f.g_gp(xp).0))
        }
    }
}
fn kappa(f: &Twist, x: I) -> I {
    f.g_gp(x).1.neg()
}

/// Orbit of {x0} × Y in centred form. Also returns κ_j for the bound: forward, κ at p_j; backward, κ at p_{j+1}.
fn orbit(f: &Twist, x0: f64, y: I, n: usize, s: Sense) -> Vec<(I, I)> {
    let yc = pt(y.mid());
    let r = y.sub(yc);
    let (mut c, mut nai) = ((pt(x0), yc), (pt(x0), y));
    let mut j = [[pt(1.0), pt(0.0)], [pt(0.0), pt(1.0)]];
    let mut pts = vec![(pt(x0), y)];
    for _ in 0..n {
        let (xb, yb) = *pts.last().unwrap();
        let a = match s {
            Sense::Forward => {
                let k = kappa(f, xb);
                [[pt(1.0).sub(k), pt(1.0)], [k.neg(), pt(1.0)]]
            }
            Sense::Backward => {
                let k = kappa(f, xb.sub(yb));
                [[pt(1.0), pt(-1.0)], [k, pt(1.0).sub(k)]]
            }
        };
        j = [
            [a[0][0].mul(j[0][0]).add(a[0][1].mul(j[1][0])), a[0][0].mul(j[0][1]).add(a[0][1].mul(j[1][1]))],
            [a[1][0].mul(j[0][0]).add(a[1][1].mul(j[1][0])), a[1][0].mul(j[0][1]).add(a[1][1].mul(j[1][1]))],
        ];
        c = step(f, c.0, c.1, s);
        nai = step(f, nai.0, nai.1, s);
        pts.push((c.0.add(j[0][1].mul(r)).inter(nai.0), c.1.add(j[1][1].mul(r)).inter(nai.1)));
    }
    pts
}

enum B {
    Empty,
    Val(f64),
    Undecided,
}

fn lower_bound(f: &Twist, pts: &[(I, I)], n: usize) -> B {
    let mut lam: Option<f64> = None;
    for j in (0..n).rev() {
        let k = kappa(f, pts[j].0);
        let base = k.sub(pt(1.0)).lo;
        lam = Some(match lam {
            None => base,
            Some(l) => {
                if l >= 1.0 {
                    return B::Empty;
                }
                let lv = pt(l);
                k.neg().sub(pt(1.0).sub(k).mul(lv)).div(lv.sub(pt(1.0))).lo.max(base)
            }
        });
    }
    B::Val(lam.unwrap())
}

fn upper_bound(f: &Twist, pts: &[(I, I)], n: usize) -> B {
    let mut mu: Option<f64> = None;
    for j in (0..n).rev() {
        let k = kappa(f, pts[j + 1].0);
        mu = Some(match mu {
            None => 1.0,
            Some(m) => {
                let km1 = k.sub(pt(1.0));
                if m <= km1.lo {
                    return B::Empty;
                }
                if m <= km1.hi {
                    return B::Undecided;
                }
                let mv = pt(m);
                k.sub(mv).div(km1.sub(mv)).hi.min(1.0)
            }
        });
    }
    B::Val(mu.unwrap())
}

/// Floating-point proposer (outside the proof): smallest depth where l > u at the point (x0, y).
fn float_depth(f: &Twist, x0: f64, y: f64, nmax: usize) -> usize {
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

fn box_ok(f: &Twist, x0: f64, lo: f64, hi: f64, nmax: usize, r: &Rules) -> Option<usize> {
    let n0 = float_depth(f, x0, lo, nmax).max(float_depth(f, x0, hi, nmax));
    let nh = nmax.min(n0 + r.margin);
    let y = iv(lo, hi);
    let pa = orbit(f, x0, y, nh, Sense::Forward);
    let pr = orbit(f, x0, y, nh, Sense::Backward);
    for n in 2.max(n0.saturating_sub(1))..=nh {
        match (lower_bound(f, &pa, n), upper_bound(f, &pr, n)) {
            (B::Empty, _) | (_, B::Empty) => return Some(n),
            (_, B::Undecided) | (B::Undecided, _) => continue,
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
pub struct Certificate {
    pub boxes: Vec<(f64, f64, usize)>,
    pub hard: Vec<(f64, f64)>,
}

/// Judge: segment {x0} × [y_lo, y_hi] (dyadic bounds recommended), depth at most nmax.
pub fn certify(f: &Twist, x0: f64, y_lo: f64, y_hi: f64, nmax: usize, r: &Rules) -> Certificate {
    assert!(r.pieces.is_power_of_two() && y_lo < y_hi);
    let w = (y_hi - y_lo) / r.pieces as f64;
    let res: Vec<(Vec<(f64, f64, usize)>, Vec<(f64, f64)>)> = (0..r.pieces)
        .into_par_iter()
        .map(|i| {
            let a = if i == 0 { y_lo } else { y_lo + i as f64 * w };
            let b = if i + 1 == r.pieces { y_hi } else { y_lo + (i + 1) as f64 * w };
            let (mut stack, mut ok, mut hard) = (vec![(a, b)], vec![], vec![]);
            while let Some((lo, hi)) = stack.pop() {
                match box_ok(f, x0, lo, hi, nmax, r) {
                    Some(n) => ok.push((lo, hi, n)),
                    None if hi - lo < r.min_width => hard.push((lo, hi)),
                    None => {
                        let m = 0.5 * (lo + hi);
                        stack.push((lo, m));
                        stack.push((m, hi));
                    }
                }
            }
            (ok, hard)
        })
        .collect();
    let (mut boxes, mut hard) = (vec![], vec![]);
    for (o, d) in res {
        boxes.extend(o);
        hard.extend(d);
    }
    // exact covering of the segment by the certified and hard boxes
    let mut all_axes: Vec<(f64, f64)> = boxes.iter().map(|b| (b.0, b.1)).chain(hard.iter().cloned()).collect();
    all_axes.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    assert!(all_axes[0].0 == y_lo && all_axes.last().unwrap().1 == y_hi, "covering: borders");
    for w in all_axes.windows(2) {
        assert!(w[0].1 == w[1].0, "covering: hole");
    }
    boxes.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    hard.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    Certificate { boxes, hard }
}

fn read_rats(v: &Value) -> Result<Vec<(i64, i64)>, String> {
    match v.as_array() {
        None => Ok(vec![]),
        Some(t) => t
            .iter()
            .map(|e| {
                let p = e[0].as_i64().ok_or("coefficient: integers [num, den] expected")?;
                let q = e[1].as_i64().ok_or("coefficient: integers [num, den] expected")?;
                if q <= 0 {
                    return Err("denominator ≤ 0".to_string());
                }
                Ok((p, q))
            })
            .collect(),
    }
}

/// JSON input: {"a": [[num, den], ...], "b": [[num, den], ...], "x0": f64, "y": [lo, hi], "nmax": integer}.
/// a_m, b_m for m = 1, 2, …; standard map with parameter k = p/q: "b": [[-p, q]].
/// Output: {"verdict": "certified" | "hard", "boxes", "max_depth", "hard": [[lo, hi], ...]}.
pub fn call_json(d: &Value) -> Result<Value, String> {
    let f = Twist { a: read_rats(&d["a"])?, b: read_rats(&d["b"])? };
    let x0 = d["x0"].as_f64().unwrap_or(0.0);
    let y = d["y"].as_array().ok_or("field \"y\": [lo, hi] expected")?;
    let (lo, hi) = (y[0].as_f64().ok_or("y")?, y[1].as_f64().ok_or("y")?);
    let nmax = d["nmax"].as_u64().unwrap_or(80) as usize;
    let c = certify(&f, x0, lo, hi, nmax, &Rules::standard());
    Ok(json!({
        "verdict": if c.hard.is_empty() { "certified" } else { "hard" },
        "boxes": c.boxes.len(),
        "max_depth": c.boxes.iter().map(|b| b.2).max().unwrap_or(0),
        "hard": c.hard.iter().map(|d| json!([d.0, d.1])).collect::<Vec<_>>(),
        "rules": {"min_width": Rules::standard().min_width, "margin": Rules::standard().margin, "pieces": Rules::standard().pieces},
    }))
}
