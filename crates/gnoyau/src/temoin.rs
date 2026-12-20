//! Étape générique « témoin flottant → juge exact ou en intervalles » (pistes/certificats-relatifs-g/THEORIE-RZ.md,
//! partie III, énoncés TJ-1 à TJ-3).
//!
//! Le proposeur (Newton, LP, recherche flottante) est hors de la frontière de confiance. Le juge ne refait aucune
//! recherche : il lit un témoin et le vérifie en rationnels exacts ou en intervalles `Iv` (arrondi dirigé).
//! Trois juges :
//! - `affine`    : témoin d'égalités linéaires et d'inégalités strictes (dual de LP, division exacte) ; le point
//!                 flottant est projeté **exactement** sur {A w = b} (projection orthogonale en rationnels), puis
//!                 G w > h est testé en exact (TJ-2 (b)) ;
//! - `krawczyk`  : zéro isolé d'un système carré de polynômes creux (TJ-2 (c)) ; le point m, le rayon r et le
//!                 préconditionneur Y sont des données non fiables ; le juge ne fait que +, −, × dans `Iv` ;
//! - `rationnel` : arrondi à dénominateur borné (fractions continues, comme `Fraction.limit_denominator` de
//!                 boite-theoremes/etage0.py) ; c'est un outil du proposeur, pas un juge.
//! Le format creux (liste de monômes) sert aux systèmes à beaucoup de variables, où le tenseur dense de `Poly`
//! aurait (d + 1)^n coefficients. L'arithmétique est celle de `arith` (`Iv`, `Rational`) : rien de neuf.
//! Écrit le 20 déc. 2026 par le fil « certificats relatifs et zones ». Énoncés : preuve IA, non relue.
use crate::arith::{Iv, Num};
use rug::{Integer, Rational};
use serde_json::{json, Value};

/// Réglages internes à échelle fixe (REGLES-CODE §2).
#[derive(Clone, Debug)]
pub struct Regles {
    /// facteurs successifs appliqués au pas de Newton |Y F(m)|_∞ pour former le rayon r (Krawczyk sans r donné) ;
    /// r doit dépasser l'erreur de m (facteur ≥ 2) sans trop élargir J(B) : échelle géométrique de raison 4.
    pub facteurs_r: Vec<u32>,
    /// plancher relatif du rayon : 2^-50 (quelques ulp de double au-dessus de la précision du proposeur flottant)
    pub plancher_r_log2: u32,
    /// dénominateurs maximaux essayés pour l'arrondi (2^10, 2^20, 2^40), puis le dyadique exact du double
    pub denominateurs_log2: Vec<u32>,
}

impl Regles {
    pub fn defaut() -> Self {
        Regles { facteurs_r: vec![2, 8, 32, 128, 512], plancher_r_log2: 50, denominateurs_log2: vec![10, 20, 40] }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Arrondi rationnel (proposeur)
// ---------------------------------------------------------------------------------------------------------------

/// Meilleure approximation rationnelle de `x` (valeur exacte du double) de dénominateur ≤ `qmax` (algorithme des
/// fractions continues avec semi-réduite, celui de `fractions.Fraction.limit_denominator`).
pub fn rationnel_proche(x: f64, qmax: &Integer) -> Rational {
    let xq = Rational::from_f64(x).expect("valeur finie attendue");
    if xq.denom() <= qmax {
        return xq;
    }
    let (mut p0, mut q0, mut p1, mut q1) = (Integer::from(0), Integer::from(1), Integer::from(1), Integer::from(0));
    let (mut n, mut d) = (xq.numer().clone(), xq.denom().clone());
    loop {
        let (a, _) = n.clone().div_rem_floor(d.clone());
        let q2 = Integer::from(&q0 + &a * &q1);
        if &q2 > qmax {
            break;
        }
        let p2 = Integer::from(&p0 + &a * &p1);
        p0 = std::mem::replace(&mut p1, p2);
        q0 = std::mem::replace(&mut q1, q2);
        let r = Integer::from(&n - &a * &d);
        n = std::mem::replace(&mut d, r);
        if d == 0 {
            break;
        }
    }
    let k = Integer::from(qmax - &q0) / &q1;
    let b1 = Rational::from((Integer::from(&p0 + &k * &p1), Integer::from(&q0 + &k * &q1)));
    let b2 = Rational::from((p1, q1));
    let e1 = Rational::from(&b1 - &xq).abs();
    let e2 = Rational::from(&b2 - &xq).abs();
    if e2 <= e1 {
        b2
    } else {
        b1
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Juge affine : projection exacte puis inégalités strictes exactes
// ---------------------------------------------------------------------------------------------------------------

/// Échelonne [A | b] en rationnels ; rend les lignes indépendantes, ou None si le système est incompatible.
fn lignes_independantes(a: &[Vec<Rational>], b: &[Rational]) -> Option<(Vec<Vec<Rational>>, Vec<Rational>)> {
    let n = a.first().map_or(0, |r| r.len());
    let mut m: Vec<Vec<Rational>> = a
        .iter()
        .zip(b)
        .map(|(r, bi)| {
            let mut r = r.clone();
            r.push(bi.clone());
            r
        })
        .collect();
    let mut rang = 0;
    for col in 0..n {
        let Some(piv) = (rang..m.len()).find(|&i| m[i][col].cmp0() != std::cmp::Ordering::Equal) else { continue };
        m.swap(rang, piv);
        for i in 0..m.len() {
            if i != rang && m[i][col].cmp0() != std::cmp::Ordering::Equal {
                let f = Rational::from(&m[i][col] / &m[rang][col]);
                for j in col..=n {
                    let t = Rational::from(&f * &m[rang][j]);
                    m[i][j] -= t;
                }
            }
        }
        rang += 1;
    }
    // lignes nulles en A : il faut b = 0, sinon incompatible
    if m[rang..].iter().any(|r| r[n].cmp0() != std::cmp::Ordering::Equal) {
        return None;
    }
    m.truncate(rang);
    let bb = m.iter().map(|r| r[n].clone()).collect();
    let aa = m
        .into_iter()
        .map(|mut r| {
            r.pop();
            r
        })
        .collect();
    Some((aa, bb))
}

/// Résout M z = e (M carrée inversible) en rationnels, par Gauss.
fn resoudre_exact(mut m: Vec<Vec<Rational>>, mut e: Vec<Rational>) -> Option<Vec<Rational>> {
    let k = m.len();
    for col in 0..k {
        let piv = (col..k).find(|&i| m[i][col].cmp0() != std::cmp::Ordering::Equal)?;
        m.swap(col, piv);
        e.swap(col, piv);
        for i in col + 1..k {
            if m[i][col].cmp0() != std::cmp::Ordering::Equal {
                let f = Rational::from(&m[i][col] / &m[col][col]);
                for j in col..k {
                    let t = Rational::from(&f * &m[col][j]);
                    m[i][j] -= t;
                }
                let t = Rational::from(&f * &e[col]);
                e[i] -= t;
            }
        }
    }
    let mut z = vec![Rational::new(); k];
    for i in (0..k).rev() {
        let mut s = e[i].clone();
        for j in i + 1..k {
            s -= Rational::from(&m[i][j] * &z[j]);
        }
        z[i] = s / &m[i][i];
    }
    Some(z)
}

/// Projection orthogonale exacte de w (rationnel) sur {x : A x = b}. None si {A x = b} est vide.
pub fn projeter_affine(a: &[Vec<Rational>], b: &[Rational], w: &[Rational]) -> Option<Vec<Rational>> {
    if a.is_empty() {
        return Some(w.to_vec());
    }
    let (a, b) = lignes_independantes(a, b)?;
    if a.is_empty() {
        return Some(w.to_vec());
    }
    let n = w.len();
    let e: Vec<Rational> = a
        .iter()
        .zip(&b)
        .map(|(r, bi)| {
            let mut s = Rational::from(-bi);
            for j in 0..n {
                s += Rational::from(&r[j] * &w[j]);
            }
            s
        })
        .collect();
    let aat: Vec<Vec<Rational>> = a
        .iter()
        .map(|ri| {
            a.iter()
                .map(|rj| {
                    let mut s = Rational::new();
                    for k in 0..n {
                        s += Rational::from(&ri[k] * &rj[k]);
                    }
                    s
                })
                .collect()
        })
        .collect();
    let z = resoudre_exact(aat, e)?;
    Some(
        (0..n)
            .map(|j| {
                let mut x = w[j].clone();
                for (i, zi) in z.iter().enumerate() {
                    x -= Rational::from(&a[i][j] * zi);
                }
                x
            })
            .collect(),
    )
}

#[derive(Debug)]
pub struct RapportAffine {
    pub w: Vec<Rational>,
    /// indices des inégalités G w > h qui échouent (vide : témoin prouvé)
    pub echecs: Vec<usize>,
    /// min_i (G w − h)_i, exact (la marge du témoin)
    pub marge: Option<Rational>,
}

/// Juge TJ-2 (b) : projeter exactement le témoin flottant sur {A w = b}, puis tester G w > h en exact.
pub fn juge_affine(
    a: &[Vec<Rational>],
    b: &[Rational],
    g: &[Vec<Rational>],
    h: &[Rational],
    w: &[f64],
) -> Option<RapportAffine> {
    let w0: Vec<Rational> = w.iter().map(|x| Rational::from_f64(*x).expect("témoin fini")).collect();
    let w = projeter_affine(a, b, &w0)?;
    let mut echecs = vec![];
    let mut marge: Option<Rational> = None;
    for (i, (gi, hi)) in g.iter().zip(h).enumerate() {
        let mut s = Rational::from(-hi);
        for (gij, wj) in gi.iter().zip(&w) {
            s += Rational::from(gij * wj);
        }
        if s.cmp0() != std::cmp::Ordering::Greater {
            echecs.push(i);
        }
        marge = Some(match marge {
            Some(m) if m <= s => m,
            _ => s,
        });
    }
    Some(RapportAffine { w, echecs, marge })
}

// ---------------------------------------------------------------------------------------------------------------
// Intervalles avec dérivées (différentiation automatique directe) et polynômes creux
// ---------------------------------------------------------------------------------------------------------------

/// Intervalle et son gradient (intervalles) : enveloppe de f et de ∇f sur une boîte, par la règle du produit.
#[derive(Clone, Debug)]
pub struct IvGrad {
    pub v: Iv,
    pub d: Vec<Iv>,
}

impl IvGrad {
    pub fn constante(c: Iv, n: usize) -> Self {
        IvGrad { v: c, d: vec![Iv::zero(); n] }
    }
    pub fn variable(x: Iv, i: usize, n: usize) -> Self {
        let mut d = vec![Iv::zero(); n];
        d[i] = Iv { lo: 1.0, hi: 1.0 };
        IvGrad { v: x, d }
    }
    pub fn add(&self, o: &Self) -> Self {
        IvGrad { v: self.v.add(&o.v), d: self.d.iter().zip(&o.d).map(|(a, b)| a.add(b)).collect() }
    }
    pub fn sub(&self, o: &Self) -> Self {
        IvGrad { v: self.v.sub(&o.v), d: self.d.iter().zip(&o.d).map(|(a, b)| a.sub(b)).collect() }
    }
    pub fn mul(&self, o: &Self) -> Self {
        IvGrad {
            v: self.v.mul(&o.v),
            d: self.d.iter().zip(&o.d).map(|(a, b)| a.mul(&o.v).add(&self.v.mul(b))).collect(),
        }
    }
    pub fn fois(&self, c: &Iv) -> Self {
        IvGrad { v: self.v.mul(c), d: self.d.iter().map(|a| a.mul(c)).collect() }
    }
}

/// Système carré F : ℝⁿ → ℝⁿ, évalué en intervalles avec dérivées. Un module qui calcule F par une récurrence
/// (constantes de Lyapunov, focales) implante ce trait sans passer par des polynômes écrits.
pub trait Systeme: Sync {
    fn dim(&self) -> usize;
    /// composantes de F et leurs gradients, enveloppés sur la boîte x (intervalles)
    fn evaluer(&self, x: &[Iv]) -> Vec<IvGrad>;
    /// Exact F(m) at a rational point, when the system allows it. Used for the Y F(m) term of Krawczyk: evaluated
    /// in doubles, it carries an absolute error (sum of |terms| × ulp) that puts a floor on the radius (THEORIE-RZ,
    /// REL-3); evaluated exactly, this floor disappears.
    fn evaluer_exact(&self, _m: &[Rational]) -> Option<Vec<Rational>> {
        None
    }
}

/// Polynôme creux à n variables : liste de (exposants, coefficient rationnel).
#[derive(Clone, Debug)]
pub struct Creux {
    pub n: usize,
    pub mon: Vec<(Vec<u32>, Rational)>,
}

fn puissance(x: &IvGrad, k: u32, n: usize) -> IvGrad {
    let mut r = IvGrad::constante(Iv { lo: 1.0, hi: 1.0 }, n);
    for _ in 0..k {
        r = r.mul(x);
    }
    r
}

impl Creux {
    /// Exact value at a rational point (powers precomputed per variable).
    pub fn evaluer_exact(&self, x: &[Rational]) -> Rational {
        let dmax: Vec<u32> = (0..self.n).map(|i| self.mon.iter().map(|(e, _)| e[i]).max().unwrap_or(0)).collect();
        let pw: Vec<Vec<Rational>> = (0..self.n)
            .map(|i| {
                let mut v = vec![Rational::from(1)];
                for k in 1..=dmax[i] as usize {
                    let t = Rational::from(&v[k - 1] * &x[i]);
                    v.push(t);
                }
                v
            })
            .collect();
        let mut s = Rational::new();
        for (e, c) in &self.mon {
            let mut t = c.clone();
            for i in 0..self.n {
                if e[i] > 0 {
                    t *= &pw[i][e[i] as usize];
                }
            }
            s += t;
        }
        s
    }
    pub fn evaluer(&self, x: &[Iv]) -> IvGrad {
        let n = self.n;
        let vars: Vec<IvGrad> = x.iter().enumerate().map(|(i, xi)| IvGrad::variable(*xi, i, n)).collect();
        let dmax: Vec<u32> = (0..n).map(|i| self.mon.iter().map(|(e, _)| e[i]).max().unwrap_or(0)).collect();
        let pw: Vec<Vec<IvGrad>> = (0..n).map(|i| (0..=dmax[i]).map(|k| puissance(&vars[i], k, n)).collect()).collect();
        let mut s = IvGrad::constante(Iv::zero(), n);
        for (e, c) in &self.mon {
            let mut t = IvGrad::constante(Iv::from_q(c), n);
            for i in 0..n {
                if e[i] > 0 {
                    t = t.mul(&pw[i][e[i] as usize]);
                }
            }
            s = s.add(&t);
        }
        s
    }
}

/// Système donné par n polynômes creux.
pub struct SystemeCreux(pub Vec<Creux>);

impl Systeme for SystemeCreux {
    fn dim(&self) -> usize {
        self.0.len()
    }
    fn evaluer(&self, x: &[Iv]) -> Vec<IvGrad> {
        self.0.iter().map(|p| p.evaluer(x)).collect()
    }
    fn evaluer_exact(&self, m: &[Rational]) -> Option<Vec<Rational>> {
        Some(self.0.iter().map(|p| p.evaluer_exact(m)).collect())
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Juge de Krawczyk
// ---------------------------------------------------------------------------------------------------------------

fn iv_q(q: &Rational) -> Iv {
    Iv::from_q(q)
}
fn iv_hull(a: &Rational, b: &Rational) -> Iv {
    Iv { lo: Iv::from_q(a).lo, hi: Iv::from_q(b).hi }
}

#[derive(Debug)]
pub struct RapportKrawczyk {
    /// vrai : F a exactement un zéro dans B = m + [−r, r]ⁿ (K(B) ⊂ int B)
    pub prouve: bool,
    pub k: Vec<Iv>,
    pub r: Vec<Rational>,
    /// pour chaque polynôme de `signes` : +1 / −1 si son enveloppe sur B exclut 0, 0 sinon
    pub signes: Vec<i8>,
}

/// Inverse flottante d'une matrice (Gauss-Jordan à pivot partiel). Proposeur seulement.
pub fn inverse_flottante(m: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = m.len();
    let mut a: Vec<Vec<f64>> = m
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let mut r = r.clone();
            r.extend((0..n).map(|j| if i == j { 1.0 } else { 0.0 }));
            r
        })
        .collect();
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| a[i][c].abs().partial_cmp(&a[j][c].abs()).unwrap())?;
        if a[p][c] == 0.0 || !a[p][c].is_finite() {
            return None;
        }
        a.swap(c, p);
        let d = a[c][c];
        for x in a[c].iter_mut() {
            *x /= d;
        }
        for i in 0..n {
            if i != c {
                let f = a[i][c];
                if f != 0.0 {
                    for j in 0..2 * n {
                        a[i][j] -= f * a[c][j];
                    }
                }
            }
        }
    }
    Some(a.into_iter().map(|r| r[n..].to_vec()).collect())
}

fn milieu(x: &Iv) -> f64 {
    0.5 * (x.lo + x.hi)
}

/// Test de Krawczyk sur B = m + [−r, r]ⁿ avec un préconditionneur Y donné (non fiable) :
/// K(B) = m − Y F(m) + (I − Y J(B)) (B − m). Si K(B) ⊂ int B, F a un zéro unique dans B (TJ-2 (c)).
pub fn krawczyk_test(
    f: &dyn Systeme,
    m: &[Rational],
    r: &[Rational],
    y: &[Vec<Rational>],
    signes: &[Creux],
) -> RapportKrawczyk {
    let n = f.dim();
    assert!(m.len() == n && r.len() == n && y.len() == n, "dimensions");
    let pm: Vec<Iv> = m.iter().map(iv_q).collect();
    let fm: Vec<Iv> = match f.evaluer_exact(m) {
        Some(v) => v.iter().map(iv_q).collect(),
        None => f.evaluer(&pm).into_iter().map(|g| g.v).collect(),
    };
    let bq: Vec<(Rational, Rational)> =
        m.iter().zip(r).map(|(mi, ri)| (Rational::from(mi - ri), Rational::from(mi + ri))).collect();
    let b: Vec<Iv> = bq.iter().map(|(lo, hi)| iv_hull(lo, hi)).collect();
    let jb: Vec<Vec<Iv>> = f.evaluer(&b).into_iter().map(|g| g.d).collect();
    let yi: Vec<Vec<Iv>> = y.iter().map(|row| row.iter().map(iv_q).collect()).collect();
    let dm: Vec<Iv> = r
        .iter()
        .map(|ri| {
            let h = iv_q(ri).hi;
            Iv { lo: -h, hi: h }
        })
        .collect();
    let mut k = Vec::with_capacity(n);
    for i in 0..n {
        let mut acc = pm[i];
        for j in 0..n {
            acc = acc.sub(&yi[i][j].mul(&fm[j]));
        }
        for j in 0..n {
            // (I − Y J(B))_ij
            let mut c = if i == j { Iv { lo: 1.0, hi: 1.0 } } else { Iv::zero() };
            for l in 0..n {
                c = c.sub(&yi[i][l].mul(&jb[l][j]));
            }
            acc = acc.add(&c.mul(&dm[j]));
        }
        k.push(acc);
    }
    let dedans = k
        .iter()
        .zip(&bq)
        .all(|(ki, (lo, hi))| Rational::from_f64(ki.lo).unwrap() > *lo && Rational::from_f64(ki.hi).unwrap() < *hi);
    let sg = signes
        .iter()
        .map(|p| {
            let v = p.evaluer(&b).v;
            if v.lo > 0.0 {
                1
            } else if v.hi < 0.0 {
                -1
            } else {
                0
            }
        })
        .collect();
    RapportKrawczyk { prouve: dedans, k, r: r.to_vec(), signes: sg }
}

/// Krawczyk complet : si `y` manque, le proposeur l'obtient par inversion flottante de J(m) ; si `r` manque, il
/// parcourt l'échelle fixe r = facteur · max(|Y F(m)|_∞, 2^-plancher · (1 + |m|_∞)). Le juge reste `krawczyk_test`.
pub fn krawczyk(
    f: &dyn Systeme,
    m: &[Rational],
    r: Option<&[Rational]>,
    y: Option<&[Vec<Rational>]>,
    signes: &[Creux],
    regles: &Regles,
) -> Result<RapportKrawczyk, String> {
    let n = f.dim();
    let pm: Vec<Iv> = m.iter().map(iv_q).collect();
    let ev = f.evaluer(&pm);
    let y: Vec<Vec<Rational>> = match y {
        Some(y) => y.to_vec(),
        None => {
            let jm: Vec<Vec<f64>> = ev.iter().map(|g| g.d.iter().map(milieu).collect()).collect();
            let inv = inverse_flottante(&jm).ok_or("jacobien singulier au point proposé : pas de préconditionneur")?;
            inv.iter().map(|row| row.iter().map(|x| Rational::from_f64(*x).unwrap()).collect()).collect()
        }
    };
    if let Some(r) = r {
        return Ok(krawczyk_test(f, m, r, &y, signes));
    }
    let fm: Vec<f64> = match f.evaluer_exact(m) {
        Some(v) => v.iter().map(|x| x.to_f64()).collect(),
        None => ev.iter().map(|g| milieu(&g.v)).collect(),
    };
    let pas = (0..n).map(|i| (0..n).map(|j| y[i][j].to_f64() * fm[j]).sum::<f64>().abs()).fold(0.0, f64::max);
    let mmax = m.iter().map(|x| x.to_f64().abs()).fold(0.0, f64::max);
    let plancher = (1.0 + mmax) * 2f64.powi(-(regles.plancher_r_log2 as i32));
    let base = pas.max(plancher);
    // Rump's epsilon-inflation: after a failure, the next radius covers K(B) around m, times the ladder factor;
    // it thus follows the real interval evaluation error of F(m) (absolute floor of doubles), which the Newton
    // step |Y F(m)| does not see.
    let mut rv = vec![Rational::from_f64(base * regles.facteurs_r[0] as f64).unwrap(); n];
    let mut dernier = None;
    for fct in &regles.facteurs_r {
        let rap = krawczyk_test(f, m, &rv, &y, signes);
        if rap.prouve {
            return Ok(rap);
        }
        let ecart = rap
            .k
            .iter()
            .zip(m)
            .map(|(ki, mi)| {
                let c = mi.to_f64();
                (ki.hi - c).abs().max((c - ki.lo).abs())
            })
            .fold(0.0, f64::max);
        let suivant = (ecart * *fct as f64).max(base * *fct as f64);
        rv = vec![Rational::from_f64(suivant).unwrap(); n];
        dernier = Some(rap);
    }
    Ok(dernier.unwrap())
}

// ---------------------------------------------------------------------------------------------------------------
// Entrée JSON (commande « temoin » de api.rs)
// ---------------------------------------------------------------------------------------------------------------

fn q(v: &Value) -> Result<Rational, String> {
    crate::api::q(v)
}
fn qs(v: &Value) -> Result<Vec<Rational>, String> {
    v.as_array().ok_or_else(|| format!("liste attendue : {v}"))?.iter().map(q).collect()
}
fn mat(v: &Value) -> Result<Vec<Vec<Rational>>, String> {
    v.as_array().ok_or("matrice attendue")?.iter().map(qs).collect()
}
fn flottants(v: &Value) -> Result<Vec<f64>, String> {
    v.as_array()
        .ok_or("liste de flottants attendue")?
        .iter()
        .map(|x| x.as_f64().ok_or_else(|| format!("flottant illisible : {x}")))
        .collect()
}

/// Polynôme creux : [[[e1, …, en], "p/q"], …].
pub fn creux_json(n: usize, v: &Value) -> Result<Creux, String> {
    let mut mon = vec![];
    for t in v.as_array().ok_or("polynôme creux : liste attendue")? {
        let e: Vec<u32> = t[0]
            .as_array()
            .ok_or("exposants attendus")?
            .iter()
            .map(|k| k.as_u64().map(|k| k as u32).ok_or("exposant illisible"))
            .collect::<Result<_, _>>()?;
        if e.len() != n {
            return Err(format!("monôme à {} exposants, {} variables attendues", e.len(), n));
        }
        mon.push((e, q(&t[1])?));
    }
    Ok(Creux { n, mon })
}

fn iv_json(x: &Iv) -> Value {
    json!([x.lo, x.hi])
}

/// Commande « temoin » : champ "juge" = "krawczyk" | "affine" | "rationnel".
pub fn appeler_json(d: &Value, regles: &Regles) -> Result<Value, String> {
    match d["juge"].as_str().ok_or("temoin : champ « juge » (krawczyk | affine | rationnel) absent")? {
        "krawczyk" => {
            let m = qs(&d["m"])?;
            let n = m.len();
            let sys = SystemeCreux(
                d["systeme"]
                    .as_array()
                    .ok_or("systeme absent")?
                    .iter()
                    .map(|p| creux_json(n, p))
                    .collect::<Result<_, _>>()?,
            );
            if sys.0.len() != n {
                return Err(format!("système non carré : {} équations, {} inconnues", sys.0.len(), n));
            }
            let signes: Vec<Creux> = match d["signes"].as_array() {
                Some(a) => a.iter().map(|p| creux_json(n, p)).collect::<Result<_, _>>()?,
                None => vec![],
            };
            let r = if d["r"].is_null() { None } else { Some(qs(&d["r"])?) };
            let y = if d["y"].is_null() { None } else { Some(mat(&d["y"])?) };
            let rap = krawczyk(&sys, &m, r.as_deref(), y.as_deref(), &signes, regles)?;
            Ok(json!({"juge": "krawczyk", "issue": if rap.prouve { "prouve" } else { "non_conclu" },
                      "boite_k": rap.k.iter().map(iv_json).collect::<Vec<_>>(),
                      "r_retenu": rap.r.iter().map(|x| x.to_string()).collect::<Vec<_>>(),
                      "signes": rap.signes,
                      "enonce": "K(B) ⊂ int B : F a un zéro unique dans B = m + [−r, r]ⁿ (THEORIE-RZ, TJ-2 (c))"}))
        }
        "affine" => {
            let w = flottants(&d["w"])?;
            let a = if d["a"].is_null() { vec![] } else { mat(&d["a"])? };
            let b = if d["b"].is_null() { vec![] } else { qs(&d["b"])? };
            let mut g = if d["g"].is_null() { vec![] } else { mat(&d["g"])? };
            let mut h = if d["h"].is_null() { vec![] } else { qs(&d["h"])? };
            // raccourci : "positifs" = indices i avec w_i > 0 exigé
            if let Some(p) = d["positifs"].as_array() {
                for i in p {
                    let i = i.as_u64().ok_or("indice illisible")? as usize;
                    if i >= w.len() {
                        return Err("indice positif hors limites".into());
                    }
                    let mut row = vec![Rational::new(); w.len()];
                    row[i] = Rational::from(1);
                    g.push(row);
                    h.push(Rational::new());
                }
            }
            if a.iter().any(|r| r.len() != w.len())
                || g.iter().any(|r| r.len() != w.len())
                || a.len() != b.len()
                || g.len() != h.len()
            {
                return Err("dimensions de A, b, G, h".into());
            }
            match juge_affine(&a, &b, &g, &h, &w) {
                None => Ok(json!({"juge": "affine", "issue": "non_conclu", "raison": "A w = b incompatible"})),
                Some(r) => {
                    Ok(json!({"juge": "affine", "issue": if r.echecs.is_empty() { "prouve" } else { "non_conclu" },
                                     "w": r.w.iter().map(|x| x.to_string()).collect::<Vec<_>>(),
                                     "echecs": r.echecs, "marge": r.marge.map(|m| m.to_string())}))
                }
            }
        }
        "rationnel" => {
            let x = flottants(&d["valeurs"])?;
            let echelle: Vec<Value> = regles.denominateurs_log2.iter().map(|&k| {
                let qmax = Integer::from(1) << k;
                json!({"qmax_log2": k, "valeurs": x.iter().map(|v| rationnel_proche(*v, &qmax).to_string()).collect::<Vec<_>>()})
            }).collect();
            Ok(json!({"juge": "rationnel", "note": "proposeur seulement (aucune preuve)", "echelle": echelle,
                      "dyadique": x.iter().map(|v| Rational::from_f64(*v).map(|r| r.to_string())).collect::<Vec<_>>()}))
        }
        j => Err(format!("temoin : juge inconnu « {j} »")),
    }
}
