//! Juge des seuils ε*_m d'une EDP réduite à m modes (fil « G à l'échelle », echelle-g/THEORIE-DC-EDP.md §3, §8.1).
//!
//! Cadre : champ de Galerkin quadratique « impair »
//!   a_k' = λ_k a_k + α k Σ_{n<k} a_n a_{k−n} + β k Σ_{n≥1} a_n a_{n+k},
//! sur Z = (boîte des modes 1..m₀) × ∏_{k>m₀} [−C_k, C_k], C_k = c r^{k−m₀−1}.
//! Inclusion réduite à m ≥ m₀ modes : a' ∈ f_m(a) + Π_m(a) + ε·cube, Π_m(a) = ∏_k [−π_k, π_k] avec
//!   π_k(a) = |β| k ( Σ_{n=max(1, m+1−k)}^{m} |a_n| C_{n+k} + Σ_{n>m} C_n C_{n+k} ).
//! Certificat strict (forme S0, W = Z) : g polynôme en coordonnées réduites x = (a − centre)/demi-largeur,
//!   E(a) = ∇g·f_m − Σ_k |∂_k g| (π_k + ε) > 0 sur Z_m.
//! Le juge ne fait que prouver (`ok = true`) ; un échec ne conclut rien (règle des trois issues, voir `verdict.rs`).
//! Le cube de rayon ε contient la boule : un certificat pour le cube vaut pour la boule.
//!
//! Recherche (LP, plans coupants) : hors du noyau, dans echelle-g/seuils_ks (façade).
use crate::arith::{Iv, Num};

/// Paramètres internes (REGLES-CODE §2) : échelles fixes, rendues dans le rapport.
#[derive(Clone, Debug)]
pub struct Regles {
    /// profondeur maximale de subdivision d'une boîte
    pub profondeur: usize,
    /// nombre maximal de boîtes examinées avant d'abandonner (le juge rend alors « non conclusif »)
    pub budget: usize,
    /// indices de la somme Σ_n A_n A_{n+k} évalués explicitement dans (Q⁺), avant la queue géométrique
    pub termes_q: usize,
}
impl Regles {
    pub fn defaut() -> Self {
        // profondeur 30 et budget 3·10⁶ : valeurs du test KS ν = 3/4 (THEORIE-DC-EDP §8.1), qui conclut en < 2 000 boîtes
        Regles { profondeur: 30, budget: 3_000_000, termes_q: 50 }
    }
}

/// Champ quadratique impair : λ_k (k = 1..), α, β. Toutes les constantes doivent être des doubles exacts.
#[derive(Clone, Debug)]
pub struct ChampQuad {
    /// lam[k − 1] = λ_k, au moins jusqu'au plus grand k demandé
    pub lam: Vec<f64>,
    pub alpha: f64,
    pub beta: f64,
}

/// Ensemble Z à queue contrôlée.
#[derive(Clone, Debug)]
pub struct Queue {
    /// boîtes des modes 1..m₀
    pub boite: Vec<(f64, f64)>,
    /// C_k = c r^{k − m₀ − 1} pour k > m₀ (c, r dyadiques conseillés : le calcul est alors exact)
    pub c: f64,
    pub r: f64,
}
impl Queue {
    pub fn m0(&self) -> usize {
        self.boite.len()
    }
    pub fn ck(&self, k: usize) -> f64 {
        self.c * self.r.powi(k as i32 - self.m0() as i32 - 1)
    }
    /// bornes de Z_m = P_m Z
    pub fn bornes(&self, m: usize) -> Vec<(f64, f64)> {
        let mut b = self.boite.clone();
        for k in self.m0() + 1..=m {
            let c = self.ck(k);
            b.push((-c, c));
        }
        b
    }
    /// borne supérieure (intervalle) de Σ_{n>m} C_n C_{n+k} = C_{m+1} C_{m+1+k} / (1 − r²)
    fn queue_geo(&self, m: usize, k: usize) -> Iv {
        let n0 = (m + 1).max(self.m0() + 1);
        let num = iv(self.ck(n0)).mul(&iv(self.ck(n0 + k)));
        let den = iv(1.0).sub(&iv(self.r).mul(&iv(self.r)));
        // division par un intervalle positif : borne supérieure seulement (on majore)
        let hi = (num.hi / den.lo).next_up();
        Iv { lo: 0.0, hi }
    }
    /// module maximal du mode n sur Z
    fn amax(&self, n: usize) -> f64 {
        if n <= self.m0() {
            let (l, h) = self.boite[n - 1];
            l.abs().max(h.abs())
        } else {
            self.ck(n)
        }
    }
}

#[inline]
fn iv(x: f64) -> Iv {
    Iv { lo: x, hi: x }
}
#[inline]
fn absv(x: &Iv) -> Iv {
    if x.lo >= 0.0 {
        *x
    } else if x.hi <= 0.0 {
        x.neg()
    } else {
        Iv { lo: 0.0, hi: (-x.lo).max(x.hi) }
    }
}
#[inline]
fn mag(x: &Iv) -> f64 {
    x.lo.abs().max(x.hi.abs())
}

/// Champ de Galerkin f_m sur une boîte (intervalles).
pub fn champ(ch: &ChampQuad, a: &[Iv]) -> Vec<Iv> {
    let m = a.len();
    (1..=m)
        .map(|k| {
            let mut s1 = Iv::zero();
            for n in 1..k {
                s1 = s1.add(&a[n - 1].mul(&a[k - n - 1]));
            }
            let mut s2 = Iv::zero();
            for n in 1..=(m - k) {
                s2 = s2.add(&a[n - 1].mul(&a[n + k - 1]));
            }
            iv(ch.lam[k - 1])
                .mul(&a[k - 1])
                .add(&iv(ch.alpha * k as f64).mul(&s1))
                .add(&iv(ch.beta * k as f64).mul(&s2))
        })
        .collect()
}

/// Demi-longueurs π_k (majorées) sur une boîte.
pub fn pis(ch: &ChampQuad, q: &Queue, a: &[Iv]) -> Vec<f64> {
    let m = a.len();
    (1..=m)
        .map(|k| {
            let mut s = Iv::zero();
            let n0 = if m + 1 > k { m + 1 - k } else { 1 }.max(1);
            for n in n0..=m {
                s = s.add(&absv(&a[n - 1]).mul(&iv(q.ck(n + k))));
            }
            let t = iv(ch.beta.abs() * k as f64).mul(&s.add(&q.queue_geo(m, k)));
            t.hi
        })
        .collect()
}

/// (Q⁺) queue entrante pour m₀ < k ≤ kmax : |λ_k| C_k − sup|N_k| > 0 sur Z. Rend la plus petite marge relative
/// (borne inférieure). Au-delà de kmax : argument à la main (THEORIE-DC-EDP §8.1).
pub fn queue_entrante(ch: &ChampQuad, q: &Queue, kmax: usize, r: &Regles) -> f64 {
    let mut pire = f64::INFINITY;
    for k in q.m0() + 1..=kmax {
        let jmax = 2 * kmax + r.termes_q;
        let mut s = Iv::zero();
        for n in 1..k {
            s = s.add(&iv(q.amax(n)).mul(&iv(q.amax(k - n))));
        }
        let mut s2 = Iv::zero();
        for n in 1..=jmax {
            s2 = s2.add(&iv(q.amax(n)).mul(&iv(q.amax(n + k))));
        }
        s2 = s2.add(&q.queue_geo(jmax, k));
        let nk = iv(ch.alpha.abs() * k as f64).mul(&s).add(&iv(ch.beta.abs() * k as f64).mul(&s2));
        let lc = iv(-ch.lam[k - 1]).mul(&iv(q.ck(k)));
        let marge = lc.sub(&nk).lo / lc.hi;
        pire = pire.min(marge);
    }
    pire
}

/// Exposants des monômes de degré ≤ d en m variables (ordre lexicographique fixe, partagé avec la façade).
pub fn exposants(m: usize, d: usize) -> Vec<Vec<usize>> {
    fn rec(i: usize, reste: usize, e: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if i == e.len() {
            out.push(e.clone());
            return;
        }
        for p in 0..=reste {
            e[i] = p;
            rec(i + 1, reste - p, e, out);
        }
        e[i] = 0;
    }
    let mut out = vec![];
    let mut e = vec![0; m];
    rec(0, d, &mut e, &mut out);
    out
}

/// Borne inférieure de E sur une boîte.
fn borne(
    ch: &ChampQuad,
    q: &Queue,
    ex: &[Vec<usize>],
    coef: &[f64],
    bx: &[Iv],
    cen: &[f64],
    hw: &[f64],
    eps: f64,
) -> f64 {
    let m = bx.len();
    let d = ex.iter().map(|e| e.iter().sum::<usize>()).max().unwrap_or(0);
    // x = (a − centre)/demi-largeur ; 1/hw est exact si hw est dyadique, sinon on l'encadre
    let x: Vec<Iv> = (0..m)
        .map(|k| {
            let inv = Iv { lo: (1.0 / hw[k]).next_down(), hi: (1.0 / hw[k]).next_up() };
            bx[k].sub(&iv(cen[k])).mul(&inv)
        })
        .collect();
    let pw: Vec<Vec<Iv>> = x
        .iter()
        .map(|xi| {
            let mut v = vec![iv(1.0)];
            for _ in 0..d {
                let l = *v.last().unwrap();
                v.push(l.mul(xi));
            }
            v
        })
        .collect();
    let mut gr = vec![Iv::zero(); m];
    for (e, &c) in ex.iter().zip(coef) {
        if c == 0.0 {
            continue;
        }
        for k in 0..m {
            if e[k] == 0 {
                continue;
            }
            let inv = Iv { lo: (1.0 / hw[k]).next_down(), hi: (1.0 / hw[k]).next_up() };
            let mut t = iv(c * e[k] as f64).mul(&inv);
            for j in 0..m {
                let p = if j == k { e[j] - 1 } else { e[j] };
                t = t.mul(&pw[j][p]);
            }
            gr[k] = gr[k].add(&t);
        }
    }
    let f = champ(ch, bx);
    let pi = pis(ch, q, bx);
    let mut s = Iv::zero();
    for k in 0..m {
        s = s.add(&gr[k].mul(&f[k]));
    }
    let mut pen = Iv::zero();
    for k in 0..m {
        pen = pen.add(&iv(mag(&gr[k])).mul(&iv(pi[k]).add(&iv(eps))));
    }
    s.sub(&pen).lo
}

/// Verdict du juge.
#[derive(Clone, Debug)]
pub struct Verdict {
    /// vrai : E > 0 est prouvé sur tout Z_m
    pub ok: bool,
    /// boîtes prouvées
    pub boites: usize,
    /// plus petite borne inférieure positive rencontrée (si ok), sinon la borne de la boîte qui a arrêté le juge
    pub marge: f64,
    /// centre de la boîte qui a arrêté le juge (vide si ok) : sert de plan coupant à la façade
    pub centre: Vec<f64>,
}

/// Juge : prouve E(a) = ∇g·f_m − Σ|∂_k g|(π_k + ε) > 0 sur Z_m, par subdivision. On ne coupe que les variables dont g
/// dépend : les autres n'entrent que par le champ et la queue, et les couper ne resserre rien d'utile.
pub fn juge(ch: &ChampQuad, q: &Queue, m: usize, ex: &[Vec<usize>], coef: &[f64], eps: f64, r: &Regles) -> Verdict {
    let b = q.bornes(m);
    let cen: Vec<f64> = b.iter().map(|&(l, h)| (l + h) / 2.0).collect();
    let hw: Vec<f64> = b.iter().map(|&(l, h)| (h - l) / 2.0).collect();
    let actif: Vec<bool> = (0..m).map(|k| ex.iter().zip(coef).any(|(e, c)| *c != 0.0 && e[k] > 0)).collect();
    let mut pile = vec![(b.iter().map(|&(l, h)| Iv { lo: l, hi: h }).collect::<Vec<Iv>>(), 0usize)];
    let mut nb = 0;
    let mut pire = f64::INFINITY;
    while let Some((bx, pr)) = pile.pop() {
        let v = borne(ch, q, ex, coef, &bx, &cen, &hw, eps);
        if v > 0.0 {
            nb += 1;
            pire = pire.min(v);
            continue;
        }
        let centre = || bx.iter().map(|x| 0.5 * (x.lo + x.hi)).collect::<Vec<f64>>();
        if pr >= r.profondeur || nb + pile.len() > r.budget || !actif.iter().any(|&a| a) {
            return Verdict { ok: false, boites: nb, marge: v, centre: centre() };
        }
        let k = (0..m)
            .filter(|&i| actif[i])
            .max_by(|&i, &j| ((bx[i].hi - bx[i].lo) / hw[i]).partial_cmp(&((bx[j].hi - bx[j].lo) / hw[j])).unwrap())
            .unwrap();
        let mid = 0.5 * (bx[k].lo + bx[k].hi);
        let mut g = bx.clone();
        g[k].hi = mid;
        let mut h = bx.clone();
        h[k].lo = mid;
        pile.push((g, pr + 1));
        pile.push((h, pr + 1));
    }
    Verdict { ok: true, boites: nb, marge: pire, centre: vec![] }
}

/// Relève un polynôme de m−1 variables vers m variables (nouvel exposant nul).
pub fn relever(ex_old: &[Vec<usize>], c_old: &[f64], ex_new: &[Vec<usize>]) -> Vec<f64> {
    ex_new
        .iter()
        .map(|e| {
            if *e.last().unwrap() != 0 {
                return 0.0;
            }
            let e2 = &e[..e.len() - 1];
            ex_old.iter().position(|x| x.as_slice() == e2).map(|i| c_old[i]).unwrap_or(0.0)
        })
        .collect()
}
