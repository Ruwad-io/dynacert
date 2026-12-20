//! Algèbre exacte des polynômes tensoriels (rationnels GMP) : somme, produit, dérivée, spécialisation d'une variable,
//! composition V∘Φ et déterminant d'une matrice de polynômes. Sert à assembler une fois, en exact, les polynômes des
//! tests de tranche (det DΦ, Δ_0, …, Δ_m) ; leur signe est ensuite testé par Bernstein (`verdict`).
use crate::poly::Poly;
use rug::Rational;
use std::collections::HashMap;

pub type P = Poly<Rational>;

fn multi(idx: usize, deg: &[usize]) -> Vec<usize> {
    let mut r = idx;
    let mut e = vec![0; deg.len()];
    for i in (0..deg.len()).rev() {
        e[i] = r % (deg[i] + 1);
        r /= deg[i] + 1;
    }
    e
}

fn lin(e: &[usize], deg: &[usize]) -> usize {
    e.iter().zip(deg).fold(0, |a, (&k, &d)| a * (d + 1) + k)
}

pub fn constante(nv: usize, q: Rational) -> P {
    Poly { deg: vec![0; nv], c: vec![q] }
}

/// x_i (variable i parmi nv)
pub fn variable(nv: usize, i: usize) -> P {
    let mut deg = vec![0; nv];
    deg[i] = 1;
    let mut p = P::zeros(deg);
    p.c[1] = Rational::from(1);
    p
}

/// Plonge p dans un rangement de degrés plus grands.
pub fn plonge(p: &P, deg: &[usize]) -> P {
    let mut r = P::zeros(deg.to_vec());
    for (i, c) in p.c.iter().enumerate() {
        if c.cmp0() != std::cmp::Ordering::Equal {
            r.c[lin(&multi(i, &p.deg), deg)] = c.clone();
        }
    }
    r
}

/// Réduit les degrés déclarés au degré réel (coefficients de tête nuls retirés).
pub fn compacte(p: &P) -> P {
    let mut deg = vec![0; p.deg.len()];
    for (i, c) in p.c.iter().enumerate() {
        if c.cmp0() != std::cmp::Ordering::Equal {
            for (d, k) in deg.iter_mut().zip(multi(i, &p.deg)) {
                *d = (*d).max(k);
            }
        }
    }
    plonge_reduit(p, &deg)
}

fn plonge_reduit(p: &P, deg: &[usize]) -> P {
    let mut r = P::zeros(deg.to_vec());
    for (i, c) in p.c.iter().enumerate() {
        if c.cmp0() != std::cmp::Ordering::Equal {
            r.c[lin(&multi(i, &p.deg), deg)] = c.clone();
        }
    }
    r
}

pub fn somme(a: &P, b: &P) -> P {
    let deg: Vec<usize> = a.deg.iter().zip(&b.deg).map(|(x, y)| *x.max(y)).collect();
    let mut r = plonge(a, &deg);
    for (i, c) in b.c.iter().enumerate() {
        if c.cmp0() != std::cmp::Ordering::Equal {
            let j = lin(&multi(i, &b.deg), &deg);
            r.c[j] += c;
        }
    }
    r
}

pub fn echelle(a: &P, q: &Rational) -> P {
    Poly { deg: a.deg.clone(), c: a.c.iter().map(|c| Rational::from(c * q)).collect() }
}

pub fn difference(a: &P, b: &P) -> P {
    somme(a, &echelle(b, &Rational::from(-1)))
}

pub fn produit(a: &P, b: &P) -> P {
    let deg: Vec<usize> = a.deg.iter().zip(&b.deg).map(|(x, y)| x + y).collect();
    let mut r = P::zeros(deg.clone());
    let nb: Vec<(Vec<usize>, &Rational)> =
        b.c.iter()
            .enumerate()
            .filter(|(_, c)| c.cmp0() != std::cmp::Ordering::Equal)
            .map(|(i, c)| (multi(i, &b.deg), c))
            .collect();
    for (i, ca) in a.c.iter().enumerate() {
        if ca.cmp0() == std::cmp::Ordering::Equal {
            continue;
        }
        let ea = multi(i, &a.deg);
        for (eb, cb) in &nb {
            let e: Vec<usize> = ea.iter().zip(eb).map(|(x, y)| x + y).collect();
            r.c[lin(&e, &deg)] += Rational::from(ca * *cb);
        }
    }
    compacte(&r)
}

/// ∂p/∂x_i
pub fn derivee(p: &P, i: usize) -> P {
    if p.deg[i] == 0 {
        return constante(p.deg.len(), Rational::new());
    }
    let mut deg = p.deg.clone();
    deg[i] -= 1;
    let mut r = P::zeros(deg.clone());
    for (k, c) in p.c.iter().enumerate() {
        let mut e = multi(k, &p.deg);
        if e[i] == 0 || c.cmp0() == std::cmp::Ordering::Equal {
            continue;
        }
        let f = e[i] as u32;
        e[i] -= 1;
        r.c[lin(&e, &deg)] += Rational::from(c * f);
    }
    r
}

/// Fixe x_i = q : polynôme en les nv − 1 autres variables (ordre conservé).
pub fn fixe(p: &P, i: usize, q: &Rational) -> P {
    let mut deg = p.deg.clone();
    deg.remove(i);
    let mut r = P::zeros(deg.clone());
    for (k, c) in p.c.iter().enumerate() {
        if c.cmp0() == std::cmp::Ordering::Equal {
            continue;
        }
        let mut e = multi(k, &p.deg);
        let ei = e.remove(i);
        let mut t = c.clone();
        for _ in 0..ei {
            t *= q;
        }
        r.c[lin(&e, &deg)] += t;
    }
    r
}

/// Composition V_comp∘Φ pour une composante de champ donnée par ses monômes (exposants sur x_1..x_n, coefficient).
pub fn compose(monomes: &[(Vec<usize>, Rational)], phi: &[P], puissances: &mut HashMap<(usize, usize), P>) -> P {
    let nv = phi[0].deg.len();
    let mut r = constante(nv, Rational::new());
    for (e, c) in monomes {
        let mut t = constante(nv, c.clone());
        for (k, &ek) in e.iter().enumerate() {
            if ek > 0 {
                let pk = puissances
                    .entry((k, ek))
                    .or_insert_with(|| {
                        let mut q = phi[k].clone();
                        for _ in 1..ek {
                            q = produit(&q, &phi[k]);
                        }
                        q
                    })
                    .clone();
                t = produit(&t, &pk);
            }
        }
        r = somme(&r, &t);
    }
    compacte(&r)
}

/// Déterminant d'une matrice carrée de polynômes, par développement selon les lignes avec mémoire des mineurs
/// (sous-ensembles de colonnes) : O(2^n · n) produits, exact, sans division.
pub fn determinant(m: &[Vec<P>]) -> P {
    let n = m.len();
    assert!((1..=20).contains(&n) && m.iter().all(|r| r.len() == n));
    let nv = m[0][0].deg.len();
    // mineur(ligne de départ r, colonnes libres = masque) ; la ligne r est déterminée par le nombre de colonnes prises
    let mut memo: HashMap<u32, P> = HashMap::new();
    fn rec(m: &[Vec<P>], masque: u32, n: usize, nv: usize, memo: &mut HashMap<u32, P>) -> P {
        let pris = masque.count_ones() as usize;
        if pris == n {
            return constante(nv, Rational::from(1));
        }
        if let Some(p) = memo.get(&masque) {
            return p.clone();
        }
        let r = pris;
        let mut s = constante(nv, Rational::new());
        let mut signe = 1i32;
        for c in 0..n {
            if masque >> c & 1 == 1 {
                continue; // colonne prise : ne change pas le signe (rang parmi les colonnes libres)
            }
            if m[r][c].c.iter().any(|x| x.cmp0() != std::cmp::Ordering::Equal) {
                let t = produit(&m[r][c], &rec(m, masque | 1 << c, n, nv, memo));
                s = if signe > 0 { somme(&s, &t) } else { difference(&s, &t) };
            }
            signe = -signe;
        }
        let s = compacte(&s);
        memo.insert(masque, s.clone());
        s
    }
    rec(m, 0, n, nv, &mut memo)
}
