//! lean_emul : émulation exacte, en entiers, des contrôles que le noyau de Lean refait sur un certificat de tubes
//! (juge générique du fil « chaos en Lean », pistes/lean-dynamique).
//!
//! But : savoir en quelques secondes, avant une compilation Lean de plusieurs heures, si chaque tranche passe.
//! Ce module recopie à l'identique les fonctions Lean (listes d'entiers imbriquées, sans normalisation), comme le
//! faisait `lean-dynamique/gen/gen_g.py` (commandes emul, emulpass). La forme des listes compte : `allNE` refuse une
//! liste vide, donc deux polynômes égaux de formes différentes peuvent donner deux verdicts différents. On garde
//! donc les mêmes formes que Lean, opération par opération.
//!
//! Ce n'est pas une preuve : la preuve est le noyau de Lean. Le second juge reste gen_g.py (REGLES-CODE §1, §4).
//! Créé le 20 déc. 2026 (MIGRATION-RUST.md ligne 3). Comparaison avec gen_g.py : tests/lean_emul.rs.
//!
//! Entrée (commande api `lean_emul`) :
//!   `champ`   : 3 composantes, chacune une liste de [[e_x, e_y, e_z], "p/q"] (degré ≤ 2) ;
//!   `cert`    : le fichier de nœuds (section {i, c}, noms, sommets {v: {noeuds: [{g, gd, …}], h}}) ;
//!   `sommets` : (facultatif) sous-liste de sommets ; `tranches` : (facultatif) {v: [k0, k1]}.
//! Sortie : par sommet, une chaîne de verdicts de tranche (6 caractères 0/1 par tranche : D T U+ U− S+ S−) et une
//! chaîne de verdicts de passage (V vrai, Z hors du plan, R hors des rectangles, 0 échec).
use crate::api::q;
use rayon::prelude::*;
use rug::{Integer, Rational};
use serde_json::{json, Value};
use std::collections::BTreeMap;

/// Constantes du format Lean (TrciLean/Dyn/CertCalcG.lean). Ce ne sont pas des réglages : les changer change
/// le certificat que Lean relit.
pub struct Regles {
    /// QField.m : dénominateur commun des nœuds = m · 2^40, K_F = m · 2^121.
    pub m: u32,
}
impl Regles {
    pub fn defaut() -> Self {
        Regles { m: 25 }
    }
}

// ------------------------------------------------------------------ listes imbriquées, opérations de Lean
pub trait Anneau: Clone + Send + Sync {
    fn add(&self, o: &Self) -> Self;
    fn mul(&self, o: &Self) -> Self;
    fn neg(&self) -> Self;
    fn zero() -> Self;
}
impl Anneau for Integer {
    fn add(&self, o: &Self) -> Self {
        Integer::from(self + o)
    }
    fn mul(&self, o: &Self) -> Self {
        Integer::from(self * o)
    }
    fn neg(&self) -> Self {
        Integer::from(-self)
    }
    fn zero() -> Self {
        Integer::new()
    }
}
impl<T: Anneau> Anneau for Vec<T> {
    /// addL : somme terme à terme, puis la queue de la plus longue.
    fn add(&self, o: &Self) -> Self {
        let n = self.len().min(o.len());
        let mut r: Vec<T> = (0..n).map(|i| self[i].add(&o[i])).collect();
        r.extend_from_slice(&self[n..]);
        r.extend_from_slice(&o[n..]);
        r
    }
    /// mulL : r ← addL [a·b | b ∈ m] (0 :: r), a parcourant l à rebours.
    fn mul(&self, o: &Self) -> Self {
        let mut r: Vec<T> = Vec::new();
        for a in self.iter().rev() {
            let ab: Vec<T> = o.iter().map(|b| a.mul(b)).collect();
            let mut zr = Vec::with_capacity(r.len() + 1);
            zr.push(T::zero());
            zr.extend(r);
            r = ab.add(&zr);
        }
        r
    }
    fn neg(&self) -> Self {
        self.iter().map(|a| a.neg()).collect()
    }
    fn zero() -> Self {
        Vec::new()
    }
}
type L1 = Vec<Integer>;
type L2 = Vec<L1>;
type L3 = Vec<L2>;

fn sub<T: Anneau>(a: &T, b: &T) -> T {
    a.add(&b.neg())
}

/// bern : coefficients de Bernstein par l'algorithme de Lean (bstep, pas).
fn bern<T: Anneau>(l: &[T]) -> Vec<T> {
    let mut qv: Vec<T> = Vec::new();
    for c in l {
        if qv.is_empty() {
            qv = vec![c.clone()];
            continue;
        }
        let mut out = Vec::with_capacity(qv.len() + 1);
        out.push(qv[0].clone());
        let mut p = qv[0].clone();
        for x in &qv[1..] {
            out.push(p.add(x));
            p = x.clone();
        }
        out.push(p.add(c));
        qv = out;
    }
    qv
}
fn pos3(p: &L3) -> bool {
    let b = bern(p);
    !b.is_empty()
        && b.iter().all(|q| {
            let bq = bern(q);
            !bq.is_empty()
                && bq.iter().all(|r| {
                    let br = bern(r);
                    !br.is_empty() && br.iter().all(|a| *a > 0)
                })
        })
}
fn signe3(p: &L3) -> bool {
    pos3(p) || pos3(&p.neg())
}
fn is_zero3(p: &L3) -> bool {
    p.iter().all(|q| q.iter().all(|r| r.iter().all(|a| *a == 0)))
}

// ------------------------------------------------------------------ données
#[derive(Clone)]
struct Noeud {
    v: BTreeMap<&'static str, [Integer; 3]>,
}
const CLES: [&str; 9] = ["g", "gd", "gdd", "c1", "c1d", "c1dd", "c2", "c2d", "c2dd"];

fn entier(x: &Value, den: &Integer) -> Result<Integer, String> {
    let r = q(x)? * Rational::from((den.clone(), 1));
    if *r.denom() != 1 {
        return Err(format!("valeur hors de la grille 1/{den} : {x}"));
    }
    Ok(r.numer().clone())
}

struct Champ {
    termes: [Vec<(Integer, usize, [usize; 3])>; 3],
}

struct Contexte {
    champ: Champ,
    kf: Integer,
    s: Integer,
    sec_i: usize,
    sec_n: Integer,
    sj: usize,
    sk: usize,
}

fn lire_champ(d: &Value) -> Result<(Vec<Vec<([usize; 3], Rational)>>, Integer), String> {
    let c = d.as_array().filter(|a| a.len() == 3).ok_or("champ : 3 composantes attendues")?;
    let mut out = Vec::new();
    let mut s = Integer::from(1);
    for comp in c {
        let mut v = Vec::new();
        for t in comp.as_array().ok_or("composante illisible")? {
            let e = t[0].as_array().ok_or("exposant illisible")?;
            let e: Vec<usize> =
                e.iter().map(|x| x.as_u64().map(|x| x as usize).ok_or("exposant")).collect::<Result<_, _>>()?;
            if e.len() != 3 || e.iter().sum::<usize>() > 2 {
                return Err("monôme de degré > 2 ou dimension ≠ 3".into());
            }
            let c = q(&t[1])?;
            s = s.lcm(c.denom());
            v.push(([e[0], e[1], e[2]], c));
        }
        out.push(v);
    }
    Ok((out, s))
}

// ------------------------------------------------------------------ courbes de Hermite et tubes
fn k81() -> Integer {
    Integer::from(1) << 81
}
fn k41() -> Integer {
    Integer::from(1) << 41
}

fn herm(
    p0: &Integer,
    d0: &Integer,
    e0: &Integer,
    p1: &Integer,
    d1: &Integer,
    e1: &Integer,
    h: &Integer,
    deriv: bool,
) -> L1 {
    let a = k81() * p0;
    let b = k41() * d0 * h;
    let c = Integer::from(e0 * h) * h;
    let e = Integer::from(e1 * h) * h;
    let d = k41() * d1 * h;
    let f = k81() * p1;
    let c3 = Integer::from(-10 * &a) - 6 * &b - 3 * &c + &e - 4 * &d + 10 * &f;
    let c4 = Integer::from(15 * &a) + 8 * &b + 3 * &c - 2 * &e + 7 * &d - 15 * &f;
    let c5 = Integer::from(-6 * &a) - 3 * &b - &c + &e - 3 * &d + 6 * &f;
    if deriv {
        vec![b, 2 * c, 3 * c3, 4 * c4, 5 * c5]
    } else {
        vec![a, b, c, c3, c4, c5]
    }
}

struct Courbes {
    g: [L1; 3],
    c1: [L1; 3],
    c2: [L1; 3],
    dg: [L1; 3],
    dc1: [L1; 3],
    dc2: [L1; 3],
}

fn courbes(n0: &Noeud, n1: &Noeud, h: &Integer) -> Courbes {
    let cv = |key: &str, i: usize, der: bool| {
        let k1 = format!("{key}d");
        let k2 = format!("{key}dd");
        herm(
            &n0.v[key][i],
            &n0.v[k1.as_str()][i],
            &n0.v[k2.as_str()][i],
            &n1.v[key][i],
            &n1.v[k1.as_str()][i],
            &n1.v[k2.as_str()][i],
            h,
            der,
        )
    };
    let t = |key: &str, der: bool| [cv(key, 0, der), cv(key, 1, der), cv(key, 2, der)];
    Courbes {
        g: t("g", false),
        c1: t("c1", false),
        c2: t("c2", false),
        dg: t("g", true),
        dc1: t("c1", true),
        dc2: t("c2", true),
    }
}

fn lift0(p: &L1) -> L3 {
    p.iter().map(|a| vec![vec![a.clone()]]).collect()
}
fn lift1(p: &L1) -> L3 {
    p.iter().map(|a| vec![vec![], vec![Integer::from(2 * a)]]).collect()
}
fn lift2(p: &L1) -> L3 {
    p.iter().map(|a| vec![vec![Integer::new(), Integer::from(2 * a)]]).collect()
}
fn cst(c: Integer) -> L3 {
    vec![vec![vec![c]]]
}

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Pos,
    Neg,
    Libre,
}
fn zconst(m: Mode, c: &L1) -> L1 {
    if m == Mode::Pos {
        c.clone()
    } else {
        c.neg()
    }
}

fn phi(m0: Mode, m1: Mode, g: &L1, c1: &L1, c2: &L1) -> L3 {
    let a = lift0(&g.add(&zconst(m0, c1).add(&zconst(m1, c2))));
    let z0 = if m0 == Mode::Libre { lift1(c1) } else { vec![] };
    let z1 = if m1 == Mode::Libre { lift2(c2) } else { vec![] };
    a.add(&z0.add(&z1))
}

fn champ_p(cx: &Contexte, x: &[L3; 3]) -> [L3; 3] {
    let un = |i: usize| -> L3 {
        let mut out: Option<L3> = None;
        for (n, k, e) in &cx.champ.termes[i] {
            let mut f: Vec<&L3> = Vec::new();
            for j in 0..3 {
                for _ in 0..e[j] {
                    f.push(&x[j]);
                }
            }
            let mut kfk = Integer::from(1);
            for _ in 0..*k {
                kfk *= &cx.kf;
            }
            let c = cst(Integer::from(n * &kfk));
            let t = if f.is_empty() {
                c
            } else {
                let mut m = f[0].clone();
                for u in &f[1..] {
                    m = m.mul(*u);
                }
                c.mul(&m)
            };
            out = Some(match out {
                None => t,
                Some(o) => o.add(&t),
            });
        }
        out.unwrap_or_default()
    };
    [un(0), un(1), un(2)]
}

fn cross<T: Anneau>(a: &[T; 3], b: &[T; 3]) -> [T; 3] {
    [
        sub(&a[1].mul(&b[2]), &a[2].mul(&b[1])),
        sub(&a[2].mul(&b[0]), &a[0].mul(&b[2])),
        sub(&a[0].mul(&b[1]), &a[1].mul(&b[0])),
    ]
}
fn dot(a: &[L3; 3], b: &[L3; 3]) -> L3 {
    a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2]))
}

fn xs(c: &Courbes, m0: Mode, m1: Mode) -> [L3; 3] {
    [0, 1, 2].map(|i| phi(m0, m1, &c.g[i], &c.c1[i], &c.c2[i]))
}
fn ds(c: &Courbes, m0: Mode, m1: Mode) -> [L3; 3] {
    [0, 1, 2].map(|i| phi(m0, m1, &c.dg[i], &c.dc1[i], &c.dc2[i]))
}

fn face(cx: &Contexte, c: &Courbes, m0: Mode, m1: Mode, laquelle: bool) -> L3 {
    let x = xs(c, m0, m1);
    let d = ds(c, m0, m1);
    let v = champ_p(cx, &x);
    let w = if laquelle {
        cross(&c.c2.clone().map(|q| lift0(&q)), &d)
    } else {
        cross(&d, &c.c1.clone().map(|q| lift0(&q)))
    };
    dot(&v, &w)
}

/// checkTr : (D) (T) (U+) (U−) (S+) (S−) d'une tranche.
fn tranche(cx: &Contexte, n0: &Noeud, n1: &Noeud, h: &Integer) -> [bool; 6] {
    let c = courbes(n0, n1, h);
    let x = xs(&c, Mode::Libre, Mode::Libre);
    let d = ds(&c, Mode::Libre, Mode::Libre);
    let m = cross(&c.c1, &c.c2);
    let mm = m.map(|q| lift0(&q));
    let v = champ_p(cx, &x);
    let dd = dot(&d, &mm);
    let d0 = dot(&v, &mm);
    // c = cn / cd avec cn = 2^39, cd = h (c = 1 / (2 h_réel), mode « h » de gen_g.py)
    let cn = Integer::from(1) << 39;
    let cd = h.clone();
    let wp = sub(&cst(cd).mul(&d0), &cst(Integer::from(&cx.s * &cx.kf) * cn).mul(&dd));
    [
        pos3(&dd),
        pos3(&wp),
        pos3(&face(cx, &c, Mode::Pos, Mode::Libre, true)),
        pos3(&face(cx, &c, Mode::Neg, Mode::Libre, true).neg()),
        pos3(&face(cx, &c, Mode::Libre, Mode::Pos, false).neg()),
        pos3(&face(cx, &c, Mode::Libre, Mode::Neg, false)),
    ]
}

// ------------------------------------------------------------------ passages (Pass)
type Rect = [Integer; 6];
fn rect_of(cx: &Contexte, n: &Noeud) -> Rect {
    [
        n.v["g"][cx.sj].clone(),
        n.v["g"][cx.sk].clone(),
        n.v["c1"][cx.sj].clone(),
        n.v["c1"][cx.sk].clone(),
        n.v["c2"][cx.sj].clone(),
        n.v["c2"][cx.sk].clone(),
    ]
}
fn rdet(r: &Rect) -> Integer {
    Integer::from(&r[2] * &r[5]) - Integer::from(&r[4] * &r[3])
}
fn dehors(r: &Rect, p: &L3) -> bool {
    let dt = rdet(r);
    let b = cst(k81() * &dt * &dt);
    pos3(&sub(&cst(dt.clone()).mul(p), &b)) || pos3(&sub(&cst(dt).mul(p).neg(), &b))
}
fn exclu(cx: &Contexte, r: &Rect, c: &Courbes) -> bool {
    let [sx, sy, f1x, f1y, f2x, f2y] = r;
    let x = phi(Mode::Libre, Mode::Libre, &c.g[cx.sj], &c.c1[cx.sj], &c.c2[cx.sj]);
    let y = phi(Mode::Libre, Mode::Libre, &c.g[cx.sk], &c.c1[cx.sk], &c.c2[cx.sk]);
    let xs_ = sub(&x, &cst(k81() * sx));
    let ys_ = sub(&y, &cst(k81() * sy));
    let ap = sub(&cst(f2y.clone()).mul(&xs_), &cst(f2x.clone()).mul(&ys_));
    let bp = sub(&cst(f1x.clone()).mul(&ys_), &cst(f1y.clone()).mul(&xs_));
    rdet(r) != 0 && (dehors(r, &ap) || dehors(r, &bp))
}
fn suffixes(p: &L3) -> L3 {
    let mut r: L3 = Vec::new();
    for a in p.iter().rev() {
        let h = r.first().cloned().unwrap_or_default();
        r.insert(0, a.add(&h));
    }
    r
}
/// passTr : 'V' (première ou dernière tranche correcte), 'Z' (hors du plan), 'R' (hors des rectangles), '0' (échec).
fn passage(cx: &Contexte, rects: &[Rect], premier: bool, dernier: bool, n0: &Noeud, n1: &Noeud, h: &Integer) -> char {
    let c = courbes(n0, n1, h);
    let z =
        sub(&phi(Mode::Libre, Mode::Libre, &c.g[cx.sec_i], &c.c1[cx.sec_i], &c.c2[cx.sec_i]), &cst(k81() * &cx.sec_n));
    let ok = |b: bool| if b { 'V' } else { '0' };
    if premier {
        let t: L3 = z.get(1..).map(|s| s.to_vec()).unwrap_or_default();
        return ok(is_zero3(&vec![z.first().cloned().unwrap_or_default()]) && signe3(&t));
    }
    if dernier {
        let qq: L3 = suffixes(&z).get(1..).map(|s| s.to_vec()).unwrap_or_default().neg();
        let un_moins_s: L3 = vec![vec![vec![Integer::from(1)]], vec![vec![Integer::from(-1)]]];
        return ok(is_zero3(&sub(&z, &un_moins_s.mul(&qq))) && signe3(&qq));
    }
    if signe3(&z) {
        return 'Z';
    }
    if rects.iter().all(|r| exclu(cx, r, &c)) {
        'R'
    } else {
        '0'
    }
}

// ------------------------------------------------------------------ commande api
pub fn appeler_json(d: &Value, regles: &Regles) -> Result<Value, String> {
    let (champ_q, s) = lire_champ(&d["champ"])?;
    let cert = &d["cert"];
    let m = Integer::from(regles.m);
    let den = Integer::from(&m << 40u32);
    let kf = Integer::from(&m << 121u32);
    let sec_i = cert["section"]["i"].as_u64().ok_or("section.i illisible")? as usize;
    if sec_i > 2 {
        return Err("section.i > 2".into());
    }
    let sec_n = entier(&cert["section"]["c"], &den)?;
    let mut termes: [Vec<(Integer, usize, [usize; 3])>; 3] = Default::default();
    for (i, comp) in champ_q.iter().enumerate() {
        for (e, c) in comp {
            let n = Rational::from(&s * c);
            if *n.denom() != 1 {
                return Err("S · c non entier".into());
            }
            termes[i].push((n.numer().clone(), 2 - e.iter().sum::<usize>(), *e));
        }
    }
    let (sj, sk) = match sec_i {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    let cx = Contexte { champ: Champ { termes }, kf, s, sec_i, sec_n, sj, sk };
    let noms: Vec<String> = cert["noms"]
        .as_array()
        .ok_or("noms illisibles")?
        .iter()
        .map(|x| x.as_str().map(String::from).ok_or("nom illisible"))
        .collect::<Result<_, _>>()?;
    let h40 = Integer::from(1) << 40;
    let mut sommets: BTreeMap<String, (Vec<Noeud>, Integer)> = BTreeMap::new();
    for v in &noms {
        let sv = &cert["sommets"][v];
        let mut nds = Vec::new();
        for n in sv["noeuds"].as_array().ok_or(format!("nœuds de {v} illisibles"))? {
            let mut map = BTreeMap::new();
            for k in CLES {
                let a = n[k].as_array().filter(|a| a.len() == 3).ok_or(format!("{v}.{k} illisible"))?;
                map.insert(k, [entier(&a[0], &den)?, entier(&a[1], &den)?, entier(&a[2], &den)?]);
            }
            nds.push(Noeud { v: map });
        }
        let hs: Vec<Integer> =
            sv["h"].as_array().ok_or("h illisible")?.iter().map(|x| entier(x, &h40)).collect::<Result<_, _>>()?;
        if hs.is_empty() || hs.iter().any(|x| *x != hs[0]) {
            return Err(format!("{v} : pas h non constant"));
        }
        if nds.len() < 2 {
            return Err(format!("{v} : moins de deux nœuds"));
        }
        sommets.insert(v.clone(), (nds, hs[0].clone()));
    }
    let entree_ok = |n: &Noeud| n.v["g"][sec_i] == cx.sec_n && n.v["c1"][sec_i] == 0 && n.v["c2"][sec_i] == 0;
    for v in &noms {
        let (n, _) = &sommets[v];
        if !entree_ok(&n[0]) || !entree_ok(n.last().unwrap()) {
            return Err(format!("{v} : rectangle d'entrée hors de la section"));
        }
    }
    let rects: Vec<Rect> = noms.iter().map(|v| rect_of(&cx, &sommets[v].0[0])).collect();
    let choix: Vec<String> = match d.get("sommets").and_then(|x| x.as_array()) {
        Some(a) => a.iter().filter_map(|x| x.as_str().map(String::from)).collect(),
        None => noms.clone(),
    };
    let mut travaux = Vec::new();
    for v in &choix {
        let (n, _) = sommets.get(v).ok_or(format!("sommet inconnu {v}"))?;
        let nt = n.len() - 1;
        let (k0, k1) = match d.get("tranches").and_then(|t| t.get(v)).and_then(|x| x.as_array()) {
            Some(a) => (a[0].as_u64().unwrap_or(0) as usize, (a[1].as_u64().unwrap_or(nt as u64) as usize).min(nt)),
            None => (0, nt),
        };
        for k in k0..k1 {
            travaux.push((v.clone(), k));
        }
    }
    let res: Vec<(String, usize, [bool; 6], char)> = travaux
        .par_iter()
        .map(|(v, k)| {
            let (n, h) = &sommets[v];
            let l = n.len() - 1;
            (
                v.clone(),
                *k,
                tranche(&cx, &n[*k], &n[*k + 1], h),
                passage(&cx, &rects, *k == 0, *k == l - 1, &n[*k], &n[*k + 1], h),
            )
        })
        .collect();
    let mut par: BTreeMap<String, (String, String, usize)> = BTreeMap::new();
    let (mut ko_t, mut ko_p) = (Vec::new(), Vec::new());
    let mut stats: BTreeMap<char, usize> = BTreeMap::new();
    for (v, k, t, p) in &res {
        let e = par.entry(v.clone()).or_insert((String::new(), String::new(), *k));
        for b in t {
            e.0.push(if *b { '1' } else { '0' });
        }
        e.1.push(*p);
        if !t.iter().all(|b| *b) {
            ko_t.push(json!([v, k]));
        }
        if *p == '0' {
            ko_p.push(json!([v, k]));
        }
        *stats.entry(*p).or_default() += 1;
    }
    Ok(json!({
        "sommets": par.iter().map(|(v, (t, p, k0))| (v.clone(), json!({"k0": k0, "tranches": t, "passages": p}))).collect::<serde_json::Map<_, _>>(),
        "tranches_ko": ko_t, "passages_ko": ko_p,
        "passages_stats": stats.iter().map(|(c, n)| (c.to_string(), json!(n))).collect::<serde_json::Map<_, _>>(),
        "n": res.len(),
    }))
}
