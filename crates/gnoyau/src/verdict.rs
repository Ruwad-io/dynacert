//! Verdict à trois issues sur une boîte : « prouvé » (p > 0 partout), « non conclu », « faux » (témoin exact p ≤ 0).
//!
//! Invariants (repris de perf/ARCHITECTURE.md §1) :
//! - les intervalles ne valident jamais à tort et ne concluent jamais « faux » ;
//! - « faux » exige l'arithmétique exacte et un témoin (sommet d'une cellule où p ≤ 0) ;
//! - le mode `auto` ne repasse en exact que les cellules non conclues (secours par cellule, perf/ARCHITECTURE §4.1).
use crate::arith::Num;
use crate::bernstein::{sommets, Prepare};
use crate::poly::{Boite, Poly};
use rug::Rational;
use std::sync::atomic::{AtomicUsize, Ordering};

#[derive(Clone, Debug, PartialEq)]
pub enum Issue {
    Prouve,
    NonConclu,
    Faux { temoin: Vec<Rational> },
}

/// Test d'une seule cellule, sans subdivision.
pub fn cellule<N: Num>(pr: &Prepare<N>, b: &Boite) -> Issue {
    let q = pr.coefficients(b);
    if q.c.iter().all(|x| x.pos()) {
        return Issue::Prouve;
    }
    if N::EXACT {
        for (idx, choix) in sommets(&q.deg) {
            if q.c[idx].nonpos() {
                let temoin =
                    b.iter().zip(&choix).map(|((lo, hi), &c)| if c { hi.clone() } else { lo.clone() }).collect();
                return Issue::Faux { temoin };
            }
        }
    }
    Issue::NonConclu
}

/// Coupe la boîte en deux le long de l'axe qui maximise largeur × degré.
pub fn coupe(b: &Boite, deg: &[usize]) -> (Boite, Boite) {
    let axe = (0..b.len())
        .max_by(|&i, &j| {
            let wi = Rational::from(&b[i].1 - &b[i].0) * deg[i].max(1) as u32;
            let wj = Rational::from(&b[j].1 - &b[j].0) * deg[j].max(1) as u32;
            wi.cmp(&wj)
        })
        .unwrap();
    let mil = Rational::from(&b[axe].0 + &b[axe].1) / 2u32;
    let mut g = b.clone();
    let mut d = b.clone();
    g[axe].1 = mil.clone();
    d[axe].0 = mil;
    (g, d)
}

#[derive(Debug)]
pub struct Rapport {
    /// Prouve, Faux (premier témoin trouvé), ou NonConclu (cellules restantes dans `restes`)
    pub issue: Issue,
    pub cellules_testees: usize,
    pub restes: Vec<Boite>,
}

/// Subdivision récursive en parallèle (rayon) jusqu'à la profondeur `prof`.
pub fn positif<N: Num>(pr: &Prepare<N>, b: &Boite, prof: usize) -> Rapport {
    let compteur = AtomicUsize::new(0);
    let (faux, restes) = rec(pr, b.clone(), prof, &compteur);
    let issue = match faux {
        Some(t) => Issue::Faux { temoin: t },
        None if restes.is_empty() => Issue::Prouve,
        None => Issue::NonConclu,
    };
    Rapport { issue, cellules_testees: compteur.into_inner(), restes }
}

fn rec<N: Num>(pr: &Prepare<N>, b: Boite, prof: usize, n: &AtomicUsize) -> (Option<Vec<Rational>>, Vec<Boite>) {
    n.fetch_add(1, Ordering::Relaxed);
    match cellule(pr, &b) {
        Issue::Prouve => (None, vec![]),
        Issue::Faux { temoin } => (Some(temoin), vec![]),
        Issue::NonConclu if prof == 0 => (None, vec![b]),
        Issue::NonConclu => {
            let (g, d) = coupe(&b, &pr.p.deg);
            let ((fg, mut rg), (fd, rd)) = rayon::join(|| rec(pr, g, prof - 1, n), || rec(pr, d, prof - 1, n));
            rg.extend(rd);
            (fg.or(fd), rg)
        }
    }
}

/// Mode auto : intervalles d'abord ; seules les cellules non conclues repassent en exact (avec `prof_exact` niveaux
/// de subdivision supplémentaires).
pub fn positif_auto(p: &Poly<Rational>, b: &Boite, prof: usize, prof_exact: usize) -> (Rapport, Option<Rapport>) {
    let pi: Prepare<crate::arith::Iv> = Prepare::new(p);
    let ri = positif(&pi, b, prof);
    if ri.restes.is_empty() {
        return (ri, None);
    }
    let pq: Prepare<Rational> = Prepare::new(p);
    let mut testees = 0;
    let mut restes = vec![];
    let mut faux = None;
    for c in &ri.restes {
        let r = positif(&pq, c, prof_exact);
        testees += r.cellules_testees;
        if let Issue::Faux { temoin } = r.issue {
            faux = Some(temoin);
            break;
        }
        restes.extend(r.restes);
    }
    let issue = match faux {
        Some(t) => Issue::Faux { temoin: t },
        None if restes.is_empty() => Issue::Prouve,
        None => Issue::NonConclu,
    };
    (ri, Some(Rapport { issue, cellules_testees: testees, restes }))
}
