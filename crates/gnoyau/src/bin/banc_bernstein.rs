//! Banc : temps par cellule, intervalles contre exact, polynôme de degré (4, 4, 4) sur une grille de cellules.
//! Usage : cargo run --release --bin banc_bernstein -- [cellules_par_axe]
use gnoyau::bernstein::Prepare;
use gnoyau::*;
use rayon::prelude::*;
use rug::Rational;
use std::time::Instant;

fn main() {
    let k: i64 = std::env::args().nth(1).map(|s| s.parse().unwrap()).unwrap_or(16);
    let mut st = 12345u64;
    let mut alea = || {
        st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((st >> 33) % 201) as i64 - 100
    };
    let deg = vec![4, 4, 4];
    let n = Poly::<Rational>::taille(&deg);
    let mut c: Vec<Rational> = (0..n).map(|_| Rational::from((alea(), 37))).collect();
    c[0] = Rational::from(10_000); // constante dominante : positif
    let p = Poly { deg, c };
    let cells: Vec<Boite> = (0..k * k * k)
        .map(|i| {
            let (a, b, d) = (i / (k * k), (i / k) % k, i % k);
            [a, b, d].iter().map(|&j| (Rational::from((j, k)), Rational::from((j + 1, k)))).collect()
        })
        .collect();
    let pi = Prepare::<Iv>::new(&p);
    let pq = Prepare::<Rational>::new(&p);
    for (nom, fils) in [("1 fil", 1usize), ("parallèle", 0)] {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(fils).build().unwrap();
        let t = Instant::now();
        let ok_i = pool.install(|| cells.par_iter().filter(|b| verdict::cellule(&pi, b) == Issue::Prouve).count());
        let ti = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let ok_q = pool.install(|| cells.par_iter().filter(|b| verdict::cellule(&pq, b) == Issue::Prouve).count());
        let tq = t.elapsed().as_secs_f64();
        println!("{nom} ({} fils) : {} cellules ; intervalles {:.3} s ({:.1} µs/cellule, {} prouvées) ; exact {:.3} s ({:.1} µs/cellule, {} prouvées) ; rapport {:.0}",
            pool.current_num_threads(), cells.len(), ti, 1e6 * ti / cells.len() as f64, ok_i, tq, 1e6 * tq / cells.len() as f64, ok_q, tq / ti);
    }
}
