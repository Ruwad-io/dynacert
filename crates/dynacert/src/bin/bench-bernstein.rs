//! Benchmark: time per cell, intervals vs exact, polynomial of degree (4, 4, 4) on a grid of cells.
//! Usage: cargo run --release --bin bench-bernstein -- [cells_per_axis]
use dynacert::bernstein::Prepare;
use dynacert::*;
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
    let n = Poly::<Rational>::size(&deg);
    let mut c: Vec<Rational> = (0..n).map(|_| Rational::from((alea(), 37))).collect();
    c[0] = Rational::from(10_000); // dominant constant: positive
    let p = Poly { deg, c };
    let cells: Vec<BoxDomain> = (0..k * k * k)
        .map(|i| {
            let (a, b, d) = (i / (k * k), (i / k) % k, i % k);
            [a, b, d].iter().map(|&j| (Rational::from((j, k)), Rational::from((j + 1, k)))).collect()
        })
        .collect();
    let pi = Prepare::<Iv>::new(&p);
    let pq = Prepare::<Rational>::new(&p);
    for (name, children_) in [("1 thread", 1usize), ("parallel", 0)] {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(children_).build().unwrap();
        let t = Instant::now();
        let ok_i = pool.install(|| cells.par_iter().filter(|b| verdict::cell(&pi, b) == Issue::Proved).count());
        let ti = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let ok_q = pool.install(|| cells.par_iter().filter(|b| verdict::cell(&pq, b) == Issue::Proved).count());
        let tq = t.elapsed().as_secs_f64();
        println!("{name} ({} threads): {} cells; intervals {:.3} s ({:.1} µs/cell, {} proved); exact {:.3} s ({:.1} µs/cell, {} proved); ratio {:.0}",
            pool.current_num_threads(), cells.len(), ti, 1e6 * ti / cells.len() as f64, ok_i, tq, 1e6 * tq / cells.len() as f64, ok_q, tq / ti);
    }
}
