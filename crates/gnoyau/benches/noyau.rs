//! Benchmarks without external dependencies (harness = false): `cargo bench -p gnoyau`.
//! Each measurement repeats the computation and returns the median, to compare two versions on the same machine.
use std::time::{Duration, Instant};

fn mediane<F: FnMut()>(nom: &str, repetitions: usize, mut f: F) {
    f(); // warm-up
    let mut t: Vec<Duration> = (0..repetitions)
        .map(|_| {
            let t0 = Instant::now();
            f();
            t0.elapsed()
        })
        .collect();
    t.sort();
    println!("{nom:<40} médiane {:>12.3?} sur {repetitions} essais", t[repetitions / 2]);
}

fn main() {
    use serde_json::json;
    // Command "lp": small margin LP (scheme A form), default engine.
    let lp = json!({"n_lignes": 3, "n_base": 2, "l": [[0, 0, 1.0], [1, 1, 1.0], [2, 0, -1.0], [2, 1, -1.0]],
                    "psi": [0.0, 0.0, 0.0], "c": 0.0, "forme": "marge"});
    mediane("api::appeler(\"lp\") 3×2", 50, || {
        gnoyau::api::appeler("lp", &lp).expect("LP du benchmark refusé");
    });
    // Refused input: cost of the error path.
    mediane("api::appeler(commande inconnue)", 1000, || {
        let _ = gnoyau::api::appeler("inconnue", &json!({}));
    });
}
