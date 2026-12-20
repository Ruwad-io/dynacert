//! Benchmarks sans dépendance externe (harness = false) : `cargo bench -p gnoyau`.
//! Chaque mesure répète le calcul et rend la médiane, pour comparer deux versions sur la même machine.
use std::time::{Duration, Instant};

fn mediane<F: FnMut()>(nom: &str, repetitions: usize, mut f: F) {
    f(); // échauffement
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
    // Commande « lp » : petit LP de marge (forme du schéma A), moteur par défaut.
    let lp = json!({"n_lignes": 3, "n_base": 2, "l": [[0, 0, 1.0], [1, 1, 1.0], [2, 0, -1.0], [2, 1, -1.0]],
                    "psi": [0.0, 0.0, 0.0], "c": 0.0, "forme": "marge"});
    mediane("api::appeler(\"lp\") 3×2", 50, || {
        gnoyau::api::appeler("lp", &lp).expect("LP du benchmark refusé");
    });
    // Refus d'une entrée : coût du chemin d'erreur.
    mediane("api::appeler(commande inconnue)", 1000, || {
        let _ = gnoyau::api::appeler("inconnue", &json!({}));
    });
}
