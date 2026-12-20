//! Benchmarks without external dependencies (harness = false): `cargo bench -p dynacert`.
//! Each measurement repeats the computation and returns the median, to compare two versions on the same machine.
use std::time::{Duration, Instant};

fn median<F: FnMut()>(name: &str, repetitions: usize, mut f: F) {
    f(); // warm-up
    let mut t: Vec<Duration> = (0..repetitions)
        .map(|_| {
            let t0 = Instant::now();
            f();
            t0.elapsed()
        })
        .collect();
    t.sort();
    println!("{name:<40} median {:>12.3?} over {repetitions} runs", t[repetitions / 2]);
}

fn main() {
    use serde_json::json;
    // Command "lp": small margin LP (scheme A form), default engine.
    let lp = json!({"n_rows": 3, "n_base": 2, "l": [[0, 0, 1.0], [1, 1, 1.0], [2, 0, -1.0], [2, 1, -1.0]],
                    "psi": [0.0, 0.0, 0.0], "c": 0.0, "form": "margin"});
    median("api::call(\"lp\") 3×2", 50, || {
        dynacert::api::call("lp", &lp).expect("benchmark LP refused");
    });
    // Refused input: cost of the error path.
    median("api::call(unknown command)", 1000, || {
        let _ = dynacert::api::call("unknown", &json!({}));
    });
}
