//! dynacert-disjunction: reads a JSON file and runs the disjunctive Bernstein judge (see `disjunction`).
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let Some(path) = args.get(1) else {
        eprintln!("usage: dynacert-disjunction input.json");
        std::process::exit(2)
    };
    let text = match std::fs::read_to_string(path) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("INPUT REFUSED: {path}: {e}");
            std::process::exit(2)
        }
    };
    let result =
        serde_json::from_str(&text).map_err(|e| e.to_string()).and_then(|d| dynacert::disjunction::call_json(&d));
    match result {
        Ok(r) => println!("{}", serde_json::to_string_pretty(&r).unwrap()),
        Err(e) => {
            eprintln!("INPUT REFUSED: {e}");
            std::process::exit(2)
        }
    }
}
