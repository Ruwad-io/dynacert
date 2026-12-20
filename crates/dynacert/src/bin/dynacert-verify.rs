//! dynacert-verify: reads a JSON file and calls `dynacert::api::call("verify", …)`.
//! Usage: dynacert-verify <input.json> <exact|intervalle>  (threads: RAYON_NUM_THREADS)
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut d: serde_json::Value = match std::fs::read_to_string(&args[1])
        .map_err(|e| e.to_string())
        .and_then(|s| serde_json::from_str(&s).map_err(|e| e.to_string()))
    {
        Ok(d) => d,
        Err(e) => {
            eprintln!("INPUT REFUSED: {e}");
            std::process::exit(2)
        }
    };
    if let Some(a) = args.get(2) {
        d["mode"] = serde_json::json!(a);
    }
    match dynacert::api::call("verify", &d) {
        Ok(r) => println!("{}", r),
        Err(e) => {
            eprintln!("INPUT REFUSED: {e}");
            std::process::exit(2)
        }
    }
}
