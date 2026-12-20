//! dynacert-return-map: reads a JSON file and calls `dynacert::api::call("return_", …)` (certified first return).
//! Usage: dynacert-return-map <input.json>
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let d: serde_json::Value = match std::fs::read_to_string(&args[1])
        .map_err(|e| e.to_string())
        .and_then(|s| serde_json::from_str(&s).map_err(|e| e.to_string()))
    {
        Ok(d) => d,
        Err(e) => {
            eprintln!("INPUT REFUSED: {e}");
            std::process::exit(2)
        }
    };
    match dynacert::api::call("return_map", &d) {
        Ok(r) => println!("{}", serde_json::to_string_pretty(&r).unwrap()),
        Err(e) => {
            eprintln!("INPUT REFUSED: {e}");
            std::process::exit(2)
        }
    }
}
