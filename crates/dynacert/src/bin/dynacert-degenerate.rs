//! dynacert-degenerate: reads a JSON file and calls `dynacert::api::call("degenerate", …)`.
//! Usage: dynacert-degenerate <input.json>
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
    let _ = &mut d;
    match dynacert::api::call("degenerate", &d) {
        Ok(r) => println!(
            "{}",
            if r["mode"] == "series" {
                serde_json::to_string(&r).unwrap()
            } else {
                serde_json::to_string_pretty(&r).unwrap()
            }
        ),
        Err(e) => {
            eprintln!("INPUT REFUSED: {e}");
            std::process::exit(2)
        }
    }
}
