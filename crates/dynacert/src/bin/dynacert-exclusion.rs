//! dynacert-exclusion: reads a JSON file and calls `dynacert::api::call("exclusion", …)` (or "exclusion_judge" when the
//! input carries a certificate "V").
//! Usage: dynacert-exclusion <input.json>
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
    let cmd = if d["V"].is_null() { "exclusion" } else { "exclusion_judge" };
    match dynacert::api::call(cmd, &d) {
        Ok(r) => println!("{}", r),
        Err(e) => {
            eprintln!("INPUT REFUSED: {e}");
            std::process::exit(2)
        }
    }
}
