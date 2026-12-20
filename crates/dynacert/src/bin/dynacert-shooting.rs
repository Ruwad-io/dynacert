//! dynacert-shooting: reads a JSON file and calls `dynacert::api::call("shooting", …)`.
//! Usage: dynacert-shooting <input.json>
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let d: serde_json::Value = match args
        .get(1)
        .ok_or_else(|| "usage: dynacert-shooting <input.json>".to_string())
        .and_then(|p| std::fs::read_to_string(p).map_err(|e| e.to_string()))
        .and_then(|s| serde_json::from_str(&s).map_err(|e| e.to_string()))
    {
        Ok(d) => d,
        Err(e) => {
            eprintln!("INPUT REFUSED: {e}");
            std::process::exit(2)
        }
    };
    match dynacert::api::call("shooting", &d) {
        Ok(r) => println!("{}", r),
        Err(e) => {
            eprintln!("INPUT REFUSED: {e}");
            std::process::exit(2)
        }
    }
}
