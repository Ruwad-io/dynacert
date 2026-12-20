//! dynacert-slice: reads a JSON file and calls `dynacert::api::call("slice", …)`.
//! Usage: dynacert-slice <input.json> [prof] [exact_depth]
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
    for (i, key) in ["depth", "exact_depth"].iter().enumerate() {
        if let Some(a) = args.get(2 + i) {
            d[*key] = serde_json::json!(a.parse::<u64>().expect("depth"));
        }
    }
    match dynacert::api::call("slice", &d) {
        Ok(r) => println!("{}", r),
        Err(e) => {
            eprintln!("INPUT REFUSED: {e}");
            std::process::exit(2)
        }
    }
}
