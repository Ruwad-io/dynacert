//! dynacert-call: one front end for every command. Reads the JSON input from a file (or stdin when the path is
//! "-") and prints `dynacert::api::call(<command>, input)`.
//! Usage: dynacert-call <command> <input.json|->
use std::io::Read;
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let text = match (args.get(1), args.get(2).map(String::as_str)) {
        (Some(_), Some("-")) => {
            let mut s = String::new();
            std::io::stdin().read_to_string(&mut s).map(|_| s).map_err(|e| e.to_string())
        }
        (Some(_), Some(p)) => std::fs::read_to_string(p).map_err(|e| e.to_string()),
        _ => Err("usage: dynacert-call <command> <input.json|->".to_string()),
    };
    let d = text.and_then(|s| serde_json::from_str::<serde_json::Value>(&s).map_err(|e| e.to_string()));
    match d.and_then(|d| dynacert::api::call(&args[1], &d)) {
        Ok(r) => println!("{}", r),
        Err(e) => {
            eprintln!("INPUT REFUSED: {e}");
            std::process::exit(2)
        }
    }
}
