//! glean_emul : lit un fichier JSON et appelle `gnoyau::api::appeler("lean_emul", …)` (API unique, pistes/harmonisation-g/REGLES-CODE.md).
//! Usage : glean_emul <entree.json>
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let d: serde_json::Value = match std::fs::read_to_string(&args[1])
        .map_err(|e| e.to_string())
        .and_then(|s| serde_json::from_str(&s).map_err(|e| e.to_string()))
    {
        Ok(d) => d,
        Err(e) => {
            eprintln!("ENTREE REFUSEE : {e}");
            std::process::exit(2)
        }
    };
    match gnoyau::api::appeler("lean_emul", &d) {
        Ok(r) => println!("{}", r),
        Err(e) => {
            eprintln!("ENTREE REFUSEE : {e}");
            std::process::exit(2)
        }
    }
}
