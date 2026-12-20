//! gretour : lit un fichier JSON et appelle `gnoyau::api::appeler("retour", …)` (premier retour certifié).
//! Usage : gretour <entree.json>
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
    match gnoyau::api::appeler("retour", &d) {
        Ok(r) => println!("{}", serde_json::to_string_pretty(&r).unwrap()),
        Err(e) => {
            eprintln!("ENTREE REFUSEE : {e}");
            std::process::exit(2)
        }
    }
}
