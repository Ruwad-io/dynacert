//! gverif : lit un fichier JSON et appelle `gnoyau::api::appeler("verif", …)` (API unique, pistes/harmonisation-g/REGLES-CODE.md).
//! Usage : gverif <entree.json> <exact|intervalle>  (fils : RAYON_NUM_THREADS)
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut d: serde_json::Value = match std::fs::read_to_string(&args[1])
        .map_err(|e| e.to_string())
        .and_then(|s| serde_json::from_str(&s).map_err(|e| e.to_string()))
    {
        Ok(d) => d,
        Err(e) => {
            eprintln!("ENTREE REFUSEE : {e}");
            std::process::exit(2)
        }
    };
    if let Some(a) = args.get(2) {
        d["mode"] = serde_json::json!(a);
    }
    match gnoyau::api::appeler("verif", &d) {
        Ok(r) => println!("{}", r),
        Err(e) => {
            eprintln!("ENTREE REFUSEE : {e}");
            std::process::exit(2)
        }
    }
}
