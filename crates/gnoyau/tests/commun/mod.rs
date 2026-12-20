//! Données externes des tests de non-régression (dépôt de recherche, hors de ce dépôt).
//! `GNOYAU_PISTES` donne le dossier racine. Absent : le test est sauté (CI). Présent : un fichier manquant fait
//! échouer le test, il ne passe jamais à vide.
#![allow(dead_code)]
use std::path::PathBuf;

pub fn pistes(relatif: &str) -> Option<PathBuf> {
    match std::env::var_os("GNOYAU_PISTES") {
        None => {
            eprintln!("GNOYAU_PISTES absent : test sur « {relatif} » sauté");
            None
        }
        Some(racine) => {
            let p = PathBuf::from(racine).join(relatif);
            assert!(p.exists(), "donnée externe introuvable : {}", p.display());
            Some(p)
        }
    }
}
