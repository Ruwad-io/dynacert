//! External data for the non-regression tests (research repository, outside this repository).
//! `GNOYAU_PISTES` gives the root folder. Unset: the test is skipped (CI). Set: a missing file makes
//! the test fail; it never passes vacuously.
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
