//! gnoyau : noyau de vérification de la théorie G (pistes/bibliotheque-g, voir ../ARCHITECTURE.md).
//!
//! Fait (v0.1, 19 déc. 2026) :
//! - `arith`     : intervalles f64 à arrondi dirigé et rationnels GMP, repris de perf/verif_rs ;
//! - `poly`      : polynômes tensoriels à m variables, substitution affine ;
//! - `bernstein` : coefficients de Bernstein sur une boîte (tranches de tubes en coordonnées (t, y), THEORIE-G §2.1) ;
//! - `verdict`   : trois issues, subdivision parallèle, secours exact cellule par cellule.
//!
//! À venir (voir ARCHITECTURE.md §4) : simplexes (portage de verif_rs), recherche LP (HiGHS), tubes et jonctions,
//! graphe de tubes, Koopman (fil K), Morse discrète (fil M), Galerkin + queue, Newton–Kantorovich.
pub mod algebre;
pub mod analyse;
pub mod api;
pub mod arith;
pub mod bernstein;
pub mod cones_cubes;
pub mod cones_torsion;
pub mod degenere;
pub mod dulac;
pub mod echelle;
pub mod entree;
pub mod flot;
pub mod fourier;
pub mod graphe;
pub mod lean_emul;
pub mod lp;
pub mod mh_flot;
pub mod nonexistence;
pub mod persistance;
pub mod plage;
pub mod poly;
pub mod recollement;
pub mod regimes;
pub mod seuils_edp;
pub mod simplexe;
pub mod temoin;
pub mod tranche;
pub mod tranche_u;
pub mod verdict;

pub use arith::{Iv, Num};
pub use poly::{Boite, Poly};
pub use verdict::{positif, positif_auto, Issue};
