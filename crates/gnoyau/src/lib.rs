//! gnoyau: verification kernel of the G theory (see ARCHITECTURE.md at the repository root).
//!
//! Contents:
//! - `arith`     : outward-rounded f64 intervals and exact GMP rationals;
//! - `poly`      : tensor polynomials in m variables, affine substitution;
//! - `bernstein` : Bernstein coefficients on a box (tube slices in (t, y) coordinates, THEORIE-G §2.1);
//! - `verdict`   : three outcomes, parallel subdivision, exact fallback cell by cell.
//!
//! See ARCHITECTURE.md for the layers (judges, search, certificates, interface) and the module list.
//! The JSON entry point for every command is `api::appeler`.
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
pub mod mh_cellules;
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
