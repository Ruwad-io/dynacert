//! dynacert: verification kernel of the G theory (see ARCHITECTURE.md at the repository root).
//!
//! Contents:
//! - `arith`     : outward-rounded f64 intervals and exact GMP rationals;
//! - `poly`      : tensor polynomials in m variables, affine substitution;
//! - `bernstein` : Bernstein coefficients on a box (tube slices in (t, y) coordinates, THEORIE-G §2.1);
//! - `verdict`   : three outcomes, parallel subdivision, exact fallback cell by cell.
//!
//! See ARCHITECTURE.md for the layers (judges, search, certificates, interface) and the module list.
//! The JSON entry point for every command is `api::call`.
pub mod algcert;
pub mod algebra;
pub mod analysis;
pub mod api;
pub mod arith;
pub mod bernstein;
pub mod birth_death;
pub mod cad2;
pub mod cube_cones;
pub mod degenerate;
pub mod disjunction;
pub mod dulac;
pub mod ellipsoid;
pub mod exclusion;
pub mod flow;
pub mod focal;
pub mod fourier;
pub mod gluing;
pub mod graph;
pub mod grid_matpower;
pub mod grid_transient;
pub mod input;
pub mod lean_emul;
pub mod learning_cover;
pub mod legacy;
pub mod lienard;
pub mod lp;
pub mod mh_cells;
pub mod mh_flow;
pub mod nonexistence;
pub mod orbits;
pub mod param_range;
pub mod passage;
pub mod pde_thresholds;
pub mod persistence;
pub mod poly;
pub mod poly_cover;
pub mod regimes;
pub mod return_cover;
pub mod scale;
pub mod separatrix;
pub mod sh_cells;
pub mod sh_cones;
pub mod shooting;
pub mod simplex;
pub mod slice;
pub mod slice_u;
pub mod stage3;
pub mod toric_dulac;
pub mod torus_free;
pub mod tubes;
pub mod twist_cones;
pub mod verdict;
pub mod walls;
pub mod witness;

pub use arith::{Iv, Num};
pub use poly::{BoxDomain, Poly};
pub use verdict::{positive, positive_auto, Issue};
