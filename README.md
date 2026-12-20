# dynacert

**A certified-computation kernel for dynamical systems, in Rust, with Python bindings.**

dynacert checks mathematical statements about differential equations and maps by computer, so that a "yes" is a
proof and not a numerical impression. It is the shared kernel of the *G theory* research programme (tube graphs,
isolating blocks, sign certificates).

## What it does

| Layer | Modules | Role |
|---|---|---|
| Arithmetic | `arith`, `poly`, `algebra` | outward-rounded `f64` intervals, exact GMP rationals, multivariate tensor polynomials |
| Sign certificates | `bernstein`, `verdict`, `simplex` | prove `p > 0` on a box or simplex mesh with Bernstein coefficients; three outcomes: **proved**, **not concluded**, **false** (with an exact witness) |
| Solvers (search only) | `lp` (HiGHS, Clarabel), `flow` (validated Taylor integrator) | find candidate certificates; the LP never proves anything, the exact judge does |
| Certificates | `slice`, `slice_u`, `graph`, `param_range`, `dulac`, `degenerate`, `nonexistence`, `scale`, `gluing`, `witness`, … | one module per kind of statement (tube slices, tube graphs, parameter ranges, limit cycle bounds, non-existence, …) |
| Interface | `api`, `input`, `legacy`, binaries `dynacert-*`, Python `dynacert` | one JSON entry point: `api::call(command, input)` |

Design rules (see [ARCHITECTURE.md](ARCHITECTURE.md)): one place per function; no hand-tuned settings (every
internal parameter follows a fixed rule and is reported); existing solvers are wrapped, never re-implemented; a
module replaces an older one only after an identical-output comparison.

## Quick start

Rust:

```rust
use serde_json::json;
let out = dynacert::api::call("lp", &json!({
    "n_rows": 3, "n_base": 2,
    "l": [[0, 0, 1.0], [1, 1, 1.0], [2, 0, -1.0], [2, 1, -1.0]],
    "psi": [0.0, 0.0, 0.0], "c": 0.0, "form": "margin"
}))?;
```

Python:

```bash
pip install maturin
maturin develop --release -m crates/dynacert_py/Cargo.toml
```

```python
import dynacert
print(dynacert.commands())
report = dynacert.call("lp", {
    "n_rows": 3, "n_base": 2,
    "l": [[0, 0, 1.0], [1, 1, 1.0], [2, 0, -1.0], [2, 1, -1.0]],
    "psi": [0.0, 0.0, 0.0], "c": 0.0, "form": "margin",
})
print(report["dual"])
```

Pass a dictionary to get Python data directly, or pass JSON text to get JSON text.
Use string keys, lists or tuples, finite numbers, booleans and `None`.
Where a command accepts rationals, pass exact inputs as strings such as `"1/3"`.
The binding releases the GIL while the Rust kernel runs.

A refused input raises `ValueError` (Python) or returns `Err` (Rust). It is never silently accepted.

Inputs written with the French names used before version 0.1.0 (commands, JSON keys, a few values) are still
accepted and translated on input by the `legacy` module; see [GLOSSARY.md](GLOSSARY.md). Outputs are English.

## Build requirements

- Rust ≥ 1.86 (stable), a C/C++ compiler, `cmake` (HiGHS) and `m4` (GMP, built from source by `gmp-mpfr-sys`).
- Linux and macOS are tested in CI. Windows is not supported yet (GMP build).

## Tests

```bash
cargo test --workspace            # unit and regression tests
DYNACERT_DATA=/path/to/data cargo test --workspace   # also runs tests on external research data
cargo bench -p dynacert             # medians of the benchmarks in crates/dynacert/benches
```

Tests that read external research data are skipped when `DYNACERT_DATA` is not set. That data is not in this
repository.

## En bref (français)

dynacert vérifie par ordinateur des énoncés sur des équations différentielles. Exemple : « ce système n'a aucun
cycle limite dans ce disque, pour tous les paramètres de ce pavé ». Un « oui » de dynacert est une preuve : il repose
sur une arithmétique exacte ou à arrondi dirigé, jamais sur un calcul flottant seul. Les solveurs (LP, intégrateur)
proposent des candidats ; un juge exact les vérifie. Les commentaires, la documentation et les
noms du code aussi.

## License

Apache-2.0. See [LICENSE](LICENSE) and [NOTICE](NOTICE).
Copyright 2026 Sameh Mohamed (Ruwad, Paris).
