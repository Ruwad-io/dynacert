# gnoyau

**A certified-computation kernel for dynamical systems, in Rust, with Python bindings.**

gnoyau checks mathematical statements about differential equations and maps by computer, so that a "yes" is a
proof and not a numerical impression. It is the shared kernel of the *G theory* research programme (tube graphs,
isolating blocks, sign certificates).

## What it does

| Layer | Modules | Role |
|---|---|---|
| Arithmetic | `arith`, `poly`, `algebre` | outward-rounded `f64` intervals, exact GMP rationals, multivariate tensor polynomials |
| Sign certificates | `bernstein`, `verdict`, `simplexe` | prove `p > 0` on a box or simplex mesh with Bernstein coefficients; three outcomes: **proved**, **not concluded**, **false** (with an exact witness) |
| Solvers (search only) | `lp` (HiGHS, Clarabel), `flot` (validated Taylor integrator) | find candidate certificates; the LP never proves anything, the exact judge does |
| Certificates | `tranche`, `tranche_u`, `graphe`, `plage`, `dulac`, `degenere`, `nonexistence`, `echelle`, `recollement`, `temoin`, … | one module per kind of statement (tube slices, tube graphs, parameter ranges, limit cycle bounds, non-existence, …) |
| Interface | `api`, `entree`, binaries `g*`, Python `gnoyau_py` | one JSON entry point: `api::appeler(command, input)` |

Design rules (see [ARCHITECTURE.md](ARCHITECTURE.md)): one place per function; no hand-tuned settings (every
internal parameter follows a fixed rule and is reported); existing solvers are wrapped, never re-implemented; a
module replaces an older one only after an identical-output comparison.

## Quick start

Rust:

```rust
use serde_json::json;
let out = gnoyau::api::appeler("lp", &json!({
    "n_lignes": 3, "n_base": 2,
    "l": [[0, 0, 1.0], [1, 1, 1.0], [2, 0, -1.0], [2, 1, -1.0]],
    "psi": [0.0, 0.0, 0.0], "c": 0.0, "forme": "marge"
}))?;
```

Python:

```bash
pip install maturin
maturin develop --release -m crates/gnoyau_py/Cargo.toml
```

```python
import json, gnoyau_py
print(gnoyau_py.commandes())
r = json.loads(gnoyau_py.appeler("lp", json.dumps({...})))
```

A refused input raises `ValueError` (Python) or returns `Err` (Rust). It is never silently accepted.

## Build requirements

- Rust ≥ 1.86 (stable), a C/C++ compiler, `cmake` (HiGHS) and `m4` (GMP, built from source by `gmp-mpfr-sys`).
- Linux and macOS are tested in CI. Windows is not supported yet (GMP build).

## Tests

```bash
cargo test --workspace            # unit and regression tests
GNOYAU_PISTES=/path/to/data cargo test --workspace   # also runs tests on external research data
cargo bench -p gnoyau             # medians of the benchmarks in crates/gnoyau/benches
```

Tests that read external research data are skipped when `GNOYAU_PISTES` is not set. That data is not in this
repository.

## En bref (français)

gnoyau vérifie par ordinateur des énoncés sur des équations différentielles. Exemple : « ce système n'a aucun
cycle limite dans ce disque, pour tous les paramètres de ce pavé ». Un « oui » de gnoyau est une preuve : il repose
sur une arithmétique exacte ou à arrondi dirigé, jamais sur un calcul flottant seul. Les solveurs (LP, intégrateur)
proposent des candidats ; un juge exact les vérifie. Les commentaires et la documentation sont en anglais ; les
noms du code sont encore en français.

## License

Apache-2.0. See [LICENSE](LICENSE) and [NOTICE](NOTICE).
Copyright 2026 Sameh Mohamed (Ruwad, Paris).
