# Reproducing the certificates of the papers

Each paper that relies on dynacert names one commit of this repository. Its inputs and expected outputs ship with
the paper (its archive or its code folder), not here: this repository holds the verifier only.

## Build the verifier at the pinned commit

```bash
git clone https://github.com/Ruwad-io/dynacert.git
cd dynacert
git checkout <commit named by the paper>
cargo build --locked --release -p dynacert --bin dynacert-call
export PATH="$PWD/target/release:$PATH"
```

`--locked` uses the `Cargo.lock` of that commit, so every dependency has the version the paper used. Build
requirements are listed in [README.md](README.md#build-requirements).

Then run the replay script or the commands given in the paper's README. Each command reads one JSON file and prints
one JSON report: `dynacert-call <command> <input.json>`. The exact parts of a report (verdicts, certificates,
rationals) are reproducible. The timing field `seconds` is not, and floating-point summaries (for example an entropy
bound printed as a float) may differ in the last digits between builds; compare them with a tolerance.

## Papers and commits

| Paper | Commit | Commands | Replay |
|---|---|---|---|
| *A lower bound for topological entropy in classical homogeneous SU(2) Yang–Mills mechanics* (YM) | `37947cc01c16a33ad2f2c2bc5a32516c7dffaaac` | `return_cover` | `code/run_all.sh` of the paper |
| *Global classification of limit cycles in planar three-reaction quadratic mass-action systems* (R) | tag `v0.1.0` | binary `dynacert-shooting` | `code/replay.sh` of the paper, with `DYNACERT_SHOOTING` set |
| *Six limit cycles in a box of planar cubic vector fields* (Q03) | `3a028c69ad0ee350bc8140fe354a570e654c0eef` | `section`, `separatrix_loop`, `return_branch`, `return_count`, `polar_barrier`, `cubic_frame`, `origin_slope`, `equilibrium_indices` | `cases.txt` and the loop in the review README |
| *Two entropy bounds from a tube graph for the Lorenz flow at r = 18* (P5) | `3a028c69ad0ee350bc8140fe354a570e654c0eef` | library use (`analysis`, `input`, `legacy`) | `replay.sh` of the review tree |
| *From dynamical covers to certified averages* (GR-O) | `46efaf8` | `graph_lift`, `transition_bound` | `examples/*.json` with the `.out` files |
| *Which experiments suffice for safe control?* (GR-suite) | `a2e714a` or later | `mode_probe`, `entropy_probe`, `sofic_entropy` | `examples/*.json` with the `.out` files |

The JSON interface of each command is kept stable (see [ARCHITECTURE.md](ARCHITECTURE.md) §3), so a later commit
should accept the same inputs. The pinned commit stays the reference: replay with it before reporting a difference.

## Commit numbers before 25 December 2026

The history of this repository was rewritten on 25 December 2026. The files of every commit are unchanged; only the
commit numbers differ. Texts published before that date cite the old numbers. Use the new ones:

| Old commit | New commit |
|---|---|
| `a3e33dd` | `37947cc01c16a33ad2f2c2bc5a32516c7dffaaac` |
| `59c6add` | `3a028c69ad0ee350bc8140fe354a570e654c0eef` |
| `628139b` (tag `v0.1.0`) | `4e24aa08e382c5d2ed9644e349ed8662d0b1ced8` |
| `6a675ba` | `46efaf8bf6a32e56c7593d8b75407a0144293f6b` |
| `93e88ea` | `a2e714aecc0ef040ac57f5320562ec3fbe5d9d7f` |

## What a replay proves

A `"proved"` outcome (or `"proved": true`) comes from the exact judge of the command: rational arithmetic or
outward-rounded intervals, applied to the certificate stored in the input. The floating-point solvers (LP,
integrator) are only used to *find* certificates; a replay re-runs the judge on the stored certificate.

The references of the form `THEORIE-…` or `§…` in the module documentation point to the author's research notes,
which are not public. Each paper states the theorems it uses, and the module documentation states what its judge
checks.
