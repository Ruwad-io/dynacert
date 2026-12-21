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
one JSON report: `dynacert-call <command> <input.json>`. Reports are deterministic, except the timing field
`seconds`, which a comparison must ignore.

## Papers and commits

| Paper | Commit | Commands | Replay |
|---|---|---|---|
| *A lower bound for topological entropy in classical homogeneous SU(2) Yang–Mills mechanics* (YM) | `a7f1c844d1b39f8462a8f85f8ae7a63191d6e495` | `return_cover` | `code/run_all.sh` of the paper |
| *Six limit cycles in a box of planar cubic vector fields* (Q03) | `f9d82cadb13487d27a153455a9898dd0704e37d1` | `section`, `separatrix_loop`, `return_branch`, `return_count`, `polar_barrier`, `cubic_frame`, `origin_slope`, `equilibrium_indices` | `cases.txt` and the loop in the review README |
| *Two entropy bounds from a tube graph for the Lorenz flow at r = 18* (P5) | `f9d82cadb13487d27a153455a9898dd0704e37d1` | library use (`analysis`, `input`, `legacy`) | `replay.sh` of the review tree |
| *From dynamical covers to certified averages* (GR-O) | `a07f568` | `graph_lift`, `transition_bound` | `examples/*.json` with the `.out` files |
| *Which experiments suffice for safe control?* (GR-suite) | `89ee925` or later | `mode_probe`, `entropy_probe`, `sofic_entropy` | `examples/*.json` with the `.out` files |

The JSON interface of each command is kept stable (see [ARCHITECTURE.md](ARCHITECTURE.md) §3), so a later commit
should accept the same inputs. The pinned commit stays the reference: replay with it before reporting a difference.

## What a replay proves

A `"proved"` outcome (or `"proved": true`) comes from the exact judge of the command: rational arithmetic or
outward-rounded intervals, applied to the certificate stored in the input. The floating-point solvers (LP,
integrator) are only used to *find* certificates; a replay re-runs the judge on the stored certificate.

The references of the form `THEORIE-…` or `§…` in the module documentation point to the author's research notes,
which are not public. Each paper states the theorems it uses, and the module documentation states what its judge
checks.
