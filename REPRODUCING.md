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
| *A lower bound for topological entropy in classical homogeneous SU(2) Yang–Mills mechanics* (YM) | `a3e33dd7464bdda85bb41cf8605a44f6ec03f910` | `return_cover` | `code/run_all.sh` of the paper |
| *Global classification of limit cycles in planar three-reaction quadratic mass-action systems* (R) | the commit that merges `shooting` (21 December 2026); the draft cites the private `c4a7c5e` | binary `dynacert-shooting` | `code/replay.sh` of the paper, with `DYNACERT_SHOOTING` set |
| *Six limit cycles in a box of planar cubic vector fields* (Q03) | `59c6add61a2931dfa03cfbf19d42c4830bc71a06` | `section`, `separatrix_loop`, `return_branch`, `return_count`, `polar_barrier`, `cubic_frame`, `origin_slope`, `equilibrium_indices` | `cases.txt` and the loop in the review README |
| *Two entropy bounds from a tube graph for the Lorenz flow at r = 18* (P5) | `59c6add61a2931dfa03cfbf19d42c4830bc71a06` | library use (`analysis`, `input`, `legacy`) | `replay.sh` of the review tree |
| *From dynamical covers to certified averages* (GR-O) | `6a675ba` | `graph_lift`, `transition_bound` | `examples/*.json` with the `.out` files |
| *Which experiments suffice for safe control?* (GR-suite) | `93e88ea` or later | `mode_probe`, `entropy_probe`, `sofic_entropy` | `examples/*.json` with the `.out` files |

The JSON interface of each command is kept stable (see [ARCHITECTURE.md](ARCHITECTURE.md) §3), so a later commit
should accept the same inputs. The pinned commit stays the reference: replay with it before reporting a difference.

The history was rewritten once, on 21 December 2026, to correct the author address of three commits; trees did not
change. Drafts written before that date cite the old identifiers: `a7f1c844` is now `a3e33dd7`, `f9d82ca` is
`59c6add6`, `a07f568` is `6a675ba`, `89ee925` is `93e88ea`. Each pair has the same source tree.

## What a replay proves

A `"proved"` outcome (or `"proved": true`) comes from the exact judge of the command: rational arithmetic or
outward-rounded intervals, applied to the certificate stored in the input. The floating-point solvers (LP,
integrator) are only used to *find* certificates; a replay re-runs the judge on the stored certificate.

The references of the form `THEORIE-…` or `§…` in the module documentation point to the author's research notes,
which are not public. Each paper states the theorems it uses, and the module documentation states what its judge
checks.
