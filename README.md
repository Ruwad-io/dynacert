# dynacert

**A certified-computation kernel for dynamical systems, in Rust, with Python bindings.**

dynacert checks mathematical statements about differential equations and maps by computer, so that a "yes" is a
proof and not a numerical impression. It is the shared kernel of the *G theory* research programme (tube graphs,
isolating blocks, sign certificates), and it is written to be used on any polynomial system, not only those.

- **Fast**: the kernel is Rust (interval and GMP arithmetic, Bernstein bounds, a validated Taylor integrator,
  HiGHS and Clarabel for the searches), parallel with rayon.
- **Simple to use**: one function, `dynacert.call(command, data)`, in Python, Rust and on the command line.
- **Trustworthy**: solvers only propose; every "proved" goes through an exact or outward-rounded judge.

| Start here | |
|---|---|
| [examples/quickstart.py](examples/quickstart.py) | three short proofs in Python: positivity on a box, no periodic orbit, a refused false claim |
| [docs/COMMANDS.md](docs/COMMANDS.md) | every command, what it proves, where its input format is documented and tested |
| [REPRODUCING.md](REPRODUCING.md) | how to replay the certificates of the papers that use dynacert |
| [ARCHITECTURE.md](ARCHITECTURE.md) | layers, rules, how to add a command |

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

See [scalar barriers and cycle thresholds](SHOOTING.md) for a complete search and replay example.

## Quick start

Rust (`Cargo.toml`: `dynacert = { git = "https://github.com/Ruwad-io/dynacert", tag = "v0.1.0" }`):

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
pip install "git+https://github.com/Ruwad-io/dynacert#subdirectory=crates/dynacert_py"
# or, from a clone of this repository:
pip install ./crates/dynacert_py
```

The first install compiles the Rust kernel (a few minutes; see [Build requirements](#build-requirements)).

Docker (no Rust toolchain needed; `linux/amd64` and `linux/arm64`):

```bash
docker run --rm ghcr.io/ruwad-io/dynacert                                   # runs examples/quickstart.py
docker run --rm -v "$PWD:/work" ghcr.io/ruwad-io/dynacert dynacert-call min input.json
docker run --rm -it ghcr.io/ruwad-io/dynacert python                         # then: import dynacert
```

The image holds every `dynacert-*` binary and the Python module. Tags: `latest` and `0.1.0` for releases, `edge`
for the current `main`. Build it yourself with `docker build -t dynacert .` from the repository root.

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

## Exact bounds and almost sure convergence

The same commands work in Rust via `api::call`, the generic CLI and PyO3.

```python
import dynacert
data = {"task": "search", "slope": 2, "samples": [[[0], [1], -1], [[1], [0], 2]]}
report = dynacert.call("transition_bound", data)
assert report["certificate"]["value"] == "1/2"
data.update(task="verify", certificate=report["certificate"])
assert dynacert.call("transition_bound", data) == report

game = {"kind": "cost", "strategies": [2, 2], "steps": [40, 34],
        "payoffs": [["1/2", "1/4", "7/20", "7/10"], ["1/2", "7/20", "1/4", "7/10"]]}
assert dynacert.call("mwu_basins", {"game": game})["exceptional_graph"] == "increasing"
```

`transition_bound` maximizes the minimum of cost + g(start) − g(end) over functions of at most the given
Lipschitz slope in the maximum norm. Rows are [start, end, cost]. The judge checks all potential inequalities
and a matching cycle of row indices in exact arithmetic. The answer applies only to these finite transitions.
Transfer to a continuum needs a coverage proof and an error bound. A negative value rules out this certificate under the stated budgets.
Optionally set `oscillation` to a nonnegative rational B. The charge between rows becomes
min(slope × distance, B), exactly imposing sup g − inf g ≤ B. If `rate` is specified, each row must be
[start, end, total reward, positive duration]. Its cost is total reward minus rate × duration.
The reported value is then the optimal surplus per row. Its sign tests the requested physical rate.
For example, with slope 3, rate 1 and rows [[[0],[1],1,2],[[1],[0],2,1]], oscillation 1 gives
contact, whereas 3/4 gives −1/4. The potential array contains graph labels s. Reconstruct g at x as
max over rows j of s[j] minus the capped charge from x to start[j]. Search uses the existing Karp table, cubic time and quadratic storage in the row count.

`mwu_basins` checks the four strict response gaps for simultaneous exponential multiplicative weights in a
two-player two-action game. Profile order is 00, 01, 10, 11 for both players. For each fixed game in the
input box and positive constant steps, strict coordination or anti-coordination implies convergence to one
of two pure profiles for every initial distribution absolutely continuous with respect to area, almost surely.
The exceptional profiles form a monotone graph. Inconclusive signs do not disprove convergence. This command
makes no entropy claim. Use `learning_cover` separately to verify a proposed symbolic covering.

## Discrete first passage

For a finite line of states from 0 to L, give each edge's two transition probabilities.
Entry i describes the jump from i to i+1 in `forward` and from i+1 to i in
`backward`. Both entries must be strictly positive. Each row's unused probability
is a self-loop. Use exact fractions as strings.

```python
import dynacert
report = dynacert.call("birth_death", {"forward": ["1/2", "1/2"], "backward": ["1/4", "1/4"]})
assert report["mean_from_left"] == "5"
assert report["mass_right"] == "4/7"
```

The two means count steps to first reach the opposite endpoint. The two
masses are stationary probabilities. The monotonicity flag concerns the
one-step transition rows. Any reduction from a larger state space requires
a separate justification.

## Ordered offers on a line

`ordered_passage` bounds the probability of reaching a level for a fixed signal
sequence. Use the level stopped at the target for a first visit. The caller
must verify the transition assumptions for every history at the two ends of
each edge. A transition can use only a currently signalled edge. Edges with
the same signal must be disjoint. A signal absent from the edge list is idle.
The transition probabilities in the two directions have respective lower
and upper bounds whose sum must be at most one. The state may move by at
most one level in a step.

```python
import dynacert
case = {"edges": [{"signal": 1, "rise_min": "1/4", "fall_max": "1/2"},
                  {"signal": 0, "rise_min": "1/2", "fall_max": 0}],
        "signals": [1, 0, 1]}
assert dynacert.call("ordered_passage", case)["tail_lower_bounds"] == ["5/16", "1/8"]
```

The list starts at level 1. Its fractions are exact lower bounds, potentially
loose even on a Markov chain. The conditional bounds generally fail if the
signal word is selected after observing the process.

## Delayed passage on a line

`delayed_passage` computes rational first-hit lower bounds when a block of
physical trials cannot affect either the current or the next signal word.
At positive level j, the next word offers at least one downward step with
conditional probability at least `next_nonempty`. Count offers relative to
the current level. The same word's downward count is complemented one level
below. Conditional on the two words, a retained block can wait with probability
at least `wait` or descend once with probability at least `isolated` times the
offer count times `accept[j-1]`. The other paths receive a lower bound of zero.
These conditions, including their validity after every retained transition,
must be established separately. The target is level zero.

```python
import dynacert
case = {"width": 3, "blocks": 2, "wait": "1/4", "isolated": "1/8",
        "next_nonempty": "1/2", "accept": [1]}
z = dynacert.call("delayed_passage", case)
assert z["offers"] == [0, 1, 2, 3]
assert z["lower_bounds"][1] == ["1/64", "9/64", "17/64", "25/64"]
```

The columns always correspond to 0, 1, width minus one and width. Some
coincide for short words. The four-column recurrence uses a linear number
of rational operations in the product of the number of blocks and levels.
It does not scale with the logarithm of the number of blocks.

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
proposent des candidats ; un juge exact les vérifie. Le code, les commentaires et la documentation sont en anglais.

## License

Apache-2.0. See [LICENSE](LICENSE) and [NOTICE](NOTICE).
Copyright 2026 Sameh Mohamed (Ruwad, Paris).
