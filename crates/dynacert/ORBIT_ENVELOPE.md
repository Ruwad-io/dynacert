# A single certificate for all readouts of a three-state orbit

Rust command `dynacert::api::call("orbit_envelope", &input)`, also exposed through PyO3.

A word of zero or more letters acts from left to right on a probability row. For each column `f`, bound the supremum of `prior M_word f` over **all finite words of arbitrary length**, including the empty word. The controller sees no hidden state. An optimal finite word need not exist.

```python
import dynacert

d = dict(prior=[1, 0, 0], tolerance="1/1000",
         letters=[[["1/2", "1/2", 0], [0, 1, 0], [0, 0, 1]]])
r = dynacert.call("orbit_envelope", d)
assert r["verdict"] == "within_tolerance"
d["certificate"] = r["certificate"]
d["readouts"] = [[0, 1, 0], [-1, 2, -3]]
q = dynacert.call("orbit_envelope", d)
assert "search" not in q
assert q["answers"][0]["upper"] == "1"
assert q["answers"][1]["upper"] == "2"
```

All inputs use integers or rational strings. Letters are 3 by 3 row-stochastic matrices and the prior has three entries. A letter index starts at zero. Readouts are optional triples of arbitrary signed rationals. A tolerance in [0,1] measures error per unit of oscillation. The optional certificate replaces discovery by independent exact replay on the supplied data. Replay checks all its inequalities, even if the only requested readout is constant.

## Meaning of the result

For every column f, each answer gives a word with score lower and an upper bound for **every** word. The width is at most `gap * (max(f)-min(f))`. The gap is uniform over all columns, including unsubmitted ones.

- `exact` means the table has gap zero. The library then attains all optima.
- `within_tolerance` means the positive gap meets the requested tolerance.
- `bounded` means that verified bounds are available and the requested accuracy is unresolved. A positive gap may simply reflect loose upper bounds.
- Invalid data and invalid certificates are errors. No solver tolerance enters the checker.

The gap witness records an order and middle coordinate realizing the largest difference between the two certified functions. The result gives no decision of exact attainability when its gap is positive.

## Certificate format and proof

`words` is a nonempty array of arrays of letter indices. Their replay yields the lower function, the maximum of the word scores. `grid` lists strictly increasing rational numbers from 0 to 1. In each lexicographic permutation (lo, mid, hi) of (0, 1, 2) the direction v(t) puts 0, t and 1 in these positions. A single upper value is stored for each distinct direction. The `heights` array has the following order.

1. The three indicator columns in index order.
2. Their complements in the same order.
3. For each permutation, the strictly interior grid points in increasing order.

Let U be the piecewise linear interpolation of heights on each side. Extend it to columns f by adding min(f) and multiplying the normalized value by max(f)−min(f). On constant columns U equals the constant. Check at each grid direction v that

    prior v ≤ U(v)
    U(M v) ≤ U(v) for every letter M.

Every probability row satisfying the grid inequalities satisfies the upper bound on all columns, by linearity inside each interval and preservation of constants. Each letter sends such a row to another such row. Induction therefore proves the upper bound, without assuming convexity of U. On each side the lower function is the upper envelope of finitely many lines. The largest upper minus lower difference occurs at a grid knot or a change of maximizing line. Replay finds those points by rational arithmetic.

## Scope of search

Only the initial model and tolerance influence discovery. A capped traversal propagates the vertices of the finite reachable hull and retains replayable words. First try its intrinsic changes of maximizing line. At tolerance zero no extra grids are generated. For positive tolerances discovery may try two-scale grids whose boundary intervals have length d and whose interior step is d cubed. On each grid the search tries the sampled heights, then a linear program in the shared Clarabel backend. It attempts rational reconstruction and a uniform upward correction only when supported by a strict loss of oscillation. All returned tables are checked again after serialization. The number of linear programs and forward transitions are reported separately.

This is a capped search. The `limits` field states the resource limits for proposed and submitted proofs. In particular at most 24 letters, 128 queries, 384 words, 64 symbols per word and 387 knots are supported. The common transition denominator is limited to 128 bits. Transition and prior strings have at most 64 bytes, other rational strings at most 512 bytes. The guard on forward steps only limits discovery. For every admitted model the constant upper table one and the empty word alone give initial valid bounds.

A theorem about arbitrarily fine certificates and exhaustive rational search does not supply a time guarantee or guarantee successful reconstruction by this solver. Rust replay uses exact rational arithmetic. It does not invoke Lean.
