# Adaptive inspection of a circuit trace

`gate_audit` looks for one violated equation in proposed gate values.
The gates form a finite deterministic acyclic Boolean circuit with fixed
inputs. The property under test is the existence of an execution
extending the reported bits. A violated equation disproves this property.
The search starts at a selected output. It can stop without a verdict.

§§§python
import dynacert

p = {
    "gates": [
        {"parents": [], "table": "1"},
        {"parents": [], "table": "1"},
        {"parents": [0, 1], "table": "0001"},
    ],
    "claims": "110",
}
r = dynacert.call("gate_audit", p)
assert r["verdict"] == "false"
assert r["certificate"] == {"gate": 2}
assert r["search"]["queries"][0] == 2

proof = dict(p, certificate=r["certificate"])
assert dynacert.call("gate_audit", proof)["rule_bit"] == 1
q = dynacert.call("gate_audit", dict(p, claims="???"))
assert q["search"]["next"] == 2
§§§

Rust and the CLI use `dynacert::api::call("gate_audit", &data)` and
`dynacert-call gate_audit -`. PyO3 delegates to the same API.

## Inputs and verdicts

* The nonempty `gates` array is in evaluation order. Each `parents` list has
  zero, one or two indices of earlier gates. Repeated indices are allowed.
  The `table` bit string has length two to the number of parents, starting
  at the all-zero tuple, most significant argument first. Constants use
  a single bit. This is the [gate_span](GATE_SPAN.md) gate format without
  affine forms.
* `claims` has one character per gate, `0`, `1` or `?` for an unreported bit.
  `output` is an optional zero-based index. It defaults to the last gate.
* `false` certifies a conflict. For replay, pass the returned `certificate`.
  The checker accepts any gate whose claimed bit differs from the value
  given by its table on the claimed arguments. All those bits must be
  present. It returns `claimed_bit` and `rule_bit`. An invalid certificate
  is refused. After format validation the checker needs at most three
  bits and the designated equation. It skips search and its diagnostics.
* `inconclusive` with `search.status = "request"` asks for the bit at
  `search.next`. Supply that bit and call again, preserving earlier answers.
  `output_matches` means the reported output agrees with the actual one.
  There may still be a local error elsewhere. Neither outcome certifies
  a complete trace. If the output is wrong and all bits are present the
  search always produces a conflict.
* `search.queries` lists the distinct reported bits inspected in order.
  `search.bound` bounds this count including a possible pending request.
  Diagnostics are informational. Only the local certificate is replayed.

## What the bound measures

Search first evaluates the entire given circuit and classifies gates
using their actual values. A discrepancy at a gate is the exclusive OR
of the reported and actual bits. For each gate, consider the discrepancy
a correct application of its rule would give as a function of its
arguments' discrepancies. Identical arguments always flip together.
The function vanishes at zero.

* In a split region, the function is the OR of a selected nonempty
  subset. Query a gate whose reachable region occupies between a quarter
  and three quarters of the current region. A discrepancy lets us move
  to that gate. An agreement permits removal of its region, retaining
  paths in case a hidden discrepancy there is encountered later.
  When one gate remains, either a region boundary has been reached,
  a local equation fails, or a retained path has opposite endpoint bits.
  Bisection on that path locates a false equation.
* In a follow region, the discrepancy forces a particular argument's
  discrepancy. Follow that path to its end. Agreement at the end yields
  a false equation by bisection. Otherwise continue at the next region.
* The remaining discrepancy functions are constant zero and exclusive OR.
  Inspect the arguments of the latter and continue at any discrepancy,
  or finish with a conflict. Each such gate counts as one region.

With `n` gates, let `r` be the maximum number of regions along any path
following the selected dependencies from the output. This is `search.runs`.
At most three balanced steps halve a nontrivial region or reduce it to one
vertex. Each path search costs at most `ceil(log2 n)` more probes.
Allowing for endpoints and the final check gives the upper bound
`min(n, 1 + r * (4 * ceil(log2 n) + 5))`.

The pivot search uses spanning subtrees for a lower bound and counts the
actual reachable vertices before accepting a pivot. If sharing makes the
cone too large it retries strictly inside that cone. No proposed bit is
read during this computation. Storage is linear in the explicit circuit.
The number of probes excludes reading the input format, computing the
actual values and traversing the graph. The algorithm can traverse many
edges for a single probe. It does not certify the time to generate any
succinct circuit or prove a lower bound on deciding a language.
