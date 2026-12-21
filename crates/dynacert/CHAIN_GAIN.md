# Exact diagonal selection on one chain

For a real symmetric tridiagonal matrix, choose the fewest diagonal sites at which to add a common nonnegative gain to make the matrix positive semidefinite. Only the squares of the off-diagonal entries matter. The same minimum holds for individual increments between zero and the gain, by monotonicity.

Use `dynacert::api::call("chain_gain", &request)` in Rust or the shared Python gateway.

```python
import dynacert

request = dict(task="search", diagonal=[0, 1], links_squared=[1], gain=1)
result = dynacert.call("chain_gain", request)
assert result["minimum"] == 1
assert result["certificate"]["selected"] == [0]
request.update(task="verify", certificate=result["certificate"])
assert dynacert.call("chain_gain", request) == result
```

Supply 1 to 256 diagonal entries, one fewer nonnegative squared links and a nonnegative gain. Coefficients are signed 64-bit JSON integers or exact decimal integer or fraction strings of at most 160 bytes, with optional leading minus and positive denominator. Indices start at zero. Unknown fields, floats and malformed certificates are errors.

## What is checked

The exact Schur pivot is the new diagonal minus the incoming squared link divided by the last pivot. A zero link starts a new block. A negative pivot fails. A zero pivot is allowed at a block end only, since a nonzero outgoing link would give a negative two-by-two determinant after elimination.

* `optimal` returns `minimum` and a certificate with strictly increasing `selected` indices and `choices`. The checker first tests the selected chain directly. It then verifies a proof of minimality. At row i, character j describes a prefix of i+1 sites with exactly j increments. A dot means no viable prefix. A zero or one means the last site was left alone or incremented. Each representative must exist and dominate both possible incoming pivots, with ties allowed. The pivot map is nondecreasing on admissible predecessors, so induction gives the largest possible pivot for every reachable budget. All smaller final budgets must be absent. The checker accepts any optimal selection with a valid proof.
* `impossible` contains `certificate.blocked_at`, the first failing pivot even after increasing every diagonal entry. Decreasing any of those gains cannot restore positive semidefiniteness.

Search and verification take quadratically many rational operations and use a quadratic number of certificate characters. This does not bound the bit cost of a rational operation. Verification does not run the search. No strict positivity or stability of a differential equation follows from this finite test alone. See `tests/ns_modes.rs` for the use of separate necessary and sufficient finite comparisons.
