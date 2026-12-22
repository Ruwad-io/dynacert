# Finite witnesses for noisy acquisition and one-read storage

An unknown vector has Euclidean norm at most one. After acquisition, any of
the listed unit linear queries must be answered with absolute error at most
`noise + excess`. Both terms are positive rationals with sum below one.
Errors on measurements are adversarial, each of magnitude at most `noise`.
Query addresses cannot depend on the data. A case stores one scalar or symbol.
All algorithms are deterministic.

```python
import dynacert
request = dict(task="search", noise="1/4", excess="1/64", symbols=256,
               directions=[[1,0],["4/5","3/5"],[0,1],["24/25","7/25"],[-1,0]])
out = dynacert.call("query_memory", request)
assert out["lower"] == dict(measurements=2, continuous=4, digital=3)
check = dict(request, task="check", certificate=out["certificate"])
assert dynacert.call("query_memory", check) == out
```

The same JSON works with Rust API `api::call` and `dynacert-call query_memory -`.
Use integers or rational strings, up to 96 bytes per string. At most 256
directions of common dimension 1 through 128 are accepted. The alphabet
size is a positive unsigned 64-bit integer.

## Lower bounds

Search scans directions in input order and proposes three packings.
Replay checks each nonempty list of zero-based indices pairwise and reports
its size. A larger packing may exist. Invalid witnesses are rejected.
For noise a, excess b, r = b/(1-a), and alphabet size K, the three
strict squared separation thresholds for 2 minus twice the absolute dot product are

* `measurements` uses 4(1-(a/(a+b))²). Fixed 1-Lipschitz sensors must
  distinguish opposite states just beyond the error radius. If two directions
  share a separating sensor, crossing their endpoints and using the Lipschitz
  bound yields the threshold by the parallelogram law. For adaptive linear
  measurements of norm at most one use the common all-zero transcript.
* `continuous` uses 4r² for one read of a continuous real cell, assuming
  a continuous noiseless transcript. On a circle of radius 1-a in the pair's
  plane, some antipodes share the cell value by continuity. The same trace
  tolerates shifts of size a in either query direction. The two projections
  of either antipode must thus be bounded by b. The smallest eigenvalue of
  the two-direction Gram matrix gives the threshold.
* `digital` uses 8K²r⁴ for a single K-symbol cell without continuity.
  The projected disk of radius 1-a has area π(1-a)² times the absolute sine
  between the queries. Each symbol covers a rectangle with sides at most 2b.
  Bounding π below by two yields the stated conservative threshold.
  If Kb < 1-a even one query is impossible, reported by `digital_impossible`.
  A false flag makes no feasibility claim.

These are mathematical implications under the stated model. The checker
verifies the finite geometry, not an external sensor implementation.

## Upper certificate for one linear estimator

```python
result = dynacert.call("query_memory", dict(task="estimate", noise="1/4",
    excess="1/64", directions=[[1,0],[1,0]], target=[1,0], weights=[2,-1]))
assert result["verdict"] == "not_concluded"
```

Here directions are measurement rows and target is a unit query.
The residual is target minus the weighted rows. Its norm plus noise times
the sum of absolute weights is the worst error for this estimator. The checker
tests the sign before squaring and returns the noise charge and squared residual.
An unsuccessful estimator says nothing about alternative policies.
