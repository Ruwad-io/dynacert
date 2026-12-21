# Joint communication, action and checking rates

A message from an encoder with perfect initial information chooses a
whole control word for a deterministic plant. On the Euclidean unit
ball each mode j applies a diagonal matrix A_j and a translation.
Translations up to the largest matrix norm are free. The plant must
remain in the ball at every step. The same mode runs a second compact
system for v_j discrete steps, revealing its v_j successive output
symbols along with the plant state. All initial pairs are possible.

For each message the verifier must certify a bound on the supremum of
any unknown 1-Lipschitz observable of a possible output block in the max
metric. Charge the logarithm of the number of point queries per step
after receiving this message. The encoder does not know the observable.
This is the closed asymptotic region, first long blocks, then fine
accuracy. The command prices communication, without claiming detection
of the state or construction of the physical plant.

```python
import dynacert

d = dict(task="search", budget="1/2", checking_rate="1/2",
         modes=[dict(gains=[1], entropy=2, cost=0),
                dict(gains=[-1], entropy=0, cost=1)])
r = dynacert.call("switch_rate", d)
assert r["verdict"] == "exact" and r["lower"] == "1/2"
assert dynacert.call("switch_rate", dict(d, task="verify",
                                        certificate=r["certificate"])) == r
```

Use one common log base. In bits, gains are log2 of absolute diagonal
entries (not raw multipliers). The example switches between 2 and
1/2, while a full four-symbol shift advances once or pauses.
Entropy p_j is v_j times the observed entropy of the second system,
supplied by the caller. The command verifies no dynamical assumptions.
A finite collection of rational nonnegative p_j can always be realized
by an appropriate common speed unit and an observed system of that entropy.

## Exact judge

Use 1 to 256 modes, each with the same number of gains from 1 to 128.
The mode costs c, entropies p, average budget D and checking rate S
are nonnegative. At least one mode has zero cost. Scalars are signed
integers or rational strings up to 128 bytes. Write r_j for the row of
gains with p_j - S appended. For feasible nonnegative weights summing
to one with average cost at most D, an upper bound is

    sum_i max(0, sum_j weights_j r_ji).

For prices y in the unit cube (including the last coordinate) and
lambda ≥ 0 a lower bound is

    max(0, min_j [dot(r_j, y) + lambda (c_j - D)]).

The inequality follows by averaging and bounding each priced coordinate
by its positive part. The LP identity with the optimal communication
rate uses a separate mathematical theorem on periodic mode schedules.
These bounds alone apply to the displayed finite convex optimization.

Search uses the shared margin LP with a unit box and no box doubling.
Prices are affine rescalings of the solver variables. With B the largest
row 1-norm, lambda can be capped at 2 B / min positive cost, because
above that price a zero-cost row attains the minimum and increasing
lambda never improves the objective. Zero-gain and all-free cases are
covered separately. The solver proposes prices and mixing weights.
Rational reconstruction reuses the existing continued-fraction helper.
If needed, normalize weights and mix with a free mode to enforce budget.
The fallback is a feasible free mode and a zero lower bound.

Verification calls no solver. It accepts any feasible witness, computes
both endpoints by GMP rationals and returns `exact` at equality,
`bounded` otherwise. Any updated witness is checked on its own merits.
There is no assertion of a polynomial algorithm for general matrices or
an attainable finite optimum at the boundary of the closed region.
