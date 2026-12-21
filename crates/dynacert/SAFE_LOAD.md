# Safe feedback before a fold

The `safe_load` command evaluates a reading budget for a **specified model**.
It also updates a conservative parameter interval after one hold.
All three tasks use the same Rust entry point through `dynacert::api::call`
and Python `dynacert.call`.

## Contract

A fixed unknown gain lies in `[lower, upper]`, with positive endpoints.
Write m for `margin` in (0,1) and c = 1 - m². Every probing and deployment
load u must satisfy 0 ≤ θ u ≤ c for every surviving θ. The driven equations are

    x' = 1 - θ u - x²       x(0) = 1
    v' = 2 - 2 x v          v(0) = 1

Here v is the variance of a centred Ornstein–Uhlenbeck fluctuation
with damping x and diffusion amplitude √2. Reports are values of v with
absolute error at most `noise` ≥ 0, including equality. There is no reset.
A single sample of the fluctuation does not supply such an oracle.
The score is θ p / c for a final constant deployment p. Time is free.
The open-loop comparator is safe for the entire prior throughout probing.

## Usage

```python
import dynacert

base = dict(lower=1, upper=3, margin="1/2", noise="1/10", hold=16)
budget = dict(**base, readings=8)
r = dynacert.call("safe_load", dict(**budget, task="search"))
assert r["limit"] == "224/243"
check = dict(**budget, task="verify", certificate=r["certificate"])
assert dynacert.call("safe_load", check) == r
update = dynacert.call("safe_load", dict(**base, task="advance", report="6/5"))
```

Use integers or rational strings up to 4096 characters and an integer
reading count from 0 to 1024. The duration `hold` must be positive.
Treat the recomputed output of verification as authoritative. Verification
rejects invalid adjacent squares and malformed witnesses. A witness may
serve several instances if their required root digits coincide.

* `supremum` brackets the optimal guaranteed fraction with arbitrary finite waits.
  Attainment at finite time need not hold. `limit` is the exact supremum over
  all reading counts. `open_loop` brackets the value for prior-safe fixed probes
  with at least one reading and is null for zero readings.
* `hold_guarantee` is a lower bound using the prescribed duration per reading.
  `initial_load` is c divided by the current upper endpoint.
* `advance` assumes that this load was applied for the specified duration.
  It returns outer endpoints, the applied and next safe loads and a guaranteed
  fraction. Reuse the endpoints in the next request. An empty enclosure is
  an error. A nonempty enclosure alone does not prove a report reachable.
  For very long sequences callers may round the lower endpoint down and
  the upper endpoint up within the original prior to limit input growth.
  Such extra widening requires separately accounting for the loss of score.

## Why these bounds hold

At a given surviving interval [A,B], write z = A/B and g(z) = 1/√(1-cz).
Define d(z) = min(1, (1 - 1/(g(z)+2 noise)²)/c) and H(z) = z/d(z).
Both d and H are nondecreasing since g is convex, d ≥ z and d' ≤ 1
where differentiable. The exact free-wait supremum is H iterated from
the initial ratio. The first fixed point at or above the initial ratio
is the infinite budget limit.

For θ₁ < θ₂, the difference D = x₁ - x₂ starts at zero and satisfies
D' = (θ₂ - θ₁)u - (x₁ + x₂)D. Increasing the entire load history
increases D and decreases each x. It increases each variance and
also the gap, whose derivative is -2 x₂ (v₂ - v₁) + 2 D v₁.
Under the constant cap c/B from time zero, x is at least its stationary
value and D at most the stationary difference. Thus the variance gap
is at most the stationary gap for any previous history bounded by c/B.
Reporting the lowest parameter's variance plus noise retains [A,B d(z)]
on the adverse branch. For a fixed prior-safe waveform, the original
cap applies forever, so the first retained interval persists.

Conversely, hold c/B for T. The stationary x is d₀ = √(1-θ c/B).
The transient x error is at most (1-m) exp(-2mT). Integrating the
variance difference equation gives the bound

    E = (1/m - 1)(1+2T) exp(-2mT).

The code replaces the exponential by 2^(-min(4096, floor(1000mT/347)))
since exp(347/500) > 2. It also caps the error at the full variance
range 1/m - 1. Intersect the prior with the stationary band of radius
noise plus this bound around the report. Its endpoint ratio is at least
H(z) evaluated with that larger radius. For arbitrary waits the exact
transient error tends to zero, giving the supremum by continuity.

Each certificate row contains three floor digits k for 2^128 √(1-cz),
respectively for the lower and upper free-wait estimates and the lower
finite-hold estimate at their own previous ratios. Verification checks
adjacent squares with GMP and propagates rational bounds with outward
rounding to the same grid. The checker verifies arithmetic conditional
on the model and the above comparison argument. No formal verification
of the differential equations or the Rust implementation is implied.
