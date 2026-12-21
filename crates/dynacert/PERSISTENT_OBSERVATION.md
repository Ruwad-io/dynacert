# Persistent observation and two-sector response

Both commands use the Rust API, dynacert-call and dynacert.call. The JSON
task is "search" or "verify". For verification pass the same input with
the returned certificate. Treat the verdict of that call as authoritative.
All rational parameters accept signed JSON integers or fraction strings
of at most 128 characters.

## memory_rate

The initial binary state is arbitrary. A mode is publicly selected before
the fresh bits of that step, which are unrestricted. Its linear maps are
lists of unsigned row masks on [state bits, fresh bits], low bits first.
A row outputs the parity of the selected bits. The encoder sees public
and private bits, announces the public bits immediately, and may send
further messages. The target record contains all output bits over time.
Modes can change the next state and recover information from prior steps.

```python
import dynacert
mode = dict(fresh=1, next=[2], public=[], private=[1], output=[2],
            cost=0, probes=0)
d = dict(task="search", state=1, modes=[mode], rate=1, checks=0,
         budget=0, sensing=0)
r = dynacert.call("memory_rate", d)
assert r["verdict"] == "attainable"
assert dynacert.call("memory_rate",
    dict(d, task="verify", certificate=r["certificate"])) == r
```

All four budgets are worst-case rates with arbitrarily small positive
slack allowed, for all sufficiently large horizons. Rate counts log2
complete public transcripts, checks counts log2 compatible target words
per transcript, budget counts mode cost, sensing counts probes. There is
no peak bandwidth constraint. One trailing unknown bit is allowed at
zero asymptotic check rate. No distribution or initial reset is assumed.

Four state-difference spaces keep the unresolved state conditional on
public, public plus target, all readings, and all readings plus target.
An edge records the first two rank increments, permanent loss, cost and
probes. Permanent loss is the target ambiguity given all readings and
the entire terminal state. Its increment is the last two rank increments
in reverse order, minus the change of their state dimension gap.

Vertices are numbered by breadth-first discovery in input mode order.
Edges are listed by vertex then mode. The LP minimizes the sum of positive
parts of the five mean excesses over thresholds [rate, rate+checks,
checks, budget, sensing]. A normalized nonnegative circulation gives the
upper bound. Prices in the unit cube and vertex potentials give the lower
bound via the minimum priced excess plus potential drop over all edges.
Search uses the shared LP interface and rational reconstruction. Verification
rebuilds the whole graph and checks bounds with GMP, without a solver.
A zero upper bound gives attainable, a positive lower bound impossible,
otherwise inconclusive. An invalid circulation is rejected. Limits are
32 state bits, 32 fresh bits and 32 rows per output block, 128 modes
and 16384 reachable edges. Exceeding these limits is an input error.

## sector_response

Suppose nonnegative speeds X,Y satisfy

    2(a X² - 2c XY + b Y²) ≤ J Y.

Use positive original=a, added=b, coupling=c, force_squared=J², radius=R.
Require ab>c². This describes a coercivity comparison with forcing only
in the second block. The question concerns the largest norm permitted
by the inequality alone.

```python
d = dict(task="search", original="76/1000", added="62/1000",
         coupling="37/1000", force_squared="557/1000", radius="968503/100000")
assert dynacert.call("sector_response", d)["verdict"] == "below"
```

The proposed positive ratio t and multiplier k come from a cubic formula.
The exact judge checks the leading entry and determinant of
2R [[a,-c],[-c,b]] minus diag(k,k+J²/(4k)). Positive definiteness
certifies below by completing a square. A positive direction_excess,
J²(1+t²)−4R²(at²−2ct+b)², certifies above with X/Y=t. Otherwise
the verdict is inconclusive, including exact contact. Above does not
assert an instability or even a lower bound on a physical trajectory.
Neither command verifies how the dynamical or physical inputs were obtained.
