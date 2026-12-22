# Persistent disturbances, power bounds and bus deadlines

Use `dynacert-call COMMAND input.json` or `dynacert.call(COMMAND, request)`.
All indices start at zero. Supply integers or exact rational strings (at most
80 bytes per input coefficient). A failure to parse or a resource-limit
error carries **no mathematical verdict**. Both commands check the witness
before returning a search result. To replay, change `task` to `verify` and
supply just the returned `certificate` alongside the same model.

## box_power

```json
{"task":"search","matrix":[[1]],"radii":[1],"noise":["1/10"],
 "drift":["1/4"],"cap":[1],"prices":[1],"bits":[1]}
```

At every date, x' = A x + u + w. Start anywhere in the closed box of
positive radii r. Each sensor sends a fixed number of bits based on its
own noisy observation, simultaneously, to each row using it. No other
state information or timing signals. Allow causal memory. Disturbance
bounds d (`drift`), additive sensor error bounds ν (`noise`) and actuator
magnitude limits (`cap`) are nonnegative. Errors can be adversarial and
independent across sites and dates. The shared peak cost is the sum of
positive prices times squared actions. This is a hard invariance problem.

For sensor j write a = min(ν,r), h = a + (r-a)/2^bits. A row is impossible
if |A|h exceeds r-d (`precision`) or the positive part of |A|r - (r-d)
exceeds its actuator limit (`actuator`). A failing row witnesses either
case. The component peaks in feasible instances need not occur together.

On the first date, interval hulls of the letter preimages cover the
central observation interval [−r+a,r−a]. A consecutive partition subordinate
to those hulls suffices by convexity. Expand each cell by a at both ends.
Uniform partition attains the smallest maximum half-width h. For each
product of cells with centers m, widths h, the least action magnitudes are
the positive parts of |Am| + |A|h − (r−d). Repeating those controls
suffices. For fixed widths the cost is convex in m, so the extreme centers
±(r−h) give the worst case for the uniform code. For binary letters the
zero threshold is optimal by convexity and reflection of the threshold
lists. For more than one bit a lower bound allows the receiver to know
the exact central reading, restricted to its two extremes (replace h by a).

The sign vector witnesses a lower bound. Upper tables are checked by
recomputing both branches of each max-sum elimination in index order.
`exact` means the bounds coincide. `bounded` gives a closed interval and
makes no decision for a budget in its interior. At the upper bound the
uniform scheme works. No general cone optimization is performed here.
Dimensions 1–128, 0–48 bits per sensor. Guards on table construction
limit scopes to 16 variables and total entries to 262144 per elimination.

## bus_guard

```json
{"task":"search","sites":[{"growth":1,"drift":1,"actuation":1,
 "error":1,"radius":"7/2"}]}
```

Independent continuous scalar plants start at zero, with
dx/dt = λx + u + w. Require |x| ≤ R at all times. At integer dates
one sensor may send a finite packet. Its identity must be chosen from
past public messages. Sensors know only their own noisy readings and
public history. Actuators use only time and that history. No delays,
cross-coupling, private alarms or direct local feedback.

Enter growth A = exp(λ) ≥ 1 and **integrated** one-step bounds
`drift` = W S₁ > 0 and `actuation` = U S₁ ≥ 0, where Sₜ is the integral
of exp(λs) from 0 to t and |w| ≤ W, |u| ≤ U. For λ = 0 these are W,U.
Enter absolute sensor `error` ν ≥ 0 and `radius` R > 0.

If U < W the site is blocked. Otherwise use r = R for integrators and
min(R,(U−W)/λ) for positive growth. Starting from δ₀ = r, update
δₖ₊₁ = (δₖ − W S₁)/A. The deadline p is the last positive k with
δₖ > ν, or zero. Equality already exhausts the tolerance before allowing
for the ambiguity within a finite packet. For p positive, use
ceil((r−ν)/(δₚ−ν)) letters. Project each central-cell midpoint onto
[−r+δₚ,r−δₚ] to get c. Hold −exp(λp)c/Sₚ until the next visit.

A `feasible` cycle visits each site in every p-slot window including
wraparound. Reported bit sizes suffice and need not be minimal.
`impossible` requires a blocked site or a forward-closed set containing
the initial all-zero ages with strictly decreasing ranks along every
valid transition. This excludes every infinite schedule, even with
arbitrarily large finite packets. Limits are 64 sites, 4096 steps for
positive growth, unsigned 64-bit deadlines for integrators and 50000
explicit search states. The program checks discrete certificates. The
continuous necessity and sufficiency arguments are mathematical inputs.

Examples and tampering tests are in `tests/resource_bounds.rs` and
`../dynacert_py/tests/test_resource_bounds.py`.

### Prescribed packets on integrators

Add `"packet_bits": B` to `bus_guard` to impose a common alphabet of
at most 2^B letters per slot. This requires growth 1 at every site.
B is an unsigned 64-bit integer and may be zero. The same semantics of
sender choice apply. A size or silence signal cannot convey extra bits.

If no site is blocked, write K=(R−ν−W)/W=N/D in lowest terms.
Use a nonnegative integer state h ≤ N per site, starting at zero.
Update h to ceil((h+D)/2^b) with b=B on the selected site and zero
elsewhere. A site with nonpositive K is blocked. Search uses the same
state graph traversal as the deadline problem. The grid integers N,D
must each fit in 64 bits. Addition is widened before the shift.

This is exact. On an adversarial transcript the possible reading
centers have normalized half-measure z at least (previous z + 1)/2^b,
with a full uncertainty interval of radius ν around each center.
Propagation until the next action requires z ≤ K. Rounding Dz upward
commutes with addition of D followed by division by 2^b and upward
rounding. Conversely maintain a predicted center on the W/D lattice,
with error at most ν + (D+h)W/D. Clip its noisy reading to the central
interval of radius (D+h)W/D and cover it from the left with cells
of length 2h'W/D. Project the transmitted midpoint onto the interval
of radius R−ν−h'W/D. Cancel it with magnitude clipped to W for one
unit of time. The resulting predicted center stays on the lattice.
This construction assumes exact threshold comparisons.

The result includes `packet_bits` in place of `sufficient_bits`.
A positive certificate also contains `start`, a legal integer vector
returned to itself after the proposed sender cycle. The zero state is
bounded above by that vector and transitions preserve order. A negative
rank certificate is checked on the integer states, not just on ages.
Failure at a given budget leaves larger budgets undecided.
