# Information rate for diffusion on unit cables

The command `metric_rate` encloses the spectral sum for a fixed design. Use unit edges, diffusion coefficient one, continuous vertex values and sum of outgoing derivatives into incident edges equal to damping times vertex value. If L is the resulting positive Laplacian and B is the requested level, the quantity is the sum of max(B − eigenvalue, 0), **in nats per time unit**. Divide by ln(2) for bits. The decay application takes B = growth + desired decay exponent for x_t = −Lx + growth x − x³ + u, small known initial ball in the form norm, ideal modal access and additive control, no noise or peak packet constraint. This command supplies the spectral component of that result. It does not construct an encoder or optimize damping.

```python
import dynacert
request = dict(task="search", edges=[[0,1],[1,2],[0,2]],
               damping=[32,32,0], level=2, bits=16)
answer = dynacert.call("metric_rate", request)
check = dict(request, task="verify", certificate=answer["certificate"])
assert dynacert.call("metric_rate", check) == answer
```

Use the same JSON with `dynacert-call metric_rate input.json`.
Supply 2 to 128 damping entries, nonnegative, one per zero-based vertex. Simple undirected edges only, with no isolated vertices. Components may be disconnected. Level must lie in (0,2]. Use exact integers or rational strings up to 128 bytes. Precision bits b from 1 to 48 select the mesh B/2^b.

Search proposes one tick interval per vertex for the ordered eigenvalues clipped at B. All further eigenvalues are at least B by the zero-endpoint Dirichlet bound. Verification checks the endpoints on the supplied data by rational Taylor bounds and symmetric congruence. Below z, the eigenvalue count equals the positive index of adjacency minus cos(√z) times degree and minus sinc(√z) times damping. This follows by eliminating the edge interiors in the shifted quadratic form. A possible contact is enclosed using neighboring ticks. No zero test relies on rounding.

The interval from `lower_nats` to `upper_nats` has width at most 2nB/2^b for n vertices. A verdict of `zero` proves vanishing, `positive` proves strict positivity, and `enclosed` leaves the sign undecided. Invalid data and unsupported brackets return errors. Rational results assume the Rust implementation and arithmetic library. No Lean validation of the solver is claimed.

## Converting a placement into a zero-rate cover

For cubic graphs with level 2 and damping values 0 or 32, send the same request with `task="pack"`. Use `task="verify_pack"` with the returned certificate for independent replay of the combinatorial conditions. The precision field is accepted as above for request compatibility and does not affect the packing. This operation uses no spectral search.

Each block is either [center, leaf, leaf] or [center, leaf]. All sites in blocks must be unpinned and disjoint, with both leaves adjacent to their center in a triple. Leaves may be adjacent to each other. Keep all existing pins, all triple sites and the first vertex of every pair. The checker verifies that these sites cover every edge. The verdict `cover` reports a feasible set, without asserting minimality. The bound `lower_nats` applies to the **original** placement.

For p triples and q pairs the bound is (87p + 46q)/123. The argument applies even with unknown cable lengths in [0.99,1.01]. Restrict to functions vanishing at pinned sites, then stretch test functions from cables of length 0.99. The mass increases and gradient energy decreases. For free adjacency A the counting threshold at z in [0,2] is at most 3 − 1.23z by convexity of 3 cos(0.99√z). Integrating gives a lower bound equal to the positive trace of (100A − 54I)/123. The disjoint unit vectors proportional to (√2,1,1) and (1,1) have adjacency quotients at least 1.41 and 1. The cover adds 3p + q sites, at most three times the original rate in bits per unit time. Covered networks have zero rate by the weighted row test with weight 0.14 at pins and 1 elsewhere at z = 2. Only the packing and coverage conditions are checked computationally in this mode.
