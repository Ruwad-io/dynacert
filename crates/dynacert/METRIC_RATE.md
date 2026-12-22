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
