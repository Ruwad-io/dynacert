# Exact minimax loss for complete-cycle observations

Call `dynacert-call orbit_budget input.json` or `dynacert.call("orbit_budget", model)` from Python.

```json
{"dimension":3,"cells_per_axis":10,"period":4,"noise":"1/100","slope":"3/2","modes":[{"radius":1,"rate":"1/2"}]}
```

The invariant parameter y is in the unit cube of dimension s with the maximum metric. The phase i traverses a cycle of length p ≥ 2 with graph distance. Each independent transverse mode z lies in a compact set star-shaped about zero, has maximum norm r and evolves by z ↦ qz with 0 ≤ q < 1. Distances of these factors add. The unknown observable is 1-Lipschitz. Each deterministic query chooses y and reads all p phases at zero transverse coordinates, each within error ε ≥ 0. The certificate is a single potential of Lipschitz constant at most L ≥ 0 for all observables consistent with the data.

Use positive integers s, n (cells per axis), p and exact rationals for the other inputs. The pair `grid_power` denotes n^s queries, without allocating a grid. The covering radius is R = 1/(2n). Put K = floor(p²/4)/p. With positive part denoted by [ ]₊, the proof penalty is

    E = [K − L]₊ + Σ r [1 − (1 − q)L]₊.

Subtract R + ε + E from the minimum observed cycle mean on the grid of cell centers. The sharp worst loss of this common lower certificate is R + 2ε + E. The optimal scalar absolute error is R/2 + ε. The example returns 31/100 to subtract, loss 8/25 and absolute error 7/200.

For the proof see “How much of an invariant average can be certified from noisy orbit data?”, Theorem 2. A lower Lipschitz envelope of all phases admits a cyclic primitive of slope K, scaled by min(1,L/K). Subtracting each norm with coefficient min(L,1/(1−q)) bounds the transverse loss. For sharpness give every query the negative distance to phase zero. Add ε to obtain one observable, or subtract ε, the distance to the sampled parameters and all transverse norms to obtain the other. The same potential must serve both.

The verdict checks this rational calculation under the stated assumptions. It does not infer a product model, validate measurements or construct a Lean proof. Pass the canonical output field `certificate` back as an extra input field to recompute and compare all coefficients. A discrepancy raises an error. Regressions are in tests/orbit_budget.rs and ../dynacert_py/tests/test_orbit_budget.py.
