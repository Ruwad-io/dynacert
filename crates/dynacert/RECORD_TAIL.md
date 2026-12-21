# When a finite classical record suffices

`record_tail` checks a uniform observation bound for controlled two-state
classical instruments and single-Kraus-per-label qubit instruments. At
each date a controller selects an action from a fixed finite menu using
the full classical prefix. The rule is known to the simulator. No initial
state label is provided to it.

For a fixed rule, retain the first n observations and simulate the rest.
The error is total variation of the resulting **record law**, maximised
over initial states. Write d(n) for the supremum over rules of the best
such error. Thus a bound on d(n) limits the additional expected payoff
in any decision about the initial preparation with payoff in [0,1].
It does not bound the error of recovering a physical state or making
a later measurement outside the menu.

## Inputs and outputs

```python
import dynacert

weak = [[["3/5", 0], [0, "4/5"]], [["4/5", 0], [0, "3/5"]]]
d = dict(task="search", model="qubit", actions=[weak], steps=96)
r = dynacert.call("record_tail", d)
assert r["verdict"] == "decay"
assert r["rate_squared"] == "576/625"
v = dict(d, task="verify", certificate=r["certificate"])
assert dynacert.call("record_tail", v) == r
d["actions"].append([[[1, 0], [0, 1]]])
assert dynacert.call("record_tail", d)["verdict"] == "delay"
```

Each action is a list of outcome matrices, with two rows of two entries.
Real scalars are integers or rational strings. In qubit mode a complex
entry may also be [real, imaginary]. Classical matrices are nonnegative
and the sum over outcomes must have column sums one. In qubit mode
each matrix K acts by K X K* and the sum of K* K must be the identity.
An unobserved Kraus index cannot be exposed as an extra label without
changing the experiment.

The two bounds on d(n) **squared** are rational strings. Verification
recomputes rates and the distinguishing outcome from the model. Use
the returned bounds. They are recomputed for the requested horizon.

* `independent` means every action's distribution of labels is independent
  of the preparation. Then d(n) vanishes, even if a physical state survives.
* `decay` gives d(n)² ≤ R^n / 4 with R = `rate_squared` < 1.
  The bound need not be tight. The simulator starts from the uniform
  state, filters it with the real prefix and samples its continuation.
* `delay` identifies an action preserving all physical distinctions
  silently and another action with an informative outcome. There is
  a strictly positive lower bound at every horizon. The delaying rule
  can depend on the horizon. Other policies can still be informative.

Witness indices are zero-based. The first reversible action and the
last action of maximum positive squared spread, using its first maximising
outcome, are selected when available. The list `rates` contains action
bounds in input order. The implementation accepts at most 1024 matrices,
32768 scalar input characters and a 65536-bit budget for a nontrivial
exact power, using the denominator bit length times the exponent.

## Certificate argument

For a signed input X use A(X) = √(||X||² − mass(X)²), with the sum of
absolute values or the trace norm. At each outcome define u as the
probability of that outcome for the uniform input. For a classical matrix
with rows (a,b), (c,d) put v=max(ad,bc). For opposite input signs (x,−y),
x,y positive, the squared ratio of potentials is

    max(0, ad+bc−ac x/y−bd y/x) ≤ (√ad−√bc)² ≤ v.

For a qubit put v=|det K|². The same bound follows from
A(X)²=4 max(0,−det X) for Hermitian X. For each action the sum
of branch factors is at most √(sum v/u) by Cauchy–Schwarz, ignoring
zero branches. The maximum of the sums v/u is R. Since v≤u² and the
masses sum to one, R≤1. For a given prefix subtract the reference
input times the likelihood ratio of the actual prefix from the true
input. This difference has norm at most one by convexity because the
ratio lies in [0,2]. Its branch image has mass zero, so its physical
norm equals its potential. Multiplying the branch bounds and summing
over prefixes proves the stated TV upper bound, uniformly in the
continuation.

Equality R=1 means one action consists of scaled permutations or scaled
unitary conjugations. Let s be the largest spread of a label effect
(difference of the two column masses classically, eigenvalue difference
of K* K for a qubit). If s>0, repeat the reversible action n times then
apply the informative probe. The prefix laws coincide for opposite inputs.
Classical opposite inputs yield a gap s on the probe outcome conditional
on each prefix. Averaging over opposite qubit inputs on the Bloch sphere
gives conditional mean absolute gap s/2 after any rotation. Some pair
therefore has full-record TV at least s/2. No prefix simulator can be
within less than s/4 of both. The certificate uses d(n)² ≥ s²/16.
The code checks these algebraic quantities. It does not formally verify
the analytic argument or simulate an infinite record.
