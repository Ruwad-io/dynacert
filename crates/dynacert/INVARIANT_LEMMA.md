# Reusable safety lemmas for switched affine systems

The command `invariant_lemma` discovers an inductive region from the equations alone. For an initial real vector x it can prove that h(F_w x) >= 0 for **every** finite word w, including the empty word, or refute that assertion. The rational data are integers or strings such as "-3/8". Each row [c,a1,...,an] denotes c + a.x. Each mode is a list of n such rows. Modes are numbered from zero in execution order.

```python
import dynacert

equations = dict(goal=[2,-1,0],
                 modes=[[[1,"3/8","1/8"],[1,"1/8","3/8"]]])
r = dynacert.call("invariant_lemma", dict(equations, task="learn"))
lemma = r["lemma"]
future = dict(goal=[2,-1,0], initial=[0,4], modes=[
    [[1,"1/4","1/4"],[1,"1/4","1/4"]],
    [[1,"7/16","1/16"],[1,"1/16","7/16"]]])
s = dynacert.call("invariant_lemma", dict(future, task="solve", library=[lemma]))
assert s["source"] == {"library": 0}
proof = dict(future, task="verify", certificate=s["certificate"])
assert dynacert.call("invariant_lemma", proof)["verdict"] == "safe"
```

The same JSON objects work with `dynacert::api::call` and `dynacert-call invariant_lemma request.json`. An untrusted library contains only mathematical statements. Every used statement is checked on the actual modes, goal and initial state. No learned flag can skip a proof.

## Contract

* `learn` takes modes and goal, without an initial state. It returns `learned` with the exact region at observable rank at most two, or `inconclusive` at higher rank. Its claim of maximality relies on the mathematical enumeration argument below.
* `check` also takes a lemma. `sufficient` means that the predicate is preserved and implies the requested goal. This local test does not certify maximality or that the predicate is inhabited.
* `solve` requires an initial state. An optional library is attempted in order. If nothing applies, the same discovery procedure runs. When the observable rank is higher than two a common translation can sometimes strengthen the goal to a rank-two obligation. Success then suffices. Failure of the stronger test has no negative meaning. A bounded search for a word is also available.
* `verify` takes initial and certificate. A lemma proves `safe`. A word with a strictly negative final value proves `violated`. For very late violations the marker `{"exhaustion":true}` requests an exhaustive exclusion check using all admissible ray pairs containing the projected start. This is a decision procedure, not a short independently checkable word. It is never applied to a strengthened goal or above rank two.
* A discovered answer includes a replay of the serialized witness. Only `safe` and `violated` resolve a point query. `inconclusive` leaves it open. Invalid inputs, failed witness checks and resource limits are errors, never proofs. Search and replay counters are diagnostic counts, not a time or bit cost.

A halfspace requires first >= 0. A kernel requires first = 0. A two-form chart has coordinates (first,second) = (y,z). The apex requires y=z=0. A wedge requires s=y+z >= 0 and lower*s <= y <= upper*s. Each endpoint [a,b,d] denotes a+b sqrt(d), d >= 0. All checks use exact GMP rationals and sign comparisons by squaring after checking signs. Coincident or dependent square roots are allowed. The command accepts no floating-point data.

## Why discovery terminates in the low-rank fragment

The dimension is the rank of the affine forms h after all words. If every immediate pullback is proportional to h, use the halfspace h >= 0 unless some multiplier is negative, when only h=0 is safe. This includes the zero form. Otherwise choose the first independent pullback g. Verify the identities P after mode i = B_i P, P=(h,g), coefficient by coefficient. Failure implies rank above two. At rank two, safety is equivalent to membership of every projected iterate in the first quadrant since g is itself a one-letter test.

The largest invariant subcone D is the intersection of all inverse images of that quadrant. Its normalized section is empty (D is the origin) or a closed interval on v(t)=(t,1-t), 0 <= t <= 1. Two endpoint images per mode suffice to check invariance by linearity. Singular maps can send a ray to zero.

Collect 0, 1 and all real projective fixed points of nonscalar modes in the section, including their kernel directions. Add the one-step projective preimages of this list by invertible modes. Also add the fixed points of nonscalar ordered products of two orientation-reversing modes. Fixed-point equations have degree at most two.

A single nonzero ray is fixed or annihilated by all modes, and a nonscalar mode exists since g is a pullback. For a nondegenerate interval an endpoint not on the original list must map to the opposite endpoint under an invertible reversing mode. Otherwise it could be moved slightly outwards. Rank-one images keep their ray locally away from the kernel. Increasing projective maps can only contact their own endpoint and finite strict constraints persist locally. If one endpoint is on the original list this proves sufficiency of the preimages. Otherwise there are reversing contacts in both directions. A nonscalar cross product fixes one endpoint and the product in reverse order fixes the other. If all cross products are scalar, they are positive. Each contact is an automorphism of the wedge, swapping its endpoints, so its square is scalar and all contacts are proportional. Moving one endpoint slightly outwards and taking its image for the other preserves every contact and the remaining conditions. This contradicts maximality.

Testing intervals in increasing lower and decreasing upper order therefore recovers D. At most O(m²) directions and O(m⁵) mode tests for m modes suffice before implementation guards. For example, the learned wedge above has section [0,4/5]. In the original coordinates it says x1 <= 2 and x1+x2 <= 4.

For reuse the forms can differ from the new observation and need not be immediate pullbacks. The two-form judge checks P after mode = B P + r with r in the wedge, B preserving it, and h = d P + c with d nonnegative on the wedge and c >= 0. These conditions suffice even when P is not onto. For an onto chart they are necessary for direct induction, by considering lines in each fibre and then scaling rays. At higher rank the cold solver also tests whether a projected affine map has a common fixed value (q,q) with q >= 0. It can then learn a lemma proving h-q >= 0. Only exact identity checks authorize these reductions.

Related work includes [Rodman, Seyalioglu and Spitkovsky](https://arxiv.org/abs/0903.0444) on common cones and [Mejstrik and Protasov](https://arxiv.org/abs/2505.01229) on extremal invariant cones. No claim is made that this implementation is a formal verification of their results or of the enumeration theorem.

## Operational bounds

At most 32 state variables, 16 modes, 32 library entries, 64 input bytes per rational and a 512-bit common denominator scale. The bound is 512 bytes per form coefficient in a lemma and 32768 bytes per quadratic coefficient. The unrolling search considers depth at most 32 and at most floor(50000/n²) word extensions. A 200000 ray-image guard is checked before each new candidate interval. The limits govern work only. An explicit word beyond the depth limit is refused even when mathematically valid. At high rank absence of a word in the search budget is inconclusive.

Tests include a 625-matrix finite-prefix regression, Pell neighbours, an origin and a single ray, strict tampering below 10^-39, a changed alphabet, a changed goal, a failed strengthening and a first counterexample after 2^40 steps. The finite-prefix regression is only an empirical check. All-time positive conclusions rely on inductive invariance.

## Lean proof source

Give the same command `{"task":"lean","proofs":[...]}` where each entry is a complete `verify` request. The answer's `lean` field is self-contained Lean source for Mathlib. Save it as `Transfer.lean` and run `lake env lean Transfer.lean` in a matching project. The verdict `source` means code generation only. Inspect the emitted statement, check the correspondence with the input and require successful elaboration and the printed axioms for each answer. No external program can authorize a Lean theorem through this API.

The generated file checks the input state, the actual affine modes, preservation for each letter, the goal implication and induction on all finite words. An explicit negative word is replayed in order instead. Identical predicates, preservation lemmas and output implications are shared across queries. The header includes an exact radical-sign argument for irrational endpoints. The compiler's maximality theorem, data translation, runtime and structural exclusion by exhaustive search are outside these declarations. The exporter refuses such exclusions. At most 96 proofs and 40000 counted input terms per module. Lean elaboration is subject to its own resource limits.

## Sequential experiments

A `stream` request takes a policy and a nonempty array `cases` of at most 256 records, each with only `goal`, `modes` and `initial`. The output gives all answers in order. A successful use of an earlier result reports its zero-based `origin`. No proofs, labels or extra data are accepted as input. For online use call `dynacert::persistence::knowledge::Session::new(policy)` followed by `step` on each raw case. Policies use one solver and one replay procedure.

* `fresh` discards every result. `exact` replays whole proofs for identical requests.
* `equations` caches positive lemmas by modes and goal.
* `first` tries the lemma from the initial request on all later cases. `ablated` retains it but never offers it to the solver.
* `rolling` tries up to eight distinct positive lemmas in order from newest to oldest. A hit does not change order.

For the diagnostic `signature`, supply one raw `case` with at most eight variables and four modes. The result is the minimum and maximum observation at each word length from zero through three, divided by the absolute value of the first nonzero extremum if any. Different signatures preclude identical output series up to relabeling, duplicate letters and positive scaling. Collisions are inconclusive. The statistic is not a safety test.

The example `cargo run --release --example lemma_stream -- cases.jsonl` measures twenty reset streams, alternating the order of the six policies, after a warm-up. The first request is paid but excluded from the score. Supply a previous output JSON as a second path to freeze the validation budgets before a new evaluation. The trace includes parsing, solver, witness replay, library update and serialization, excluding file I/O, scoring and Lean. The process is shared and the elapsed nanoseconds depend on the machine.

## Comparing finite traces

Use `{"task":"compare","cases":[...],"before":{...},"after":{...},"budgets":[...]}` with 2 to 256 cases and 1 to 32 nonnegative integer budgets. Each arm is the output of `stream` with one extra field, `cumulative`, holding 1 to 256 paired rows of nondecreasing cumulative unsigned costs, one cost per case. The command recomputes both streams, including their certificates, and rejects any mismatch. The costs themselves are supplied data. Units can be elapsed nanoseconds or a fixed resource tariff.

The first request is charged and excluded from scoring. The output gives paired changes in success counts and the requests gained or lost as [request index, number of repetitions]. For each pair, the permanent threshold is the least integer budget above which all former successes remain available at every budget, including the threshold itself. It is null if any solved request ceases to be solved. Otherwise it is the largest new completion cost among delayed old successes, or zero when there is none. Each delay loses precisely the half-open interval from the old to the new completion cost. The guarantee applies to the reported traces only.
