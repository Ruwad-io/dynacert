# Learning and reusing a stochastic invariant

The command `power_invariant` searches a specified family of inductive sets. The learner infers two parameters and a hidden partition from exact transition tables. The induction argument for this family is part of the proof system. It is not inferred from examples.

A system has a row distribution `prior`, a list `letters` of square row-stochastic matrices and a list `accepting` of distinct zero-based states. The objective is the supremum of the probability of acceptance over **all finite words**, including the empty word. Entries must be integers or rational strings. No tolerance is used.

```python
import json
from pathlib import Path
import dynacert

# From the repository root
request = json.loads(Path("crates/dynacert/tests/common/power.json").read_text())
r = dynacert.call("power_invariant", request)
assert r["verdict"] == "exact" and r["upper"] == "1/4"
proof = r["certificate"]
replay = dict(request, task="check", certificate=proof)
assert dynacert.call("power_invariant", replay) == r

# A future problem with the X command removed.
future = dict(request, task="reuse", lemma=proof["lemma"])
future["letters"] = [request["letters"][i] for i in [0, 1, 3]]
assert dynacert.call("power_invariant", future)["verdict"] == "exact"

point = dict(task="member", lemma=proof["lemma"], point=[0, 0, 0, 1])
r = dynacert.call("power_invariant", point)
assert r == {"verdict": "inside", "ticket": [0, 0, 0]}
assert dynacert.call("power_invariant", dict(point, ticket=r["ticket"])) == r
```

Rust calls `dynacert::api::call("power_invariant", &input)` on the same JSON. The CLI accepts `dynacert-call power_invariant -` on standard input. Run `cargo run --release --locked -p dynacert --example learn_powers -- --lean` for JSON Lines with eight requests, witnesses and separate measurements.

## Meaning of a result

* `discover` searches for a four-class quotient. It requires the projected commands to include the four generators below. It checks all rows, even those unreachable from the supplied prior. The `lemma` retains just the rational threshold T and positive integer exponent N.
* `reuse` fixes these parameters and searches for the quotient and action descriptions again. The generators need no longer be present. Both searches try the identity, the 20 nonempty words of length at most two and segments between two of these 21 products.
* `check` takes the system and a `certificate`, with no top-level `lemma`. The checker reads the partition, the prior's membership ticket and one recipe per command. Each recipe consists of two words `left`, `right` over ABXY of length at most 32 and a `weight` t in [0,1]. It checks (1−t) times the left product plus t times the right product. All rows must use the same weight. Discovery is skipped.
* `bounded` proves that every finite word scores at most T. `exact` also proves that the supremum equals T when the projected start is the last state and A, B and Y are realized. Attainment is not asserted. `forces_integers_at_3_4` set to true certifies the additional theorem below. False reports no conclusion on that question.
* `unknown` means the search did not produce a proof. A malformed system or invalid certificate returns an error.
* `member` decides membership of a rational four-vector in the particular set K. `inside` and `outside` have signed witnesses. Neither is a reachability verdict. Supplying `ticket` skips search and verifies its three indices, with size guards before exponentiation. The fourth coordinate is checked too.

## Mathematical specification

Write a row as (a,b,c,1−a−b−c). Set θ=T/2, k=T/16, u=2⁻ᴺ, w=3u/2, v=uw. Require 0<T≤1/2, u≤(T/256)²/64 and u≤(T²/64)²/64.

| Generator | First three coordinates after applying it |
| --- | --- |
| A | a+(1−v)b, vb, uc |
| B | wa, b+(1−v)c, vc |
| X | k(b+c), (1−u)a+kb, ua+kb |
| Y | (1−θ)b, θb, T(1−b) |

Let Q consist of distributions with a+b≤T and b+c≤T. R consists of ((1−θ)t,θt,T(1−t)) for 0≤t≤T. Let S consist of points of Q satisfying a≤kT, c≤(u+k)T and wᵐa+b+(1−vᵐ)c≤T for all nonnegative m. Then K is the union of Aⁿ(R ∪ S) over nonnegative n. The ticket gives the first relevant inverse indices for R and S, and the maximizing index for the inequality over m (using zero in the specified degenerate cases).

The class map must be onto and exactly its class zero must be accepting. If the projected prior lies in K and the intertwining equations hold, every projected law lies in the convex hull of K. If all four generators are realized and the projected prior is the last state, any first-order expansion of the ordered real field defining an inductive subset of the simplex containing the start and bounding acceptance by 3/4 must define the integers without parameters. The invariant itself may use real parameters. This language obstruction is compatible with easy rational membership and an explicit value.

## Formal checking and limits

Request `"lean":true` for a successful result to generate Lean source importing `PowerExport` in the G-Knowledge research companion. Lean checks the concrete rational data against the library theorems when run separately. The Rust command generates proof text only. It never asserts that the kernel ran. An unknown result has no proof. Lean does not verify the search code, the JSON parser or the timing measurements. Compare the embedded statement with the intended input.

Current input limits are 48 states, 24 actions, N≤1024, 1024 bytes per system coefficient, 4096 per point coefficient, 512 for T and 8192 for recipe weights. Each system matrix and the prior separately must admit a common denominator of at most 8192 bits. Lean elaboration may require more resources than the defaults on large certificates.
