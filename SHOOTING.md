# Scalar barriers and global cycle thresholds

The `shooting` command checks strict polynomial differential inequalities on the entire unit interval. It also classifies two continuous families of planar systems. Use `dynacert-shooting input.json`, Rust `api::call("shooting", &input)` or the existing Python binding.

## Scalar certificate

```json
{"family":"scalar","weight":[0,1,-1],"f0":[2],"f1":[0],"f2":[0],
 "proof":{"side":"lower","controls":[1,2]}}
```

All inputs use integers or exact rational strings. The four polynomial arrays are in **ascending powers**. The controls are the **Bernstein coefficients** of a proposed positive polynomial p on [0,1]. Here p=1+x. The checked residual is

    f0 + f1 p + f2 p² − weight p p′.

A lower certificate requires a strictly positive residual including both endpoints. An upper certificate requires a strictly negative one. The weight must have nonnegative Bernstein coefficients in its declared degree with at least one positive, ensuring positivity on (0,1). The checker requires positive controls and calls the rational Bernstein judge on the signed residual, without subdivision. The output margin is its minimum Bernstein coefficient at the reported degree. For the example it is 4/3. The user of the scalar inequality must establish the starting order and comparison hypotheses for the application.

Only `side` and `controls` are proof inputs. The checker recomputes degrees and margins. A failed sufficient test yields `not_concluded`, with no inferred cycle count. Malformed input is refused. Degree elevation can certify every strictly signed polynomial eventually. A zero margin at an endpoint cannot pass.

## Planar systems

Use s,Y>0 with s′=s(h−Y), Y′=μ(R−SY), μ>0.

| family | h | R | S | shape parameters | Hopf value |
|---|---|---|---|---|---|
| shifted | (s+a)²/s | (1+b)(s+a)² | 1+bs | 0≤a<1, b>−1, b≥0 if a>0 | (1−a²)/(1+b) |
| constant | s+c/s | (1+γ)s²+c−γ | s | 0<γ≤c<1, c is `a_squared` | 1−c |

The analytic theorem gives a single open existence interval (μg,μH). The returned count uses that theorem, including its uniqueness and persistence hypotheses. The kernel checks the algebraic premises or the supplied barrier. It does not formalize the dynamical argument.

```python
import json
import dynacert

shape = {"family": "shifted", "a": "3/5", "b": "5/4"}
def shoot(data):
    return json.loads(dynacert.call("shooting", json.dumps(data)))

point = dict(shape, mu="15241878/100000000")
result = shoot(point)
assert result["cycles"] == 1
assert shoot(dict(point, proof=result["proof"]))["proof"] == result["proof"]
window = shoot(dict(shape, task="threshold"))
print(window["lo"], window["hi"], window["hopf"])
assert shoot({"family": "constant", "a_squared": "3/4",
              "gamma": "1/4", "mu": "3/16"})["cycles"] == 0
```

A point request returns `proved` with `cycles` equal to 0 or 1, or `not_concluded`. A threshold request takes just the shape parameters. It returns a **certified enclosure** lo ≤ μg < hi and the exact Hopf value. The initial interval is [0,μH]. Each interior point with a proved count moves one bound. The fixed budget is 32 rounds, targeting one 32-bit word of relative interval reduction by bisection. If the midpoint is inconclusive, try the two quarter points in order. If all three are inconclusive, keep the current bounds. Endpoints carry the last justification. For a barrier endpoint pass its `proof` at the corresponding `mu` for direct replay. At an implicit threshold equality a finite search may be inconclusive. The threshold itself always has zero cycles.

## What the tests mean

At or above μH the weighted divergence test excludes cycles. Below μH the equilibrium is a source. Set Q(v)=v²−ℓv+K with (ℓ,K)=(1−μb,μ) or (1−μ,μγ) respectively. Escape directions exist only for 0<ℓ<2 and ℓ²≥4K. In their absence forward orbits are bounded and there is one attracting cycle. Otherwise write the roots as α≤C. All signs of expressions t+uα use rational arithmetic by comparing 2t+uℓ and u√(ℓ²−4K) with their signs accounted for before squaring.

* Constant family: a cycle exists precisely for C<c.
* Shifted family with a=0: zero cycles. With b=0 a cycle exists precisely for C<a.
* With both offsets positive, C≥a excludes cycles and 1−α≤a gives one. In between, set H=a²−C(1−α). The rational barrier α(s+a)/(s+1−α) excludes cycles for H≤0 and yields one for H≥α(1−α−a)².
* For the remaining strip, set x=s/(s+a), v=(h−Y)/(s+a) on increasing arcs. The scalar equation has weight x²(1−x) and right hand side

      −x² Q(v) + (μ/a)x(1−x)(1−a−v) + (1−x)²(μ/a−v).

A strict lower certificate forces escape for sufficiently small starting minima, ruling out cycles. A strict upper certificate must additionally satisfy 2p(1)<ℓ. Together with Q(p(1))>0 this places its endpoint below α. All increasing arcs then turn within a uniform bound, giving one cycle. The test suite rejects a large constant on the wrong side of both roots. Supplied proofs bypass discovery and require both offsets positive, a source and physical roots.

## Discovery and replay

At degrees 2, 4, 8 and 16 the search starts from linear interpolation between μ/a and an approximation to α. It makes up to five LP updates per side and degree. The linearization in direction h uses (f1+2 f2 p)h−weight (ph)′. The existing margin LP maximizes a common slack for signed residual coefficients, positive controls and the upper tail constraint when applicable. It uses HiGHS with the standard Clarabel fallback. Every candidate is converted to rationals and rechecked with the original nonlinear residual. An unsuccessful search has no mathematical implication. Replay is independent of these budgets and requires no solver.

Run `cargo test --release -p dynacert --test shooting` for exact endpoint checks, rejected inputs, tampering, automatic search and enclosure replay. The optional external pair uses `DYNACERT_DATA`. The [Liénard criteria](LIENARD.md) cover the separate uniqueness checks.
