# Exact probing of an unknown, fixed mode

Assume a hidden coordinate i of a vector of length n. Each experiment starts from the same reset state and returns v[i] with arbitrary absolute error at most noise. The Euclidean norm of v is at most probe_radius P > 0. A final constant input with Euclidean norm at most R > 0 must guarantee at least a common level on all compatible coordinates. In the normalized parabolic model the true level has units g R, where g is the common positive gain at the deadline. None of the experiments is itself subject to the deployment threshold.

Use dynacert.call("mode_probe", request) or dynacert-call mode_probe request.json. Inputs are exact rational strings or integers. Counts are unsigned 64-bit integers.

~~~json
{"task":"search","modes":64,"queries":8,"probe_radius":1,"noise":"1/4"}
~~~

* search finds and checks an optimal compressed schedule. The example returns 8 remaining candidates and normalized_squared_level equal to 1/8. The level is g R / sqrt(8). No division by a noisy observation is used.
* verify takes the same data with the returned certificate added. Each row gives the worst count after one probe, the common spacing and the number of repetitions of that decrease. The verifier checks feasibility, impossibility for a smaller count and the entire run without searching. It recalculates the final guarantee. The certificate concerns the worst case, not a particular history.
* run takes the same data with replies set to a list of prior readings. The result gives zero-based candidate indices and either an optimal next probe in that order (other coordinates zero) or equal_control. At equal_control allocate R / sqrt(number of candidates) to each survivor and zero elsewhere. Eight copies of the reply "1/5" leave exactly indices 56 through 63 for the example. This interface stops when one candidate remains or the query budget is exhausted. It limits total materialized terms to one million. The compressed certificate does not need this expansion.

## Reason for the strict inequality

For at most k survivors, every k-th gap in the ordered coefficients must exceed twice the noise. Equality lets both ends of a closed interval survive. Grouping by index modulo k gives balanced chains of lengths s with total minimum squared energy (twice the noise)^2 times the sum of s(s^2-1)/12, as an infimum. This follows by the pairwise variance identity. Centered progressions with slightly larger spacing achieve the bound whenever energy is strictly above that infimum. The code uses this closed-form test followed by monotone bisection. No LP is solved. On steps discarding a fixed number a at most half the candidates, each nontrivial chain has length two and the energy infimum is 2 a noise^2. The remaining regime decreases the list at least geometrically up to rounding.

The verdict is conditional on the normalized measurement and actuation protocol. It does not check the PDE, the physical gain or the measurement apparatus. No Lean proof is supplied.
