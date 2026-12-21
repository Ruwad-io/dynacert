# From late covers to a global bound

The graph_lift command applies to maps of the cube [-1,1]^d with maximum distance. Each output is an affine expression clipped to [-1,1]. Each map row gives a bias and a list of zero-based (index, coefficient) pairs. Use JSON integers and rational strings. Observables have unknown values and Lipschitz constant at most one. A query returns a value within the nonnegative noise bound. The map is given exactly.

1. Call dynacert.call("graph_lift", request) with task "sites", map, resolution in (0,1] and tolerance (nonnegative step error for the cover). Read the observable once at every listed site in order.
2. Use "search" with these data and add slope (nonnegative comparison slope), noise and readings. The exact Karp implementation finds a cycle and labels. It checks both, and checks whether the readings are consistent.
3. For "verify" supply the same instance and the returned certificate. The cover and inequalities are recomputed without Karp. Use the newly returned bound, since the nested certificate only describes the graph. The CLI uses the same registry via dynacert-call graph_lift input.json.

Example

~~~json
{"task":"search","map":[[0,[[1,"1/4"]]],[0,[[0,"1/4"]]]],"resolution":"1/4","tolerance":"1/16","noise":"1/16","slope":2,"readings":[1]}
~~~

Here the single site is (0,0). The common lower bound is 1/16, with explicit slope at most 11/8. A proved verdict certifies the returned lower bound for all compatible 1-Lipschitz observables under the nominal map. The lower bound itself may be negative. No measurement accuracy, physical model, or formal Lean proof is inferred.

## Proof and limitations

The shared squeeze routine covers the whole cube, repeatedly encloses its images with step errors up to tolerance, and halves cell radii. Thus the last centers cover every sufficiently late state, with delay q equal to the number of refinements. Let h be the final radius, M the maximum absolute row sum bound, t the tolerance, e the observation noise, l the comparison slope, v the readings and p the graph labels. The complete graph has weights v_i + l d(F c_i,c_j) with minimum cycle mean beta. Set

    a = beta - e - h - l (M+1) h
    g(x) = max_i(v_i - e - d(x,c_i))
    P(x) = max_j(p_j - l d(x,c_j))

The checked labels satisfy p_j - p_i <= v_i + l d(F c_i,c_j) - beta. At each covered x a nearest center gives P(Fx) - P(x) <= g(x) - a. The explicit potential is the sum of g along the first q iterates starting at x minus P(F^q x). Its increment plus any consistent observable is at least a on the whole cube. Its slope is at most the result of iterating u -> M u + 1 exactly q times from l.

An alternative existence bound at t > 0 is max(l, (2(q+1)+span(p))/t). Charge this slope times each jump length plus g(x)-a. Each run of jumps at most t costs at least -2q-span(p) by telescoping after q steps. Any larger jump pays that deficit. The negative infimum of path costs ending at a point gives a Lipschitz potential. This second potential is not evaluated. The smaller of the two bounds is slope_bound.

The field gap_above_nominal_defect equals 2e + h + l(M+1)h. To bound loss relative to the true minimum invariant average add the worst full-information loss at slope l. The latter is not computed. See the graph lifting theorem in the companion manuscript. Cost beyond the cover is cubic in the number of sites for search, quadratic for checking at fixed dimension in rational operations, excluding bit lengths. The shared squeeze resource limits apply.
