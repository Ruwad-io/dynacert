# Conditional sign of topological entropy from noisy images

Call `dynacert.call("entropy_probe", model)` or `dynacert-call entropy_probe input.json`. All distances and tolerances are nonnegative integers or exact rational strings. Indices start at zero. Search and verification share the same graph test.

~~~json
{"task":"search","mode":"bilateral","radius":0,"variation":0,
 "image_error":0,"site_error":0,"shadow_step":0,"shadow_radius":0,
 "expansivity":"1/2","site_distance":[[0,1],[1,0]],
 "image_distance":[[1,0],[0,1]]}
~~~

This is a two-point flip. The result is zero entropy and at most two chain recurrent points. To replay set task to "verify" and supply the nested certificate. Replay recomputes the canonical test. The regression suite also includes a positive example on the binary shift, a duplicate-site case where counting graph paths would be misleading, a damaged witness and an insufficient-margin case.

## Premises supplied separately

The object is a continuous map F of a nonempty compact metric space. For mode "forward" two points within the positive expansivity bound s at all nonnegative iterates must agree. For mode "bilateral" assume a homeomorphism with this property over all integer times.

1. The sites c_i form an r-net, with r = radius. For distances at most r, the variation bound w controls the distance between the images.
2. Each image_distance[i][j] estimates d(F(c_i),c_j) within image_error e. Each site_distance[i][j] estimates d(c_i,c_j) within site_error f, symmetrically.
3. Every cyclic list of length n with every step error at most shadow_step is followed within shadow_radius by an orbit whose point satisfies F^n(x) = x, at the same time indices. Only this one tracing scale is used.

The program cannot infer those statements from the tables. It checks shapes and simple consistency conditions, but does not check realizability, metric axioms, expansions, geometry of a net or existence of periodic tracing. A proved verdict is conditional on all premises. There is no Lean proof here.

## Decision and certificate

Insufficient scale separation returns not_concluded. The required inequalities are

    r + w + 2e <= shadow_step
    4 max(r, shadow_radius) + 2f < s.

Use the graph i -> j when image_distance[i][j] <= r+w+e. Sites are near when site_distance[i][j] <= 2 max(r,shadow_radius)+f. Each nearest-site orbit follows the graph. Every closed walk is traced by the periodicity premise. By compactness, every infinite path inside a cyclic strongly connected component is traced. Two paths trace the same point exactly when they remain near synchronously, by expansivity. Their quotient is the chain recurrent set, since arbitrarily fine cyclic pseudo-orbits yield periodic points converging to their base points by the same expansivity argument. Invariant probabilities give recurrence full mass.

For each component choose depths from one root and compute the gcd of absolute internal edge differences depth[i]+1-depth[j]. The gcd is the period. A zero value marks a transient singleton. In a cyclic component the residues modulo the period advance by one along every edge. If each pair in each residue is near, the quotient collapses to at most one point per residue. The certificate gives component IDs and residues, with null for transient sites. The verdict proves zero entropy and the given upper bound on the number of chain recurrent points.

A non-near pair in one residue proves positive entropy. In the product graph there are synchronized paths from the diagonal root to this pair and back, by equalizing path lengths with closed walks. Each leg has length at most N²−1 for N sites. Concatenations of the two resulting equal-length loops trace distinct orbits when their binary choices differ. The certificate gives the offending pair, component period and an upper bound on the iterate carrying an embedded binary full shift. The period is the graph component period, not the length of these loops. The test does not construct the loops or compute entropy to numerical precision.

The module uses graph::scc, then tree depths and gcds. Search and replay take O(N²) graph operations, comparisons and gcd calls, excluding rational bit costs and validation of premises. The fixed site cap is 1024. More details in Theorem E2 of the Entropie research note.
