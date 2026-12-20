# Certified planar returns

The commands below are available through both dynacert-call and dynacert.call. The Python binding passes the data to the Rust verifier. It accepts a dictionary or a JSON string and returns the corresponding type. Supply exact rational bounds as strings. A negative or missing verdict provides no conclusion. The checks use the existing interval flow, Taylor recurrence and Krawczyk judge.

## return_branch

Here is a radial example with angular speed one and radial velocity r(λ−r²/10).

~~~json
{
  "m":1, "box":[["-1/500","1/500"]], "lambda0":"0", "alpha":"1/4",
  "P":[[[0,1],[-1,0]],[[1,0],[0,1]],[[3,0],["-1/10",0]],[[1,2],["-1/10",0]]],
  "Q":[[[1,0],[1,0]],[[0,1],[0,1]],[[2,1],["-1/10",0]],[[0,3],["-1/10",0]]],
  "ray":["1/20","1/5"],"segments":[["1/10","101/1000"]]
}
~~~

Each term [[i,j],[a,b]] contributes (a+bλ)x^i y^j. Use degrees one through three. The optional nonnegative coefficient_radius adds independent real coefficient errors of this half-width to all 18 nonconstant coefficients. When it is positive the reference jet encloses the full family directly. The compensated midpoint and focal intersection optimizations apply only to zero uncertainty. The start segments must be strictly inside the ray. The reference parameter must be interior to the parameter interval. On success the angular speed is positive along the entire turn, the endpoint lies on the transverse ray, the displacement d strictly straddles zero on the two parameter faces, and d_λ > alpha > 0. Each initial radius x has one parameter Λ(x) for a closed orbit.

* With criterion graph the verifier reports a parameter enclosure on each segment and requires exact adjacency. It makes no claim about the slope.
* The default criterion monotone requires adjacent segments and strict, consistent signs of d_x(x,Λ(x)). The reported stability follows from positivity of the radial return derivative.
* With criterion one_maximum the end segments require d_x < 0 and d_x > 0 respectively. A segment that cannot exclude a critical point must have d_xx(x,Λ(x)) > 0. At any critical point the derivative of d_x along the branch equals d_xx. Therefore there is exactly one critical point and Λ has a nondegenerate maximum there. A local positive_curvature verdict by itself does not assert the existence of a critical point.

The lifted scalar equation uses normalized spatial Taylor coefficients and a mixed jet with one parameter direction. The Picard step encloses the same lifted system. When necessary it recomputes the midpoint jet with compensated interval corrections. A degree 40 focal polynomial supplies an optional independent intersection at a reference field with unit rotation. The reported intervals are numerical diagnostics. Use the sign verdict from the verifier for logical decisions.

## origin_slope and polar_barrier

Use the P, Q and m fields above with a positive radius for origin_slope. The linear part must be unit rotation plus λ times the identity, with constant higher coefficients. A successful result proves stability and the branch slope sign for **any periodic orbit contained in the disk**. Existence and containment require separate arguments.

For polar_barrier include box, ray, seed, radius and coefficient_radius. The last field is the common half-width of independent real errors in all 18 nonconstant coefficients of degrees one to three. Success proves a continuation criterion for a connected continuous family of regular first returns on the ray containing the seed. The caller must establish that family. The optional pair half_turn = [D,rho] tests the reciprocal radius variation on the ring and positive angular speed in the outer disk. The nested verdict applies independently to arcs of angular length at most π starting inside the smaller disk, in either direction.

## section, separatrix_loop and equilibrium_indices

For a polynomial planar problem the optional problem.cubic_radii array gives three nonnegative rational strings. Entry k−1 bounds each independent coefficient error of total degree k, including absent monomials. Both section and separatrix_loop enclose the added terms in the field and all derivatives. The errors are constant along each solution. Check that the response echoes cubic_radii. For the transformation X = s x with time unchanged, scale degree k errors and coefficients by s^(1−k).

The section task arc_chain requires one interval in s and an increasing list nodes starting exactly at its left endpoint, omitting the right endpoint. A success guarantees an impact strictly beyond each next node, including the final right endpoint. By Jordan separation no periodic orbit can intersect the closed chain. This applies only to planar autonomous fields with fixed parameters and a transverse straight segment.

For equilibrium_indices provide a planar polynomial problem, a parameter sub-box in box, a common independent error bound epsilon, a positive box radius and nine rational centers in coordinates (Re x, Im x, Re y, Im y). The command checks nine simple isolated complex intersections by strict Krawczyk inclusion. Bézout exhausts all roots. Conjugation and determinant signs identify the real equilibria and verify that the origin alone has positive index. This command uses epsilon directly. Do not combine it with cubic_radii.

## Regression tests

See tests/polar_branch.rs and tests/origin_slope.rs for internal analytic examples. Set DYNACERT_DATA to the external research data directory for tests/q03_cover.rs and tests/c2_wall.rs. The long tests require --include-ignored. The external data also exercise the order-13 wall in degenerate, including the exact norm lower bound wall_norm_lower and the fallback to a Bernstein bound when that lower bound does not suffice.
