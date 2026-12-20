# Exact periodic-orbit tests on the positive quadrant

Use `dynacert-lienard file.json`, Rust `api::call("lienard", &value)` or Python
`dynacert.call("lienard", json_string)`. The equations are

    s' = P(s) − Q(s) y
    y' = R(s) − S(s) y

All four inputs are exact polynomials in s and the declared parameters. The first
axis is s. The remaining axes follow the order of `parameters`. Each parameter
ranges independently over (0,∞) for `positive` or [0,∞) for `nonnegative`.
Coefficients are JSON integers or rational strings. Degrees are per axis.
The dense input limit is three parameters and degree four per axis. The
restriction applies to the representation, not the range of parameter values.

For example, the following input excludes all periodic orbits in s,y > 0.
The tilted damping is (s−1)², so its uniform lower bound is zero.

```json
{
  "mode": "dulac",
  "parameters": [],
  "P": {"deg":[2],"monomials":[[[2],1]]},
  "Q": {"deg":[1],"monomials":[[[1],1]]},
  "R": {"deg":[2],"monomials":[[[2],1]]},
  "S": {"deg":[0],"monomials":[[[0],1]]},
  "weight_num": {"deg":[0],"monomials":[[[0],1]]},
  "weight_den": {"deg":[0],"monomials":[[[0],1]]}
}
```

A `proved` result includes the conclusion and the checks that passed. For
`monotone` and `energy` it means there is at most one periodic orbit and
any such orbit is hyperbolic attracting. Existence is a separate issue.
A `not_concluded` result names the first unsuccessful sufficient condition.
Invalid input is refused. No branch infers the opposite dynamical conclusion
from failure of a sufficient condition.

## Why the checks suffice

Require P,Q,R > 0. Put dz/ds = −1/Q, h=P/Q, v=y−h, w=y+∫S dz,
N=SQ−P′Q+PQ′ and B=SP−QR (primes in these formulas differentiate in s).
Then ż=v, v̇=−g−fv, ẇ=−g and div X=−f in the (z,y) chart, with
f=N/Q and g=B/Q. For a constant r let k=f−rg. The weighted divergence
with weight exp(−rw) is −k exp(−rw).

* `dulac` takes r=`weight_num`/`weight_den`, independent of s, denominator
  strictly positive. It verifies k > 0 on both open sides of s=1. Continuity
  and Green's theorem exclude cycles, including cycles crossing the join.
* Both uniqueness tests require B=(1−s)C with C > 0 and N(1)<0. The unique
  equilibrium is a source. Set H=f/g. Every cycle surrounds it and crosses
  v=0 once on each side by transversality and the Jordan curve theorem.
  Both tests verify H strictly decreasing in s for s>1.
* `monotone` also verifies H strictly decreasing for 0<s<1.
* `energy` instead verifies N<0 for s>1, W=C/Q² nonincreasing, and
  ρ=N(0)/B(0)>0 with positive numerator and denominator. After removing a
  power of s, N−ρB must be quadratic in s−1 with signs (−,+,+) in ascending
  order. Finally M=(H−r)h must be strictly decreasing for 0<s<1 for both
  r=0 and r=ρ, hence also for intermediate r.

For the energy test the quadratic has roots a<1<b with 1−a>b−1.
If a cycle had maximum T≤b, the weighted divergence at r=ρ would force
its minimum below a. Along the rising arc from a to T, U=1+ρv satisfies
U̇+fU=k≤0 and ends at 1, hence stays positive. For G_z=g the derivative
of G+(ρv−log U)/ρ² is −kv²/U≥0. But G_s=(s−1)W(s), so reflection
about 1 gives G(a)>G(b)≥G(T), a contradiction. Thus 0<H(T)<ρ.

For either test start at r=H(T). The tilted damping k is nonpositive on
the part of the projection with s≥1. Green's theorem forces a positive
value on the other side. Increasing r slightly preserves that value and
makes k(T)>0. Monotonicity then gives two interior cuts k=0, one on
each side of 1, with k negative between them.

On the annulus outside this cycle and near its boundary, use the form
−k dz/v between the cuts (the segment v=0 there is inside the cycle).
Use (H−r)dw on the outer strips, except on the s<1 outer strip in energy
mode where the form is M(dy+(R/h)dz)/y. These forms agree at the cuts,
take value −k on X and have nonnegative exterior derivative in orientation
dz∧dy, strictly positive in the middle. For the last form the coefficient
is M_z/y+RM/(hy²)>0. Stokes implies that the divergence integral I strictly
decreases from any cycle to any larger one, since cycles run clockwise.

For completeness, on section s=1, v=u>0, write p(u) for the return. The
integral of the form along a nearby return arc equals
log(p′(u)p(u)/u)−r(p(u)−u) by the flow determinant. Its derivative is
strictly negative at the cycle by the same area sign applied to an
infinitesimal strip (initial determinant −u, section terms zero).
At a neutral cycle this derivative equals p″. Hence any cycle with I≥0
repels from within. A nearby inner orbit would have to tend to a smaller
cycle with I≤0 by Poincaré–Bendixson, contradicting the strict comparison.
All cycles attract hyperbolically. Two would enclose an equilibrium-free
annulus where a nonperiodic trajectory has a cycle as its negative limit,
which is impossible.

## Exact arithmetic

Signs are sufficient coefficient tests. The s basis is Bernstein on (0,1)
and powers of s−1 on (1,∞), or powers of s for a whole-half-line check.
Parameter monomials stay symbolic. Strict positivity requires nonnegative
coefficients and a positive term surviving when every closed parameter
vanishes together. The test uses neither subdivision nor floating-point
sampling. Reproduce the symbolic regression suite with
`cargo test --release -p dynacert --test lienard`.
