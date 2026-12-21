# Gaussian record prediction from a power-law Gram matrix

This command encloses a minimax **total variation** error. A kernel must
keep the actual first n scalar readings unchanged and simulate all
subsequent readings. It knows the protocol and does not know the input.
Take the worst error over an initial unit Hilbert ball, minimise over
simulators and then take the worst allowed feedback protocol. A small
upper bound limits the gain in any decision about the input with reward
in [0,1]. It is not a classification accuracy.

## Model assumptions

The reference experiment has independent standard Gaussian noise and
means given by the inner products of a unit-ball input with rows w[k],
starting at k=0. Set S = scale_squared > 0 and d = twice_power.

* `attained` requires the reference experiment in the menu with
  <w[i], w[j]> = S / (1+i+j)^(d/2). Each additional adaptive policy
  must admit a reference-input simulator such that the squared mean
  gaps along every shared history, summed from n on, are at most the
  squared norm of the reference tail operator.
* `dominated` only certifies the upper estimate. Absolute Gram entries
  bounded above by the same formula suffice for a fixed linear
  experiment. For adaptive protocols impose the corresponding pathwise
  energy bound. This contract makes no assertion of a matching witness.

These are mathematical assumptions. The command does not reconstruct
the rows from measured data, infer a PDE, or validate the assumptions.

## Calling from Python

```python
import dynacert

d = dict(task="search", contract="attained", twice_power=3,
         prefix=10000, scale_squared=1, tolerance="1/100")
r = dynacert.call("gram_tail", d)
assert r["verdict"] == "insufficient"
v = dict(d, task="verify", certificate=r["certificate"])
assert dynacert.call("gram_tail", v) == r
```

Prefix is the number of readings retained (0 to 2^50). The integer d is
between 1 and 128. Use integers or rational strings up to 2048 characters
for S and tolerance. Tolerance lies in [0,1]. Search picks a witness
index where needed. Verification accepts any supported nonnegative row
index up to 2^52 with the correct recomputed enclosure. Else the index
must be null. Recompute the verdict for the desired tolerance. The same
interval can serve different tolerances.

* `sufficient` means the upper bound is at most the requested tolerance.
* `insufficient` means the lower bound is strictly greater.
* `undetermined` means the enclosure leaves the question open.

## Why the certificate works

With exact Gram entries, d=1 admits inputs producing non-square-summable
means. Infinitely many measurements distinguish a continuum of scalar
multiples exactly, whereas finite prefix laws are mutually equivalent.
The worst simulation error is one. At d=2 the Gram operator is S times
the Hilbert matrix of norm and essential norm pi. Finite prefix removal
leaves this norm unchanged. Infinitely many orthogonal tail alternatives
of any size below sqrt(S pi) can be selected in the kernel of the prefix.
A list decision on these alternatives gives the matching lower bound
erf(sqrt(S pi/8)). The same value is an upper bound under domination.

For d>2 a trace bound gives tail energy at most

    T = S (2n+1)^(-d/2) (1+(2n+1)/(d-2)).

For a proposed index l, take opposite inputs along the normalised row
w[l]. Let C = S (2l+1)^(d/2). Integral comparison gives tail energy
at least L and prefix energy at most U, with

    L = C / ((d-1)(1+n+l)^(d-1))
    U = C ((1+l)^(-d) + 1/((d-1)(1+l)^(d-1))) - L.

The overlap of prefix laws times half the TV separation of tail laws
gives the lower bound erfc(sqrt(U/2)) erf(sqrt(L/2))/2. Search rounds
the continuous maximiser of L down to floor((dn+1)/(d-2)). Simulation
with the zero input gives the upper bound erf(sqrt(T/8)). Under
feedback, the same inequality follows by padding the conditional
Gaussian experiment to a fixed squared mean gap.

The squares of T, U and L are computed over GMP rationals. MPFR uses
192 working bits, directed fourth roots and directed error functions.
The decreasing complementary error function receives an upper argument
for a lower result. Both final endpoints are rounded outwards on a
2^-128 grid. The analytic estimates and the arithmetic implementation
are separate from any Lean proof.

## Optional sharpening

Set the boolean `hilbert_schmidt` to true for both search and verification
to use a stronger bound on the Gram norm when d > 2 and n ≥ 1.
Replace T² by the smaller of T² and S² (2n)^(2-d) / ((d-1)(d-2)).
Indeed the squared Hilbert–Schmidt norm is at most the sum of
S² (2n+1+i+j)^(-d) over i,j ≥ 0. On each unit square Jensen bounds the
value at its centre by the integral. The full quadrant integral gives
the stated rational expression. No change to lower bounds or historical
certificates with the flag omitted.
