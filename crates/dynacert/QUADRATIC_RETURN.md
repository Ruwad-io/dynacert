# A quadratic return with a mean and a spatial tail

Run dynacert-call quadratic_return input.json or dynacert.call("quadratic_return", request).
The output bounds the entropy of **all stationary laws** of the model below
under a prescribed interval of positive-sign frequencies. The bound is
sharp. It is not a statement about basins, physical measures or inference
from a finite record.

~~~json
{"task":"search","model":"neumann","dimension":1,"offset":[16,20],"min_diffusion":12,"forcing_bound":"1/2","frequency_interval":[[0,1],[1,4]]}
~~~

For the scalar version use

~~~json
{"task":"search","model":"scalar","offset":[16,20],"frequency_interval":[[0,1],[1,4]]}
~~~

## Mathematical input

Use a phase of period two moving at unit speed. Use nonnegative smooth
pulses alpha and beta with integral one each, supported strictly inside
(1/4,1) and (1,3/2) respectively. On the Neumann cube [0,pi]^d the equations
are

~~~text
u_t = D Laplacian(u) - pi alpha v / 2 + beta (A - v^2 + sum_j eps_j cos(x_j))
v_t = D Laplacian(v) + pi alpha u / 2
~~~

The scalar model drops the Laplacian and the spatial forcing. The inputs
bound the constant A in offset, D from below by min_diffusion and
sum_j |eps_j| from above by forcing_bound. These coefficients are fixed
throughout each trajectory. Dimension defaults to one for the PDE.
The state space consists of continuous fields with the phase included.
The sign is that of the spatial mean of u at phase zero. The observation
is the stationary probability of a positive sign at that section, given
by two rational endpoints [unsigned numerator, positive denominator].
Equivalently use a smooth cutoff of that mean, zero below minus sign_gap
and one above sign_gap, times a nonnegative sensor pulse of integral two
supported in (0,1/4).

## Proof contract

See *Sharp entropy bounds from partial observations of a reaction–diffusion
system*, Theorem 1 and Corollaries 2 and 3. A rotation followed by a
triangular shear gives a second-order recurrence. Positivity excludes
large recurrent means and bounds all spatial modes using the mean of a
square. The program checks a rational box, a strictly positive sign gap
and a uniform contraction for fixed histories at every sign sequence.
The analytic reduction of the differential equation, stationarity
argument, fixed point theorem and suspension entropy formula are
mathematical dependencies. No integration of a user-supplied field
or numerical search for an attractor is performed.

For the product cube the proof uses q >= d exp(-D/2). With b=ceil(log2 d)
we have d exp(-b) <= 1. The checker uses the reciprocal of the degree-seven
Taylor sum for exp((min_diffusion - 2b)/2) on a positive argument. This is
conservative. Bounds on the mean and tail round up to integers and the
sign gap rounds down to a half-integer. Search only proposes bounds.
Exact rational inequalities must all pass, including the escape and
stationary tail estimates, before using the binary entropy calculation.
Failure is a refusal to conclude.

## Output

The attaining positive frequency p is the admissible point closest to
one half. Push the stationary independent Bernoulli law with this frequency
through the unique trajectory coding and choose a uniform phase. The
maximum entropy per unit physical time is the sum, over entropy_terms_per_time,
of weight times the natural logarithm of log_argument. The nested
[sofic_frequency](SOFIC_MME.md) certificate concerns the binary shift
per return. The period of two divides those weights by two. With the
examples above p = 1/4 and the answer is (3 log(4/3) + log 4)/8.

For deterministic replay set task to verify and supply the returned
certificate with the same input. A mismatch or failed inequality is an
error. The reconstruction shares the search implementation. Do not infer
that a refusal establishes absence of a stationary law or of chaos.
