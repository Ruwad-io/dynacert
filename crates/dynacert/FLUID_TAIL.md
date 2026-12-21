# Predicting Gaussian records after low-mode interventions

The command checks a sufficient analytic certificate, including a one-step
high-mode estimate. It does not simulate a field, infer the equation,
prove the existence of an orbit or validate measurements. A sample is a
vector of all retained real orthonormal coefficients with independent
Gaussian noise of standard deviation `noise` in each coefficient.

```python
import dynacert

request = dict(task="search", equation="ks", viscosity="303/2500",
               radius=1, tube=2, step_scale="1/24", forcing=1, offset="1/8",
               retain="1/4", noise=1, cutoff=1200, prefix=8, tolerance="1/100")
result = dynacert.call("fluid_tail", request)
request.update(task="verify", certificate=result["certificate"])
assert dynacert.call("fluid_tail", request) == result
```

All scalars are integers or rational strings up to 96 bytes. The positive
integer Fourier cutoff N fits u32. The number n of retained readings is an
integer from 0 to 512. The tolerance lies in [0,1].

## Equations and experiment

Use the mean-zero 2π-periodic odd scalar equation
u_t = -ν u_xxxx - u_xx + (u²)_x + f for `ks`, or incompressible 2D
Navier–Stokes with kinematic viscosity ν and projected forcing for `ns2`.
The supplied positive viscosity may be a lower bound for a known fixed
viscosity. Use normalized Haar measure and the Wiener norm (sum of
Euclidean lengths of Fourier coefficients). The initial norm is at most
R = radius. Write A = tube > R > 0. Take a positive s = step_scale
and use the physical time step t = ν s² with the supplied ν.

On each step a common policy chooses forcing with Wiener norm at most
F = forcing using past readings. Advance by t to z. Measure Pz plus
noise, where P keeps frequencies of length at most N. Set the physical
field to (I-P)z + r Pz + b, with r = retain in [0,1], Pb = b,
norm of b at most U = offset. Both F and U are nonnegative. Offsets can
depend on the current noisy reading. All actions preserve the phase
space and are measurable. There is no process noise. The controller must
have physical access to attenuate the actual low modes.

## Checks and verdicts

Set Λ = (1+ν)²/(4ν) for KS and zero for NS. For Λt < 1 let
B = 1/(1-Λt), a = 1/(1+νN²t), X = tF + sA² and l = 2BAs.
Require B(R+X) < A and l < 1. The semigroup is bounded on each mode
by B exp(-ν|k|²h) at times h up to t. Its divergence estimate integrates
to at most Bs. Convolution on the Wiener ball has difference constant
2A, also for the mixed L² estimate. Thus g = B/(1-l) bounds full L²
growth and q = Ba + lg bounds high-mode L² growth for common actions.
The flag `squeezing` checks q < 1. Using this passively over repeated
steps separately requires an invariant set inside the radius R.

High modes have Wiener norm at most H = B(aR+X). Require H+rA+U ≤ R
and c = (1-r²)q² + r²g² < 1. Orthogonality gives a squared distance
contraction by c for common histories. Drive the zero-input reference
with the actual history and simulate its future. The total squared
mean gap in noise units after n readings is at most
g² R² c^n / (noise² (1-c)). Gaussian composition bounds squared TV by
this divided by 2π, hence also by this divided by 6.

Search builds the rational witness directly. Verification recomputes all
bounds and rejects altered or extra fields. The squared TV bound is
rounded up to a multiple of 2^-128 and capped at one. `sufficient`
certifies the whole-record TV error of the prefix-preserving simulator
is at most the tolerance for every allowed policy and input.
`undetermined` means the estimates did not close or were too loose.
A failed tube check gives no negative conclusion. The implementation uses
GMP rational arithmetic for the entire certificate.
