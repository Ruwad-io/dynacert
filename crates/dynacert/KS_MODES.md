# ks_modes

A sufficient rational test for observing the global attractor of the real odd, 2π-periodic equation
`u_t = -nu u_xxxx - u_xx + (u²)_x + h`. The sine basis has norm one in the normalized L² norm.
Use one fixed viscosity and one fixed odd, time-independent force of norm at most 1/16.
An interval means that the same cut works for every fixed viscosity in that interval.
No statement compares two viscosities or a time-dependent parameter.

```python
import dynacert

request = dict(task="search", nu="303/2500", nu_max="7/50",
               fit=dict(time="1/100", noise=0, residual=0, force_error=0))
result = dynacert.call("ks_modes", request)
assert result["modes"] == 14
check = dict(request, task="verify", certificate=result["certificate"])
assert dynacert.call("ks_modes", check) == result
```

The same JSON works with `dynacert::api::call("ks_modes", &input)` and
`dynacert-call ks_modes input.json`. Use integers or rational strings, never floats.
Omit nu_max for a single viscosity. Both fit and nu_max are optional.

## Meaning of a proof

Search checks a fixed three-harmonic absorbing background by exact Schur elimination
and tries successive cuts through 128. Verification reconstructs the inequalities at
the claimed cut and compares the entire witness, using the same Rust code. A refusal
or a failed search gives no negative dynamical result. The first accepted cut is
specific to this test. It need not be minimal. Endpoint background tests interpolate
before taking Schur complements. Signed gaps grow with viscosity and the weighted
tail estimate decreases. The sign of the nonlinear term matters.

Under the analytic lemmas in *Fourteen Fourier modes and constrained entropy for
the Kuramoto–Sivashinsky equation*, the first m sine coefficients determine the state
on the attractor with inverse Lipschitz constant at most √2. This does not justify
discarding higher modes in the differential equation. The checker performs no
time integration, entropy optimization or test that a field lies on the attractor.

## Conditional reconstruction error

In fit, all four quantities are nonnegative. At time t, the true field is on the
attractor. A trial follows the **prepared** equation in the paper from a pure
low-mode initial field, at the same viscosity, with a possibly different admissible
stationary force. Supply bounds on projected measurement noise, projected terminal
residual against the measurement and the norm of the force difference. Include
numerical errors in those bounds. The caller must validate them independently.

The fit part of the proof bounds the squared full-field error by the sum of

- 100 times 2^(-b), where b = min(4096, floor(1000 γ t / 347)),
- twice the square of noise plus residual taken together,
- force_error² / (4 c γ), for the certified cone dissipation c.

Here exp(347/500) exceeds 2 by the Taylor polynomial through degree five.
The dyadic cap weakens the estimate at long times. The cone and terminal
bounds follow from the integrated difference inequality. Verification detects
a modified residual and a stale witness, but cannot detect false input data.
