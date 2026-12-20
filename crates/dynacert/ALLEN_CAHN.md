# A uniform signed-mean certificate for a forced Allen–Cahn equation

The Rust command `allen_cahn` checks rational inequalities. It uses no numerical time integration. The analytic implication below is a paper proof and has not been formalized.

## Contract

Use real periodic functions on the circle, normalized integral and normalized $L^2$ norm. On each step of duration $T>0$, start from the current state and solve
$$
 u_t=u_{xx}/2+P_m(u-u^3+f_0+f_1\cos x).
$$
Here $P_m$ is exact orthogonal projection onto frequencies up to $m\ge1$, or the identity for the PDE. Use initial states in that space ($H^1$ for the PDE), and after each step allow an arbitrary change of norm at most $r$ within the state space. The cost $b_T$ is the time average **during** the step of $\Psi(u)=2\int u\cos x-\tau$. There is no noise in the cost. The same witness works for every truncation and the PDE.

The reference is $v=C+B\cos x$. Supply the following JSON to the CLI or `dynacert.call("allen_cahn", data)` in Python.

```json
{"task":"search","constant":"19/16","cosine":"1/400","force_constant":"1995/4096",
 "force_cosine":"955/102400","threshold":"1/1000","step":"1/320","noise":"3/100000000"}
```

The fields correspond to $C,B,f_0,f_1,\tau,T,r$ in that order. Use integers or rational strings. To replay, set task to `verify` and supply the returned certificate with positive weight and exact lower bound. A positive bound returns `proved`. A nonpositive one returns `not_concluded` and implies no negative claim. Invalid inputs and violated coercivity assumptions are rejected.

## Proof

Require $d_* = |C|-|B|>0$ and $\alpha=3d_*^2/4-1>0$. The norm of the equation's residual at $v$ is at most
$$
 \eta=|f_0+C-C^3|+|f_1-(3C^2-1/2)B|+B^2(3|C|+|B|).
$$
Expand the cube and use orthogonal projection. For $d(t)=\|u(t)-v\|_2$, testing by $u-v$ gives
$$
 (d^2)'/2\le-\alpha d^2+\eta d
$$
since $u^2+uv+v^2\ge3v^2/4$ pointwise and diffusion dissipates. This energy estimate applies also to the PDE by the same integration by parts or the Galerkin limit. Thus $d'\le-\alpha d+\eta$ in the integrated sense, by regularizing the norm at zero. In particular $d(T)\le\overline d+\eta T/2$ by averaging $d(T)\le d(t)+\eta(T-t)$. The overbar denotes a step average.

For any $k>0$, $g(u)=k\|u-v\|^2$ and displaced endpoint $u_+$, one has
$$
 b_T+g(u)-g(u_+)
 \ge B-\tau+2kT\alpha\overline{d^2}
 -(3/2+2kH)\overline d-krH,\qquad H=T\eta+r.
$$
Indeed $2\|\cos\|_2=\sqrt2<3/2$, and the endpoint loss is at most $k(2r d(T)+r^2)$. Completing the square gives the checked constant
$$
 B-\tau-\frac{(3/2+2kH)^2}{8kT\alpha}-krH.
$$
Summing steps and using $g\ge0$ proves the same lower bound on the liminf mean without a state-radius premise. Search tries $k=3/(4H)$ when $H>0$ and $1/(T\alpha)$ otherwise. If that fails, multiply the lower bound by k. Its sign is that of $-a+pk-qk^2$ with $a=9/(32T\alpha)$, $p=B-\tau-3H/(4T\alpha)$ and $q=H^2/(2T\alpha)+rH$. For $p\le0$ no positive k works. Otherwise try $p/(2q)$ if $q>0$ and $2a/p$ if $q=0$. Thus search finds a strictly positive bound whenever any weight works in this scalar inequality. It does not decide the optimality of the underlying energy estimate.

A useful comparison is the Lipschitz potential $3d/(2T\alpha)$. The integrated inequality for $d$ gives the bound $B-\tau-3H/(2T\alpha)$ directly. At the search weight for $H>0$ the additional cost of using a quadratic potential is exactly $3r/4$. The command verifies the quadratic witness only.
