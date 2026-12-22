# Terminal rules for finite hidden-state dynamics

`belief_library` accepts the same JSON object through `dynacert::api::call`, the CLI and the Python binding. It compares terminal claims, discovers rules for staying inside a set forever and bounds optimal safety and eventual safety. A signal names the observed branch. It need not reveal the next state.

```python
import dynacert

problem = dict(states=3, safe=[0, 1], actions=[dict(
    cost=1, signals=[[[1, 0, 0], ["1/2", 0, "1/2"], [0, 0, 1]]])])
rules = dynacert.call("belief_library", dict(problem, task="discover"))["library"]
p = dict(problem, task="safety", horizon=1, prior=[0, 1, 0], library=rules)
r = dynacert.call("belief_library", p)
assert r["all_priors_exact"] and r["lower"] == r["upper"] == "1/2"
p["certificate"] = r["comparison"]["certificate"]
assert dynacert.call("belief_library", p) == r
```

## Model

Number hidden states, actions, signals and policy nodes from zero. For each action, supply its positive integer `cost` and a list `signals` of square matrices M[a,o]. Row i, column j gives the **joint** probability of observing o and moving to j from i. Each row summed over signals and next states must equal one. Use integers or rational strings. An empty action set is allowed only for comparison. Each signal list may be different. The agent knows its own actions, receives the next signal, and has no access to the true state. The initial prior is known. The state at time zero counts for safety.

## Comparing two installations

The default `task="compare"` takes `before` and `after`, each with `supports` (lists of state indices) and `budget` (remaining credits along every branch). The user must charge training, checking and installation in determining the two budgets. A plan may stop at any time and claim one of its supports. It earns one if the hidden state lies in the support, zero otherwise. The empty claim is always allowed. Nothing about infinite play follows from a user-supplied claim alone.

```python
d = dict(states=2, actions=[dict(cost=1, signals=[
    [["3/4", 0], [0, "1/4"]], [["1/4", 0], [0, "3/4"]]])],
    before=dict(budget=1, supports=[[0], [1]]),
    after=dict(budget=2, supports=[[0], [1]]))
r = dynacert.call("belief_library", d)
assert r["lower"] == r["upper"] == "3/32"
assert dynacert.call("belief_library", dict(d, certificate=r["certificate"])) == r
```

The result encloses the **maximum over all priors** of the positive part of the improvement in optimal expected score. Swap the arms to find the worst loss. A strict improvement without regressions requires positive gain and zero reverse gain. Scores are given for the witness prior. The root is node 0 of each plan. Each node either stops at a support or gives an action with a successor node per signal.

The implementation builds each layer from stop vectors and sums over signals of M[a,o] times a child vector at the remaining budget. Componentwise dominated vectors are dropped, including during partial sums. The returned policies and scores are exact. For each vector v in the new frontier, a probability mixture of the old frontier gives an upper bound from the largest coordinate of v minus the mixture. The maximum of these bounds and zero is valid on the whole simplex. Finite minimax shows that exact lower and upper witnesses exist. The shared LP backend only proposes distributions. Reconstruction can be inconclusive. An optional `certificate` bypasses optimization. It contains a `prior` and a sparse `cover`, one list of [old frontier index, positive weight] pairs for each new frontier vector. Replay rebuilds both frontiers and checks the probability laws and inequalities in rational arithmetic. The certificate certifies bounds, so a valid suboptimal certificate may give a wider interval.

## Learning and transferring rules

* `discover` takes `safe`, a list of safe state indices. It returns all maximal supports admitting one common policy for certain safety. Starting at the full safe set, take one predecessor per action by intersecting the permitted sources for each signal and discarding subsets after each intersection. Iterate to equality. The maximal supports have an action and a `then` index per signal. The empty support is retained if it is the only one. `support_work.stabilization` gives the first stable depth. `block` is this depth rounded up to at least one.
* `verify` checks only local closure of a nonempty `library`. Every support must be safe and every possible successor must lie in the designated next support. The result `valid_rules` establishes safety on the covered supports. It makes no claim of maximality. It needs no optimization or fixed-point iteration. In the other tasks, a supplied library must consist of exactly the maximal supports. Their completeness is rechecked by the predecessor recurrence. The rules transfer to any kernel with the same positive entries in the same positions, even at different probabilities. Numerical scores must be recomputed.
* `safety` takes `safe`, `prior` and an integer `horizon` h. Actions must cost one. Both endpoints kill paths once outside the safe set. The lower score is the best claim on a learned support by h. Each such claim can be followed by its continuation rule. The upper score counts survival after exactly h steps, with no early stopping. The supremum probability of always being safe lies between the two scores. For p equal to `min_positive` and K equal to `block`, the width at h+K is at most (1−p^K) times the width at h. Indeed, any K-step plan succeeds surely on a viable support, and on every other safe state loses at least p^K. Apply the h-step operator, which is monotone, subadditive and positively homogeneous. Only this task has that contraction guarantee.
* `eventual` asks to stay safe from some time onwards. It uses **all** transitions and compares learned-support scores at h and h+1. Both are lower bounds. Their limit equals the optimum because safety starting at date j increases to eventual safety as j increases, and the safety lower bounds converge uniformly for every suffix. If the two finite scores coincide for every prior, the Bellman recursion has stabilized. Otherwise the general upper bound remains one. A small or vanishing one-step gain at a single prior cannot justify an infinite-horizon error estimate.

The last two tasks compute an interval for the supplied prior. `at_prior` gives the two plans and scores. The nested `comparison` reports a separate worst-case gap or one-step gain and its witnesses. `all_priors_exact=true` certifies the infinite value on every prior. False means this check did not establish that conclusion. Provide both `library` and the nested `comparison.certificate` as top-level `certificate` for full replay. The controller used after a successful stop may be recovered by looking up the matching support in the library.

## Limits

`exact` means the reported interval is a singleton. `bounded` means only the displayed bounds are certified. `not_concluded` gives a work or reconstruction limit. Malformed requests fail. The returned limits include maximum sizes, maximum bit length of the joint denominator, numbers of candidates and conservative comparison counts. Counters on the support and vector recurrences are separate. They are independent of CPU timing. Policy search can be exponential. Rust checks the finite witnesses, conditional on the mathematical interpretation above. This command does not invoke Lean or certify that its own implementation is correct.
