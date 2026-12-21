# Reachability of two posterior odds

`posterior_reach` decides whether a finite adaptive experiment on one
fixed hidden bit can end almost surely with posterior odds in the
two-point target {A, B}. All outcomes remain in the record. At each date
the likelihood ratio of every possible outcome conditional on the past
must belong to [1/K, K]. The experimenter can choose any such binary-input
channel, including an idle step. Each cap applies locally, in the order
given. A positive or negative verdict concerns this information model.

## Usage

```python
import dynacert

d = dict(task="search", target=["1/4", 4], start=2, caps=[2, 4])
r = dynacert.call("posterior_reach", d)
assert r["reachable"]
v = dict(d, task="verify", certificate=r["certificate"])
assert dynacert.call("posterior_reach", v) == r
d["caps"].reverse()
assert dynacert.call("posterior_reach", d)["distance_lower"] == "1/2400"
```

All inputs are exact integers or rational strings. Require 0 < A < B,
A ≤ start ≤ B and K ≥ 1. The input budget is 256 dates and 4096 characters
of rational data to limit exact arithmetic growth. Target and start
use odds, so an input x represents probability P(x) = x/(1+x).
The returned distance is in **probability** coordinates.

## Successful certificate

Nodes 0 and 1 are the A and B leaves. Each row, starting with node 2,
gives [one-based date, odds, left child, right child]. Children refer
to earlier rows or leaves. Begin at root, wait until the specified date,
split and continue at the selected child. A leaf waits until the end.
The verifier checks chronological order, odds bounds, straddling and
the initial point independently of the search. It returns the left
mixture probability w for each row. For parent probability p and left
and right probabilities a and b, w=(b-p)/(b-a). Given bit 1 the
probability of the left label is w a/p. Given bit 0 it is w(1-a)/(1-p).
The right probabilities are complements. Recompute the output from
the certificate before relying on any weights.

## Negative certificate

The posterior probability is a martingale. From inside a gap (A,B) in
the viable odds set one must reach both sides. The closest endpoints
suffice by the binary split above. Thus each cap K, read backwards,
adds the closed interval [B/K, A K] if nonempty. Only the gap containing
the initial point has to be retained. No subdivision or rounding is used.

A failure trace has one letter per date in reverse order. N means the
interval is empty. L and R retain the open gap to its left or right.
The verifier rechecks all strict comparisons. For a successful test
the same construction stores a policy for each new endpoint, sharing
the two earlier continuation nodes. There are at most as many nodes as
dates, even when the full viable set has exponentially many components.

The positive lower bound on expected distance to the terminal probability
pair uses the following argument. Write a=P(A), b=P(B), c=P(B/K),
d=P(A K), and define T(p)=max(0,min(p-a,b-p)). At an L step and p in
(a,c), the next probability Y satisfies b-Y ≥ (c-p)/K because the
derivative of Kp/(1+(K-1)p) is at least 1/K. Thus T(Y) ≥ (c-p)(Y-a)/K.
Taking expectations gives at least (c-p)(p-a)/K, hence (c-a)/(2K)
times the tent on (a,c). At R use reflection and factor (b-d)/(2K).
At N split at (c+d)/2 and apply the left or right estimate to obtain
factor (c-d)/(2K) for the unchanged tent. K=1 preserves the tent exactly.
Iterating gives the product of factors times the initial tent in the
remaining gap. Terminal distance dominates the last tent.

The command does not check physical instrument models, simulate quantum
states or optimise a payoff away from the specified two-point target.
