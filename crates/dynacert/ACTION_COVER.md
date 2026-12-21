# Message counts for two symbolic streams

One informed encoder knows both initial streams. Every register word
over m letters and every tape word over k letters is possible. In n steps
the register advances at each step. The tape either advances at each step
or only on normal steps (choose one convention). A normal step emits both
current letters. A paid step must name the current register letter
correctly and emits a blank. A message fixes the entire action word.
The encoder can refine messages beyond the action choice.

After receiving a message, the verifier must bound the maximum of an
arbitrary unknown table on the remaining possible output words, to error
strictly less than one for values in [0,1]. It must check all of them.
Even with arbitrary untrusted advice, an unread entry could have value
one on an accepting all-zero transcript. Planning and computation are free.

```python
import dynacert

d = dict(task="search", register=2, tape=4, length=60, budget=24,
         checks=str(2**60), messages=str(2**72))
r = dynacert.call("action_cover", d)
assert r["verdict"] == "sufficient"
assert dynacert.call("action_cover", dict(d, task="verify",
                                          certificate=r["certificate"])) == r
```

The two alphabet sizes are positive u32 values. Length n is between 1
and 1024. The maximum paid steps B = budget is an integer from 0 to n.
Checks L ≥ 1 and available messages M ≥ 0 are unsigned JSON integers or
decimal strings up to 20000 digits. The limit covers (mk)^n in full.

## Verified bounds

At t paid steps a message covers at most (mk)^n / m^t input prefixes
and at most L k^t, since the paid register symbols are fixed and there
are only t unseen tape letters per output. Thus the required number
of messages is at least the ceiling of the minimum over t in [0,B] of

    f(t) = max(m^t, (mk)^n / (L k^t)).

Search locates the first t where (mk)^(n-t) ≤ L, truncated to B.
The verifier checks it locally by the neighbouring inequalities. The
minimum is attained at that index or its predecessor by monotonicity.
For a minimizing t, pay first, send the register prefix, then the
index of a group of at most L normal output words in lexicographic
order. This needs m^t ceil((mk)^(n-t)/L) messages, less than twice the
unrounded lower bound. Search and verification use GMP integers.

The certificate includes the crossing, a minimizing paid count and
both integer endpoints. Verification rejects any change from the
canonical values. The verdict compares M against the interval.
`insufficient` means M is below its lower endpoint. `sufficient`
means M reaches the upper endpoint. Intermediate values are
`undetermined`. Equality of the endpoints gives the precise optimum.
This does not enumerate the actual output table.
