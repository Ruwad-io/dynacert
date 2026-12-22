# Small covers of finite events

The `test_cover` command looks for a short list of points such that every event contains at least one of them. Different events may be hit at different points. The bound comes from the input probabilities. The search makes no claim to minimize the length.

## Data

Choose one representation.

* `hits` is a nonempty rectangular list of nonempty strings of `+` and `-`. Rows are events. Columns are possible points. A plus means that this point hits this row. Optional `weights` are strictly positive column weights in the same order, as unsigned integers or decimal digit strings. The default assigns unit weights.
* `events` is a nonempty list of objects with `positions` and `table`. Each event depends on a strictly increasing list of unsigned 64-bit position labels. Its sign string has one entry for every local binary pattern in lexicographic order, first position most significant. A constant event has an empty list and a single sign. A point is a word on the sorted union of the positions, with one independent fair bit at each position. The algorithm uses only the supplied local truth tables. The union can have far more positions than any single table.

`positions` in the output is this sorted union in the second representation and `null` in the first. All indices start at zero.

## Guarantee and replay

Let $m$ be the number of events and $p$ their minimum hit probability, returned as the reduced rational string `min_hit`. With positive weights, $p=0$ holds exactly when an event is empty.

* If $p=0$, `verdict` is `false` and `certificate.empty_row` names an empty event. No list covers it. The length bound is `null`.
* Otherwise let $r_0=m$ and $r_{i+1}=\lfloor(1-p)r_i\rfloor$. The first $i$ with $r_i=0$ is `bound`. A `proved` result gives at most that many points in `certificate.columns` or `certificate.words`. The list `remaining` counts events still unhit after each successive point. When $p\ge 1/2$ and $m\le 2^b$, the bound is at most $b+1$.

Add the returned `certificate` to the original input to replay. Replay checks the size bound and coverage of all original rows, or directly verifies emptiness of the named row. It also recomputes probabilities and counts. A different cover within the same bound is allowed. The checker does not require the greedy order or a per-step decrease. Invalid fields, signs, labels, weights, dimensions and certificates are rejected.

## Search

For $r$ unhit events the average number hit by a point is at least $p r$. In matrix mode choose a column attaining the largest count. In local mode fix coordinates in increasing order and choose a bit preserving or increasing the conditional expected count. For each incident live event the candidate halves of its remaining table have equal length. Compare the sums of their exact hit fractions, choosing zero on ties. Terms from all other events cancel. At the end the conditional expectation is the actual number hit. Thus the remaining count is at most $\lfloor(1-p)r\rfloor$ at each search step. All choices use integer or rational arithmetic.

In a local search step each event's consecutive table intervals at least halve on each incident position. The number of signs examined is at most twice the total local table size, plus lookup and incidence work. There is no iteration over the full cube. Storage includes the input tables, incidence lists and output points. Matrix mode scans at most the full matrix per step. Replay iterates the original events against the certificate until each is hit.

## Examples

```python
import dynacert

# A hit may denote a test rejecting a candidate proof.
p = {"hits": ["+-+", "-++", "++-"]}
r = dynacert.call("test_cover", p)
assert r["verdict"] == "proved" and r["bound"] == 2
assert dynacert.call("test_cover", dict(p, certificate=r["certificate"])) == r

# A hit here means that a word realizes a required local pattern.
q = {"events": [
    {"positions": [3, 5], "table": "-++-"},
    {"positions": [5, 9], "table": "-++-"},
    {"positions": [3, 9], "table": "-++-"},
]}
r = dynacert.call("test_cover", q)
assert r["positions"] == [3, 5, 9] and r["min_hit"] == "1/2"
assert len(r["certificate"]["words"]) == 2
assert dynacert.call("test_cover", {"hits": ["--", "++"]})["verdict"] == "false"
```

The three pairwise inequality events cannot all hold on a single word. The two-word certificate covers all three. No proof oracle or generation of a verifier from a program is assumed by this interface. The operation checks only the supplied finite events.

Rust and the CLI use `dynacert::api::call("test_cover", &data)` and `dynacert-call test_cover -`. Both Python transports of `dynacert.call` use the same Rust entry point.
