# Strict votes and uniform samples

The `profile_vote` command takes a nonempty rectangular `hits` array of strings. A row is a predictor. A `+` is a correct answer at a column and a `-` is an error. The caller supplies the hit table, including the ground truth comparison. The command checks only this finite table.

Let $N$ be the number of columns and $H$ the number of rows. The integer `sample_size` is $1\le r\le N$ and `inverse_margin` is an integer $k\ge4$. Write $a=1/k$, and let $b$ be the number of binary digits of $N$. The integer parameters and $L=2k^2 b$ must fit in `usize`.

**Question.** Does a nonempty list of at most $L$ rows, allowing repetitions, have a strict majority of correct answers on at least $N-r+1$ columns? Ties are errors.

## Reports and proof replay

* `proved` includes `certificate.vote`, a list of zero-based row indices. `errors` lists the columns with at most half the votes correct.
* Otherwise `certificate.sample` gives exactly $r$ distinct zero-based columns with the weighted bound below. `row_hits` and `sample_max_hits` count unweighted hits there. A small sample maximum generally leaves the strict vote question open. The result is then `not concluded`.
* The result is `false` only if at least $r$ columns have zero hits (`uncovered`), or no row has more than $(N-r+1)/2$ hits over the full table (`all_max_hits`). A successful vote would need more than this many hits per row on average.

`max_votes` is $L$. Add the returned `certificate` to the input for replay. A different valid certificate may give a different conclusion when the search was inconclusive. The checker recomputes all hit counts or strict majorities and validates the sample condition independently of the search trajectory. Unknown fields, invalid tables, indices, lengths or certificates are refused.

## The two finite guarantees

For a sample $S$ of size $r$, let $c_i$ count the hits of row $i$ there. Use weights $w_i=(1+a)^{c_i}$, their sum $W$, and $X_j$ the sum of weights of rows correct at column $j$. The checker requires
$$
                  2X_j < (1+3a)W\qquad (j\in S).
$$
Hence the weighted mean of $c_i$ is below $r(1+3a)/2$. The inequality $\log u\le u-1$ applied to $u=W/(H w_i)$ gives
$$
    \max_i c_i \le \frac{\sum_i w_i c_i}{W}
                        + \frac{\log H}{\log(1+a)}.
$$
In particular $\log H\le a^2 r/4$ implies $\max_i c_i < r(1/2+2a)$. The reported maximum is exact even when this estimate is weak.

Search first tries individual rows. If the sample condition fails at $x\in S$ and some $y$ outside has $2X_y<(1+a)W$, exchange $x$ for $y$. The change in $W$ is at most $a(X_y-X_x/(1+a))<-a^2W/4$ for $k\ge4$. There are at most $4kr$ exchanges since $H\le W\le H(1+a)^r$.

Otherwise all columns outside $S$, and $x$ itself, have weighted hit fraction at least $(1+a)/2$. Start those columns at weight 1 and all others at zero. Repeatedly choose a row maximizing the total weight hit. Divide each hit weight by $1+a$ and multiply each missed weight by $1+a$. The total contracts by a factor at most $1-a^2/2$ per step. After at most $L$ votes it is below 1. A tied or missed target column would have weight at least 1.

The implementation multiplies the first weights by $k^r$ and the vote weights by $k(k+1)$ per step, so every operation uses integers backed by GMP. No tuning parameter or numerical tolerance is needed. Each exchange or vote scans the table. The integers can grow to $O((r+L)\log(k+1)+\log(HN+1))$ bits. The bound $L$ is quadratic in the requested inverse margin.

## Example

```python
import dynacert

data = {"hits": ["++-", "+-+", "-++"], "sample_size": 1, "inverse_margin": 10}
report = dynacert.call("profile_vote", data)
assert report["certificate"] == {"vote": [0, 1, 2]}
assert dynacert.call("profile_vote", dict(data, certificate=report["certificate"])) == report
assert dynacert.call("profile_vote", dict(data, inverse_margin=4))["verdict"] == "not concluded"
assert dynacert.call("profile_vote", dict(data, hits=["+-", "-+"]))["verdict"] == "false"
```
