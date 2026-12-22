# Optimal cuts of a finite trace

The command `trace_cuts` decides whether a consecutive partition has price at most a given budget. Every block must be nonempty and contain at most `block_limit` steps. Every block costs `block_cost`. A forward dependency costs its weight **once** if its endpoints lie in different blocks, even when it crosses many cuts. Only this finite problem is checked. The caller supplies the dependencies and is responsible for connecting them to any underlying computation.

## Data

* `incoming` has one array for each step $v=0,\ldots,T-1$. An entry `u` gives a dependency from $0\le u<v$ of weight 1. An entry `[u,w]` gives a positive integer weight $w$. Repetitions add their weights.
* `block_limit` is a positive integer $M$. `block_cost` is a nonnegative integer $c$ with default 1. `budget` is a nonnegative integer.
* The integers are unsigned 64-bit JSON numbers with positions and block limit also fitting `usize`. We require $Tc+\sum w\le 2^{64}-1$.
* Supplying `certificate` requests replay without search. Unknown fields, malformed inputs and invalid certificates are refused.

`minimum` is the exact least price. `verdict` is `proved` if the minimum is at most the budget and `false` otherwise. Both outcomes include the same kind of proof. `blocks` counts blocks and `crossing_cost` is the total cost of separated dependencies in the returned partition. An empty trace costs zero with no blocks.

## Certificate

`cuts` starts at 0 and ends at $T$. Two successive values $a,b$ give the block $[a,b)$. `potential` has $T+1$ entries. Its first entry is 0 and its last is the price counted directly from the partition. For each legal block the checker requires
$$
      P(b)\le P(a)+c+\sum_{a\le u<b\le v} w_{uv}.
$$
Summing over a partition counts each separated dependency at the block containing its source. Thus $P(T)$ is a lower bound for all partitions. The upper bound is counted independently at the destination of each dependency. Feasible potentials can be different from the optimal prefix values.

Search takes the smallest right side at each $b$ in increasing order and records a minimizing start, choosing the earliest in a tie. Replay tests all inequalities using the supplied potentials. Both use a segment tree. At boundary $b$, the mass at $u$ is the remaining weight from $u<b$ to $v\ge b$. A node records the total mass and the smallest value of $P(a)$ plus the mass from $a$ through the end of the node. When joining two nodes add the total right mass to the left candidates. The query keeps starts from $\max(0,b-M)$ through $b-1$. Both passes take $O((T+E)\log(T+2))$ time and $O(T+E+1)$ memory with $E$ dependencies. Candidate sums use 128-bit arithmetic, including during replay with arbitrary caller-supplied potentials.

For each residue modulo $M$, cut at all interior boundaries of that residue. `periodic_average_floor` is the floor of the mean price over these partitions. For $T>0$ the mean is
$$
    c+\frac{c(T-1)+\sum_{u<v}w_{uv}\min(M,v-u)}{M}.
$$
There are $\min(M,v-u)$ distinct residues in $(u,v]$. The mean is an upper bound and can be strictly larger than the optimum.

## Example

```python
import dynacert

data = {
    "incoming": [[], [[0, 5]], [], [[2, 5]], [], [[4, 5], [0, 2]]],
    "block_limit": 3,
    "budget": 5,
}
report = dynacert.call("trace_cuts", data)
assert report["minimum"] == 5
assert report["periodic_average_floor"] == 9
assert report["certificate"]["cuts"] == [0, 2, 4, 6]
assert dynacert.call("trace_cuts", dict(data, certificate=report["certificate"])) == report
assert dynacert.call("trace_cuts", dict(data, budget=4))["verdict"] == "false"
```

The Rust integration test also enumerates every set of forward edges up to five steps, with fixed position-dependent weights, all limits from 1 through $T+1$ and two block prices. It compares with every legal partition and replays the certificates. The Python test covers both dictionary and JSON transport and a corrupt potential.
