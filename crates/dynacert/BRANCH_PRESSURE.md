# Certificates for branching control games

The Rust command `branch_pressure` prices the worst number of communication transcripts and the worst intervention cost jointly. It is also available through PyO3.

    import dynacert
    d = dict(task="search", messages=4, budget=1, base="33/32", last=256,
             states=[[[[[0,8,0]]], [[[0,2,2]]]]])
    ans = dynacert.call("branch_pressure", d)
    assert ans["verdict"] == "relaxed"
    d.update(task="verify", certificate=ans["certificate"])
    assert dynacert.call("branch_pressure", d) == ans

For the CLI use `dynacert-call branch_pressure request.json`. All logarithms below are binary.

## Game and encoding

A state contains actions. An action contains responses of the public adversary. Each response is a nonempty list of triples [destination, multiplicity, cost]. Every copy of every triple is a distinct possible label. The controller acts first, then observes the public response for free, then needs the current label exactly. All children are possible again from the next public state. Allow all initial states and arbitrary causal policies. The information cost is the log of the number of complete timed message transcripts for the worst initial state and worst adaptive public adversary strategy. Intervention cost is additive on each path. The rate region uses the closure over all block lengths.

Required fields include `messages` T >= 1 (the exponential of the bit rate), a nonnegative integer `budget` D per step, `base` b > 1 and positive integer `last` N. T and b are rationals written as integers or fraction strings. Multiplicities are positive integers. State indices start at zero. Costs are nonnegative integers. Use `task` search or verify. Verification requires a certificate.

## Guarantees

* `excluded` proves that (log T, D) is outside the closed region.
* `relaxed` proves that (log T + (D+1) log b, D + (log T + log b)/(N log b)) belongs to it. This does not certify the unrelaxed point. Both assertions can hold.
* `inconclusive` reports a resource limit during search. Invalid encodings and invalid witnesses are refused.

At each q = b^j, 0 <= j <= N, the map A takes the minimum over actions of the maximum over responses of the sum of multiplicity times q^(cost-D) times the destination coordinate divided by T. A lower certificate gives one index j and a nonzero nonnegative vector v with Av > v on its support. An upper certificate gives one positive vector u at every index with Au <= b u. Replay uses exact rational operations and checks every relevant row. No horizon iteration is performed on replay.

For the lower bound, iterate the strict inequality on the support. For the upper bound, choose the minimizing row in each state and telescope the inequalities through the tree. Monotonicity handles prices between grid points. The last price bounds every individual path cost, controlling prices beyond the grid. Combining one-price policies uses blocks chosen by cumulative excess above the two budgets. At an intermediate node assign each individual branch a bookkeeping probability proportional to q^cost times the destination potential. Its negative log adds along a path. The squared norm of the positive excess grows at most linearly in the number of blocks since each block opposes the current excess. Vanishing slack yields the closed region.

The proposal uses finite-horizon counting and componentwise minima and maxima of scaled iterates. Truncating small coordinates can isolate a growing component on a reducible graph. Search stops after at most 8192 steps per price or at the arithmetic size limit. Accepted tables have at most 512 states, 16384 triples, 4096 price intervals, input scalars up to 128 characters and N times any cost or D at most 65536. Potential numerators and denominators are capped at 131072 bits. These are implementation limits, not sign tolerances. The finite-table command does not parse circuits, compute hidden filters or verify arithmetic proofs.
