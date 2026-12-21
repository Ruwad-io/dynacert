# Worst coercivity from modal data

For block energies p >= 0 summing to one, bound the minimum of

    F(p) = diagonal · p - 2 sum_e sqrt((a_e · p)(b_e · p)).

A positive minimum gives a uniform floor for any form known to dominate this expression. The minimum is exact for losses realized by independently chosen norm-one-or-less contractions between the two weighted copies of the input per channel. If directions or phases are constrained, a negative minimum only refutes the proposed comparison.

    import dynacert
    q = dict(task="search", diagonal=["101/100","101/100"],
             channels=[[[1,0],[0,1]]])
    ans = dynacert.call("modal_floor", q)
    assert ans["verdict"] == "positive"
    q.update(task="verify", certificate=ans["certificate"])
    assert dynacert.call("modal_floor", q) == ans

The CLI takes the same object on standard input via `dynacert-call modal_floor -`. Give integers or exact fraction strings with at most 160 characters, 1 to 512 diagonal entries and 0 to 512 pairs of nonnegative weight vectors. Include the requested floor by subtracting it from every diagonal before the call. For a coupling -2 c sqrt(p_i p_j) put c in position i of a and position j of b. For a product of group norms put c on each respective group.

## Search and replay

Clarabel proposes positive t and a dual mass. The cone ||(t-s,2)|| <= t+s encodes ts >= 1 with positive t,s. On solver failure search can return a fallback witness. Only the exact judge determines the verdict.

A certificate contains one strictly positive multiplier per channel and a nonnegative vector of mass with positive total. The judge normalizes mass, then computes

    lower = min_i (diagonal_i - sum_e (t_e a_ei + b_ei/t_e))
    upper = diagonal · p - 2 sum_e floor(2^128 sqrt(A_e B_e)) / 2^128

where A_e and B_e are the profile averages. The lower bound follows by a square, and the upper bound uses integer square roots rounded down. Verification ignores all optimizer state. A different valid certificate may give a wider interval. Positive and negative require strict endpoints. Zero requires two equal zero endpoints. All other cases are inconclusive. The finite precision of the proposal and dyadic upper certificate can leave a strict problem unresolved. No subdivision is attempted.

For diagonal [1,1] and the same channel, verify multipliers [1] and mass [1,1] to get exact zero. A zero multiplier is malformed. With multipliers [2] and mass [1,0] the certificate is valid but inconclusive.

The user must establish the profile bounds and control any omitted indices. This command checks a finite table and does not formalize a PDE or a field theory.

## Optional continuous control

Provide controls as a nonempty array of at most 512 nonnegative vectors. Each is the diagonal damping achieved by spending the entire budget on that profile. The controller chooses a single convex combination before the worst energy distribution is revealed. The judge normalizes the extra certificate vector shares to sum to one. The lower bound adds this feasible damping to the rows. The upper bound adds the largest control average against the mass. That average bounds the performance of every fixed design on this distribution.

For diagonal [0,0,-1], channels [[[1,0,0],[0,1,0]]] and controls [[2,2,0],[0,0,2]], shares [1,1], multipliers [1], mass [1,1,2] certify the best floor is zero. Increasing both profiles by a factor of 3/2 gives a positive margin. This is continuous allocation with no discrete rank constraint.
