# Three-state word optimization with a compressed certificate

`dynacert::api::call("orbit_horizon", &input)` and `dynacert.call("orbit_horizon", input)` use the same Rust search and verifier.

Choose a finite sequence of letters without observing the state. Each letter is a rational row-stochastic 3 by 3 matrix. Apply the matrices from left to right to an initial probability row. For each terminal readout $f$, the objective is

$$
 V_H(\mu,f)=\max_{|w|\le H}\mu M_w f.
$$

Omit `horizon` for the supremum over all finite words. The empty word is always available. There are no temporal constraints, intermediate rewards or observations. Different readouts can select different words. A single certificate works for **every** prior and readout.

```python
import dynacert

d = dict(prior=[1, 0, 0], tolerance=0, horizon="5",
         letters=[[["1/2", "1/2", 0], [0, 1, 0], [0, 0, 1]]],
         readouts=[[0, 1, 0]])
r = dynacert.call("orbit_horizon", d)
assert r["verdict"] == "exact"
assert r["answers"][0]["lower"] == "31/32"
d["certificate"] = r["certificate"]
d["readouts"] = [[-1, 2, -3]]
q = dynacert.call("orbit_horizon", d)
assert "search" not in q
assert q["answers"][0]["upper"] == "61/32"
```

For the same letter, omitting `horizon` and requesting `tolerance="1/1000"` gives a lower bound of $16383/16384$ and an upper bound of one for $f=(0,1,0)$. Here no finite word attains one. The upper endpoint alone cannot decide attainability.

## Input and output

- `prior` is a probability triple. `letters` is a list of at most 24 matrices. Optional `readouts` holds up to 32 signed rational triples. Use JSON integers or rational strings up to 64 bytes. Floating point data are rejected.
- `horizon` is an optional nonnegative integer or a decimal digit string of length at most 512. The required `tolerance` is in $[0,1]$ per unit of readout oscillation. Zero requests exactness, with a bounded fallback.
- `max_products` sets a cap from 0 to 65,536 on matrix pairs **per pass**. The effective cap in `plan.product_budget` also limits the product of the pair count and the grid bit scale. Search and verification count pairs separately. Neither counter includes scoring or input parsing.
- With `certificate` present the command only checks the submitted table. Without it, search emits a table and invokes the checker on that representation. Incorrect data and failed checks raise an error.

Each answer certifies

$$
 \mathrm{lower}\le\mu M_{\rm witness}f\le V_H(\mu,f)\le\mathrm{upper},
 \qquad
 \mathrm{width}\le\mathrm{gap}\,(\max f-\min f).
$$

The same convention applies to the free supremum. `entry` indexes a witness in the last block and `length` counts real letters. A null index selects the empty word. Rounding can make the lower bound smaller than the witness score. The gap bounds all priors and readouts, including unsubmitted ones.

| Verdict | Guarantee |
| --- | --- |
| `exact` | The gap is zero. Every objective has an optimal witness. |
| `within_tolerance` | The positive gap meets the request. |
| `bounded` | Valid bounds are available. The requested uniform precision remains unresolved. |

A `product_budget` stop uses the last complete block for witnesses and $\max f$ as the upper bound. Its gap is one. No absence claim follows. With zero tolerance, rounding or a positive tail allowance can also yield `bounded`.

[Orbit envelope](ORBIT_ENVELOPE.md) checks an invariant bound for a fixed prior and arbitrary word lengths. The product table below supports finite horizons and a change of prior. Its number of pairs can be large even for short horizons. Both methods have explicit resource limits.

## Certificate and finite-horizon proof

The checker computes a target $N$ and the truncation allowance described below. Take $e=2^{-q}$ to be the largest dyadic power at most the positive tolerance. For tolerance zero take $q=64$. For $N=0$ the only entry is the identity. Otherwise use

$$
 m=\lceil\log_2 N\rceil,\quad D=m+1,\quad g=\lceil\log_2 D\rceil,
 \quad \beta=q+2g+12,\quad \gamma=q+m+g+8.
$$

The pair budget is further capped by $\lfloor 2^{24}/(1+\beta+\gamma)\rfloor$. The checker only starts a block if all its pairs fit.

`certificate.blocks` is a sequence of tables. The checker derives the schedule from $N$ by doubling powers of two and accumulating its set bits in increasing order. The initial table represents one slot, or zero when $N=0$. Each block gives its capacity `length` as a decimal string, its `parents` and its `choices`.

1. For the leaves, `parents` is null. A choice of zero is the identity. A choice of $j+1$ uses letter $j$ in zero-based input order. At capacity zero only the identity is allowed.
2. In a product block, `parents` indexes two earlier blocks. Each choice is a pair of entry indices in those blocks. The word is the concatenation of the two indicated words. The checker multiplies the corresponding stored matrices exactly and applies the rounding rule below.
3. The checker verifies distinct outputs and **all** other leaves and pairs for coverage. It records any nonzero rounding, even on an omitted duplicate. The submitted choices can use any realizing pointers.

Identity padding covers all words of length at most the capacity. Induction gives both directions of coverage for this evaluation tree. Every word has a rounded evaluation in the table, and every entry has a realizing word. The depth including leaves is at most $D$, since each new set bit joins an accumulator of smaller capacity to a power of two. Pointers describe a straight-line program. Verification never expands the word.

A squaring step can stop early if the output set equals its input set and contains all rounded leaves. It is then closed under rounded multiplication. This covers the remaining evaluation trees. The recorded witnesses are already short enough. If all tested operations were exact, the same argument covers arbitrary words with zero tail allowance. A rounded closure only covers the target with the finite-depth error estimate below.

### Rounding and its error

Put $\theta=2^{-\beta}$ and $\tau=2^{-\gamma}$. Keep rows with all denominator bit lengths at most $\beta$ exactly. In every other row, reserve a largest entry. Move entries below $\tau$ to this entry. Round each other positive entry $x$ down to a multiple of $2^{-\beta-\lceil\log_2(1/x)\rceil}$, transferring its loss to the reserved entry. All computations use rational arithmetic. The first transfer costs at most $3\tau$ in total variation. The remaining change is at most $2\theta$ times each entry, since at most two entries lose a fraction $\theta$ each and the reserved entry was largest.

Here is a three-state sensitivity estimate with explicit constants. The logarithmic dependence is related to [Steinberger's bound on read-once branching programs](https://doi.org/10.1109/CCC.2013.33). For a product of $n\le 2^m$ transitions $P_t$ and $0\le f\le1$, set $z_n=f$, $z_t=P_t z_{t+1}$. On the associated chain $X_t$, the variables $Z_t=z_t(X_t)$ form a martingale. Let $l_t,h_t$ be the minimum and maximum of $z_t$. The intervals $[l_t,h_t]$ expand with $t$. Define

$$
 F(y)=\sum_{k=0}^m(2^{-k}-y)_+,\qquad
 G_t(x)=F(x-l_t)+F(h_t-x).
$$

Condition on $X_t$, put $x=Z_t$ and $Y=Z_{t+1}$, and write $J_t$ for the conditional Jensen gap of $G_{t+1}$ at $x$. For $d=x-l_{t+1}$, all hinges with thresholds at most $d$ vanish at $d$ and their thresholds sum to at least $d-2^{-m}$. Their gaps therefore pay at least $(d-2^{-m})\Pr(Y=l_{t+1}\mid X_t)$. The upper endpoint gives the analogous bound. There is at most one other value of $Y$. By centering, its contribution to the conditional absolute increment is bounded by the endpoint contributions. Thus the conditional mean absolute increment is at most $2J_t+2^{1-m}$, also valid when both endpoints coincide. The range of $G_t$ is in $[0,4]$, and $F$ is $(m+1)$-Lipschitz. Telescoping and the total interval expansion of at most one give

$$
 \sum_t\mathbb E J_t\le4+m+1,\qquad
 \sum_t\mathbb E|Z_{t+1}-Z_t|\le12+2m.
$$

Interpolate all matrices linearly from the post-cutoff matrices to their rounded versions. At every interpolation parameter each derivative has absolute entries at most $4\theta$ times the current entries and has row sums zero. Differentiate the product score, subtracting the current conditional mean from each suffix readout in the corresponding derivative term. The absolute derivative is bounded by $4\theta$ times the last variation sum. Integration bounds the simultaneous relative change. A separate telescoping sum handles the cutoff.

Round from the bottom up, simultaneously at each depth. The frontier contains at most $2^m$ disjoint factors and unchanged factors require zero perturbation. For a normalized readout the total error is at most

$$
 D\big(3\cdot 2^m\tau + 4\theta(12+2m)\big)
 \le 3e/128 < e/16.
$$

Hence the checker uses allowance $\delta=e/16$ if any rounding occurred and zero otherwise. For a normalized readout with rounded maximum $A$ and tail $b$, a complete proof gives $[A-\delta,A+\delta+b]$. Intersect with the simplex bounds and use the exact empty-word score when it improves the lower bound. Translation and scaling by oscillation handle all signed readouts, including constants.

## Truncation for arbitrary word lengths

Write $\kappa(P)$ for the maximum total variation distance between rows. This contracts differences of probability laws by a factor at most $\kappa(P)$, by subtracting common mass. In three states the total variation of a zero-sum row is its largest absolute coordinate. Hence the checker obtains the largest letter coefficient $c$ from column spreads.

An empty alphabet has target zero. For $c=0$ the last letter suffices for every nonempty word. For $0<c<1$, retaining a suffix of length $\lceil(q+1)/(1-c)\rceil$ costs at most $e/2$ by geometric contraction. A finite request is only shortened by these elementary bounds when its tolerance is positive. Otherwise the supplied horizon has zero tail. The remaining argument is used only for the free objective with $c=1$.

Let $p$ be the minimum of $1/2$ and all positive transition probabilities. Set

$$
 K=\left\lceil (q+2)/p^8\right\rceil,\qquad
 R=\left\lceil (q+7+\lceil\log_2(K+1)\rceil)/p\right\rceil,\qquad
 N=8192(K+1)(R+1).
$$

The following proof explains the three-state bound used in `plan.source = "three_state"`. Its finite convex lists are needed for the estimate only. The executable builds the word tables above.

### Products preserving two disjoint supports

A product has coefficient one exactly when two initial rows have disjoint final supports. The rows stay disjoint at every prefix because common mass would persist. Fix the two witnesses. Two simple graphs describe the phases.

1. While both witnesses are singletons there are six ordered pairs. In coordinates ordered by their images and the remaining state, a letter has third row $(b_1,b_2,r)$. Composing a suffix backwards acts on its third row by $z\mapsto (b_1,b_2,0)+rz$. Either $r=1$ or $r\le1-p$. The third row sends either zero or at least $p$ total mass to the witnesses.
2. While the same witness occupies the two states complementary to the other, there are three choices for the singleton. The two-state block acts by $t\mapsto at+b$ on the first probability. Its action on the coefficients $(u,v)$ of a previous map is $(u,v)\mapsto a(u,v)+(0,b)$. A permutation has $|a|=1$. Otherwise $|a|\le1-p$ by row overlap.

With fixed physical endpoints, the closed convex hull of each graph's outputs is generated by a finite list. To see this, maximize any linear functional by reading edges backwards, keeping the sign of its coefficient in the second graph. There are at most six lifted vertices. An edge contributes a signed constant and multiplies the remaining support by the absolute slope. The preceding sign flips for a negative slope and is free at zero. Retain physically reachable vertices. At the starting vertex allow stopping. Consecutive unit-slope edges act by identity or reflection determined by the two signs, so repetitions of lifted vertices can be removed. At most five such edges suffice between strict edges or before stopping.

Group each strict edge with its preceding unit run in the backwards calculation. The resulting maximum equations contract by at most $1-p$. Their bounded solution is the support, by decomposition of paths. Following a maximizing choice at each lifted vertex either stops after at most five strict edges or repeats a vertex within six strict edges. In the latter case the point is the limit of repeating a strict cycle followed by a fixed suffix. Reach the cycle first by a physical simple path. Each choice yields a true output or a limit, and the finite list across all choices realizes every support. Repeating the cycle $R$ times gives row error at most $(1-p)^R$ and total length at most $100(R+1)$, including the initial path, suffix and unit runs.

For the two-state block, starting from positive coordinates at least $p$, every positive output coordinate in the list is at least $p^6$. A finite path has at most five strict edges. A cycle with $s$ strict edges has off-diagonal entries $a,b$ with $0<a+b\le1$ because its lifted sign returns and its determinant is $1-a-b$. Each positive entry is at least $p^s$ by selecting one path. The stationary row $(b,a)/(a+b)$ followed by $t$ strict suffix edges has positive coordinates at least $p^{s+t}\ge p^6$.

### Finite list and its extensions

For a coefficient-one word, first use the singleton graph. If one witness expands, isolate the expanding letter. Until this witness becomes a singleton again the complementary block applies. If it never collapses, these two lists suffice. At a collapse both states of the double support have the same certain image. The third law becomes a mixture of the witnesses with its weight on the previously pure witness equal to its mass there just after expansion. This mass was conserved by separation. The mixture weights persist under every later product. The intermediate phase can use a simple path of length at most two to the same singleton location before the collapse.

From then on follow only the ordered witness supports. Their graph has twelve vertices, six ordered singleton pairs and six pairs with one double. To finish in two singletons, use a simple path. To finish with a double, isolate the last entrance into the phase with that same double witness, using a simple path of at most eleven edges to the preceding supports. The new double law is the image of a singleton, so its positive coordinates are at least $p$. If the phase starts at the collapse, its initial law is already determined by that letter. Apply the complementary block list for this last phase.

Fixing the cuts and the isolated letters, the result is separately affine in the replaced segments. Expanding their convex combinations gives a finite list $E_0$ of limits of coefficient-one words, including the identity, whose convex hull covers all coefficient-one products. Each description uses at most two graph segments and twenty other letters.

Complete this list to $E$ so that for a letter $M$ and $A\in E$,

$$
 \kappa(AM)=1\quad\Longrightarrow\quad AM\in\operatorname{conv} E .
$$

An invertible member of $E_0$ is an actual word because a cycle limit in either graph is singular. A singular member with two disjoint witnesses has its third row in their segment, by linear dependence and disjointness. Its coefficient after multiplication is the distance of the two transported witnesses. If the witness supports cover all three states, disjoint approximating supports eventually agree with the limiting supports. Every disjoint extension is then covered by the same closed convex hull. If both witnesses are singletons, extend the pair with the twelve-vertex graph and the last-phase construction above, keeping the same mixture weight. Add those finite lists. Reuse each new ordered singleton pair as a starting point for the same weight until all such starts are covered. There are at most six starts per fixed weight and witness order. For an added member whose supports cover all states, the same argument with approximating pairs works in its generating list. This proves the extension property. All members remain limits of true words by continuity of multiplication.

Counting back through at most six further starts, each adding at most one graph segment and twelve letters, every member of $E$ is approximable by a word of length at most $4096(R+1)$ with row error at most $16(1-p)^R$. Errors add because multiplication on either side is nonexpansive in maximum row variation.

### Uniform overlap and the final suffix

If $\kappa(AM)<1$ for $A\in E$, all row pairs overlap. The witnesses have positive coordinates at least $p^6$, so their images overlap by at least $p^7$. If the third row is their mixture, this suffices. If it dominates $xP+yQ$ for witnesses $P,Q$, with $x,y\ge0$ and $x+y\ge p$, its image overlaps $PM$ by at least $x+y p^7\ge p^8$, and similarly for $QM$. This covers positive transfer to witnesses in the singleton graph.

Otherwise the singleton phase ends at a permutation. If no expansion follows, positive overlaps after $M$ are at least $p$. At an expansion the third row either places at least $p$ on the pure witness or starts in the complementary block with positive entries at least $p$. In the latter case, absent a collapse, the two-state bound gives positive coordinates at least $p^6$ and positive overlaps after $M$ at least $p^7$. A collapse already gives the mixture case.

Appending letters successively now writes each product as a convex combination of

$$
 B_1\cdots B_j A,\quad A\in E,\qquad
 B_i\in\{CM:C\in E,\ \kappa(CM)<1,\ M\text{ a letter}\}.
$$

Use the extension property for an appended coefficient-one factor. Upon a strict contraction, record it as a new $B_i$ and restart at the identity. Choose a branch of at least the original score, retaining only its last $K$ strict factors and its final $A$. The loss is at most $(1-p^8)^K$. Realize the at most $K+1$ remaining factors by the words just constructed and any final letter. The total length is at most $N$ and the error is bounded by

$$
 (1-p^8)^K+16(K+1)(1-p)^R\le e/2 .
$$

This proves the tail used by the checker. The argument relies on unrestricted words and exactly three states. The verifier checks the rational tables and applies the analytical bounds above. It does not invoke a proof assistant.
