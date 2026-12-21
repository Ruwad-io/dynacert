# Counting ergodic measures of maximal entropy

Use dynacert.call("sofic_mme", request) or dynacert-call sofic_mme input.json.
The [input contract](SOFIC_ENTROPY.md) requires a nonempty two-sided sofic
shift and a synchronous sofic equivalence on it. Equivalence is an external
mathematical promise, not established by this command.

~~~json
{"task":"search","vertices":2,"relation_vertices":1,"source":[[0,0,0],[0,1,1],[1,1,1]],"relation":[[0,0,0,0],[0,0,1,1]]}
~~~

This shift forbids 10. Its full orbit through the unique transition is dense.
Its two constant orbits give ergodic_mme_count = 2 and unique = false.
All maximal measures are convex combinations of the reported ergodic ones.
When there is just one ergodic maximal measure it is the only maximal measure.

The certificate lists source_components (vertices of cyclic source SCCs),
covers (one irreducible cover per component, rows of triples giving original
edge index, local target vertex and label), and maximal_image_classes (groups
of zero-based component indices giving the same maximal support). For each
group, push the Parry law of any listed cover through the original labelling
and quotient map. No numerical evaluation of that law is required.

The [selector](SOFIC_USC.md) is constructed separately on each source SCC.
An image inclusion test keeps the possible second vertices and relation
states after each first path, starting with all pairs. An empty set refutes
inclusion, and compactness proves sufficiency. Use this to retain a cover
with full image and to compare maximal supports in both directions. The
marker lemma of *Maximal entropy measures on sofically presented systems*
explains why the projected Parry laws have full entropy even in the presence
of infinite exceptional fibres. This is a mathematical dependency.

The common Collatz–Wielandt routine checks rational bounds. For two matrices
of total size N and maximum row sum U, the square-free part of the product
of their characteristic polynomials is monic integral. Its discriminant is
a nonzero integer. Since root distances are at most 2U, distinct roots are
separated by at least (2U)^(-N(N-1)/2). If the joint interval is strictly
narrower, both Perron roots agree. Overlap alone is never taken as equality.

Use task verify with the entire certificate to reconstruct it, including
the comparisons. This reuses the same implementation. An inconclusive
comparison, empty source or resource limit returns an error without a verdict.
The implementation supplies neither a proof of the promise nor an entropy
estimate from sample data.

## Exact invariant event frequency

Use dynacert.call("sofic_frequency", request) on the same presentation
with event (a list of labels) and frequency [numerator, denominator].
Both integers are unsigned. Every relation edge must pair labels with the
same event indicator. This sufficient test can refuse redundant relation
presentations. The observation is an exact mean under an invariant law.

~~~json
{"task":"search","vertices":1,"relation_vertices":2,"event":[2],"frequency":[1,2],"source":[[0,0,0],[0,0,1],[0,0,2]],"relation":[[0,0,0,0],[0,0,1,1],[0,0,2,2],[1,1,0,0],[1,1,0,1],[1,1,1,0],[1,1,1,1]]}
~~~

At frequency p = 0 or 1 remove the excluded symbol class on the original
source before building the covers. This follows by invariance at all times.
In each candidate attaining cover require constant row counts k0, k1 of
non-event and event edges. Give each edge in class j probability qj equal
to its prescribed class weight (1-p or p) divided by kj. Absent classes
must have zero weight. Require that the resulting rows are subprobabilities
on every cover. Their cross entropy bounds the entropy of every feasible
lift, by nonnegativity of relative entropy. The chosen irreducible cover
has a stationary law using these probabilities. It has the correct mean,
attains the bound and projects without entropy loss by the marker lemma.

The sharp maximal entropy is the sum over entropy_terms of weight times
the natural logarithm of log_argument. Both fields are exact rational
strings. The example gives (log 4 + log 2)/2. At frequency zero its answer
is log 1, even though the right limit is log 2. Verify by changing task
to verify and supplying certificate. Missing constant row witnesses are
refusals. They do not prove infeasibility. The general algebraic construction
of Theorem 7 of the companion manuscript goes beyond this special case.
