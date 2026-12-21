# Upper semicontinuity of the entropy map

Use dynacert.call("sofic_usc", request) or dynacert-call sofic_usc input.json. See [the presentation contract](SOFIC_ENTROPY.md). The relation must be a synchronous sofic equivalence on the nonempty source. This external promise is essential.

~~~json
{"task":"search","vertices":1,"relation_vertices":2,"source":[[0,0,0],[0,0,1],[0,0,2]],"relation":[[0,0,0,0],[0,0,1,1],[0,0,2,2],[1,1,0,0],[1,1,0,1],[1,1,1,0],[1,1,1,1]]}
~~~

This collapses the full binary subsystem inside a full ternary shift. The entropy map on invariant measures fails to be upper semicontinuous. Removing the third source symbol instead gives a single quotient point and a positive upper_semicontinuous verdict.

The command computes all reachable masks on common diagonal contexts within each cyclic component. A deterministic automaton tracks the existence of smaller edge words with identical end vertices permitting replacement for each left mask. It retains a prefix if some left and right masks exclude all such replacements. Only edges internal to a component participate. The search then synchronizes two readings of the selected equivalence graph on the same first edge word and tests for a return to the same starting vertex with distinct second words. Test source edge identities even for parallel equally labeled edges. The starting vertex in this product includes the relation state.

A diamond is a list of triples of zero-based source edge indices, giving the common first word and two alternative second words. Its first projection repeated periodically gives a witness orbit with entropy defect at least log(2) divided by the word length. A null diamond means the exhaustive search found no such loops. The certificate contains the selector rows [edge index, target, original label] and the diamond. Use task verify with that certificate for identical deterministic reconstruction. This does not independently check the theorem, infer the equivalence promise, or approximate the size of the maximal defect.

Limits are shared with sofic_entropy. Exceeding an automaton or operation limit is a refusal, never a dynamical verdict. The construction can require exponentially many states. The mathematical proof is in the companion manuscript on periodic pressure, section on upper semicontinuity.
