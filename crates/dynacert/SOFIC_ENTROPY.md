# Growth of loop representatives for a synchronous quotient

Use dynacert.call("sofic_entropy", request) or dynacert-call sofic_entropy input.json.

~~~json
{"task":"search","vertices":1,"source":[[0,0,0],[0,0,1]],"relation_vertices":1,"relation":[[0,0,0,0],[0,0,1,1]]}
~~~

Source rows are [from,to,label]. Relation rows are [from,to,left_label,right_label]. Vertices are zero based. Labels are unsigned integers, and parallel source edges are distinct symbols before projection. Use graph presentations with all vertices allowed to start, deleting inaccessible vertices first if the presentation has designated starts. The theorem covers one-sided and two-sided systems.

The input promise is essential. The second graph must describe a closed, synchronous shift-compatible equivalence relation on the labeled source system. The code does not test this promise. Invalid inputs can yield meaningless dynamical interpretations even if the finite calculation passes. No conclusion for arbitrary maps given by point queries follows.

## Output and verification

The result is a list of deterministic trimmed automata, one for each cyclic strongly connected component of the source. Initial state 0, accepting states finals. Each target in successors[i] contributes one to matrix entry (i,target), so repetitions matter. The exact entropy expression is the logarithm of the largest spectral radius of these nonnegative integer matrices under the hypotheses of the accompanying theorem. An irreducible directed multigraph has spectral radius greater than one precisely when some vertex has two outgoing edges within its component. The command uses this exact test on the trimmed graph and does not compute floating point eigenvalues.

The search chooses a base loop in each component and computes the two boundary sets of relation states stabilized by reading paired copies of that loop. A subset tracks all relation states and competing paths that could realize a smaller loop, plus a flag for strict inequality. A word is accepted when the original path returns to the base and there is no smaller equivalent competitor. Restriction to source paths is enforced in this construction, so boundary sets only need relation states. The empty loop, if accepted, does not affect the rate. Verification with task verify and the returned certificate recomputes the canonical automata and compares exactly. This is a reproducibility check using the same construction. It is not a second implementation or a formal verification.

Automata may have exponentially many states. The implementation refuses instances beyond fixed resource bounds: at most 512 vertices and 16384 input edges per graph, 16384 determinized states per component, and a shared internal work counter of 16 million elementary table visits. Refusal is not an entropy verdict.

Regressions include duplicates, full and collapsed shifts, a periodic source with a transient link, witness corruption, and the quotient by equality of the local code x[i](1-x[i+1]) on the full binary shift. Its image is the golden mean shift with Fibonacci word counts. The theorem and the external promises require independent review.
