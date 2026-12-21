# A finite refutation with a shared control and potential

Use dynacert.call("mixed_obstruction", request) or dynacert-call mixed_obstruction input.json.

~~~json
{"task":"verify","samples":[[[0],[1],0,[1,0]],[[1],[2],0,[1,0]],[[2],[2],-1,[0,1]]],"slope":1,"radius":2,"target":"3/2","certificate":[{"indices":[0,1],"mass":"1/2"},{"indices":[2],"mass":"1/2"}]}
~~~

Each row is [start, end, offset, sensitivity]. The requested common lower level is target. For every supplied row one requires offset + inner product of sensitivity with u + potential(end) − potential(start) ≥ target. One Euclidean control u of norm at most radius and one potential of Lipschitz constant at most slope in the maximum metric must work on all rows. Coordinates are integers or rational strings. All sensitivities use one finite orthonormal basis.

This command verifies a proposed certificate. Each word has positive mass and lists zero-based row indices in cyclic order. Repetitions are allowed. Masses sum to one. Within each word take the average offset plus slope times the average distance from each end to the next start, including closure. Its mass-weighted average across words is base. The squared control term is radius squared times the squared norm of the grand mean sensitivity. Form the vector mean before taking the norm.

Summing the row inequalities telescopes the potential up to those jumps. Cauchy–Schwarz bounds the remaining control term. Thus a level strictly above base plus the square root of radius_term_squared is impossible. The checker uses the sign and exact rational squares. Here the upper bound is √2, less than 3/2. Equality or a larger upper bound returns inconclusive. Malformed input is refused. No optimization, continuum coverage assumption, physical plant validation or Lean proof is supplied by this command.
