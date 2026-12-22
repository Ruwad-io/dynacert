# Dated implications on labelled atoms

`dynacert.call("span_support", data)` and the `span_support` command use
the same Rust implementation. Atom numbers and rule numbers start at 0.

Each atom has a binary vector. We ask for an increasing family of
subspaces, one per date. At a date an atom is **absent** if its vector
belongs to that subspace. An implication requires its head to be absent
whenever all of its premises are absent **at that date**. The target
must still be present at the end and the final dimension must be at
most the rank limit. This is a question about explicit finite tables.

```json
{"vectors":["10","01"],"target":1,"rules":[[1,1,0],[2,0]],"rank_limit":2}
```

* The vectors are equal-length bit strings, one per atom. Their list is
  nonempty. Equal vectors share the same status, and zero is absent at
  every date.
* Each rule is `[date, head, premise, ...]`. An empty premise list
  forces the head absent. Dates are unsigned 64-bit integers. Ties are
  simultaneous. Input order is immaterial to feasibility.
* `target` is an atom number. The optional `rank_limit` is a nonnegative
  integer at most the vector width and defaults to that width.
* Provide `certificate` to check an existing witness without a search.
  Malformed inputs and invalid certificates are refused.

In this example `{"basis":[[2,0]]}` proves feasibility. The first
implication has no effect at date 1. Moving the second rule to date 1
makes the problem infeasible, witnessed by `{"fired":[1,0]}`. Keeping
the original dates but setting the limit to zero also makes it
infeasible, witnessed by `{"fired":[1]}`.

## Two types of certificate

* `proved` has a `basis` of independent generators in nondecreasing
  order of date, each a pair `[date, atom]`. Dates may not exceed the
  last rule date (0 for an empty table). Take the span of all generators
  up to each date, then check every implication at its own date. Extra
  generators are allowed if all conditions still hold.
* `false` has a list `fired` of rule indices in nondecreasing order
  of date. Every premise must already belong to the span, and each
  head must add one dimension. The resulting span must contain the
  target (`target_removed`) or exceed the rank limit (`overflow`).
  Both events may occur together. There are at most `rank_limit + 1`
  indices. Only these implications are needed for negative replay once
  the input has been validated.

The reported `rank` is the dimension reached by the certificate.
Infeasibility alone has no implication for the true output of a circuit
whose claims have been encoded by the user.

## Why the search works

At each date repeatedly add any forced independent head until no such
head remains. Every feasible family must contain each new direction by
induction on the firings. If neither failure occurs, the successive
spaces form a feasible family. Each insertion increments rank by one.

The Rust code uses the same binary pivots and GMP integers as `gate_span`.
The search watches the leading missing pivot of each nonzero residual.
A newly installed pivot only wakes rows watching that bit. A residual
which becomes zero discharges its pending occurrences. A rule becomes
eligible once all occurrences have been discharged, and only during its
own date. The independent replay uses direct span membership instead.
